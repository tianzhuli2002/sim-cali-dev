"""Strict fitted/fixed scale-factor lookup."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from messages import info
from config_tools.efficiency import efficiencies, sf_name, sf_parameter
from config_tools.fit_paths import resolve_fit_result_file, resolve_generated_config


_FIXED_SF_INFO_SHOWN: set[tuple[str, str, str]] = set()
_FIT_RESULTS: dict[tuple[str, str], "FitResult"] = {}


@dataclass(frozen=True)
class FitResult:
    """The saved RooFitResult of one fit (Fits/<tag>.root, written by TREx `f` or by native_fit.accept) with the
    covariance selected by [plotting] covariance for the SF, NF, AntiSF and correlation outputs."""

    path: str
    method: str                     # trex | native_refit (configs/ACCEPTED_RESULT)
    status: int
    covqual: int
    edm: float
    index: dict                     # parameter -> row of the selected covariance
    covariance: object              # numpy array
    source: str                     # which covariance this is, recorded with every output

    def cov(self, a, b) -> float:
        """Covariance of two SF parameters; zero when either is constant (fixed SFs are not fit parameters)."""
        if a not in self.index or b not in self.index:
            return 0.0
        return float(self.covariance[self.index[a], self.index[b]])

    def error(self, name):
        """Selected uncertainty of one fitted parameter, None when it is not a fit parameter."""
        return math.sqrt(self.covariance[self.index[name], self.index[name]]) if name in self.index else None


def _profile_companion(args, result_path: Path, mode: str):
    """The validated profile covariance of this exact fit result (native_fit.profile_covariance), or None."""
    import hashlib
    import json

    path = result_path.with_name(result_path.stem + "_profile_covariance.json")
    if not path.is_file():
        if mode == "profile":
            raise FileNotFoundError(f"[plotting] covariance = profile, but {path} does not exist; prepare it with "
                                    f"python -m native_fit.profile_covariance --settings {args.settings_file}")
        return None
    record = json.loads(path.read_text())
    digest = hashlib.sha256(result_path.read_bytes()).hexdigest()
    if record.get("fit_result_sha256") != digest:
        raise RuntimeError(f"{path} belongs to another fit result than {result_path} (sha256 mismatch); "
                           "regenerate it or set [plotting] covariance = hesse")
    return path, record


def fit_result(args) -> FitResult:
    """Read and check the fit result: status 0 or 1 and EDM <= 1e-4 (the TREx acceptance rule), and a full
    covariance (covQual 3), except for the validated profile covariance installed by native_fit.accept."""
    path = resolve_fit_result_file(args).with_suffix(".root")
    key = (str(path.resolve()) if path.exists() else str(path), args.plotting.covariance)
    if key in _FIT_RESULTS:
        return _FIT_RESULTS[key]
    if not path.is_file():
        raise FileNotFoundError(f"No fit result {path}: the fit has not run or did not converge (TREx writes no "
                                "result for a failed minimisation)")
    import numpy as np
    import ROOT

    handle = ROOT.TFile.Open(str(path))
    results = [handle.Get(k.GetName()) for k in handle.GetListOfKeys() if k.GetClassName() == "RooFitResult"]
    if len(results) != 1:
        raise RuntimeError(f"{path}: expected one RooFitResult, found {len(results)}")
    result = results[0]
    marker = Path(args.output_root) / "configs" / "ACCEPTED_RESULT"
    method = "trex"
    if marker.is_file():
        fields = marker.read_text().split()
        if len(fields) == 2 and fields[1] == "native_refit" and \
                (Path(args.output_root) / fields[0]).resolve() == path.resolve():
            method = "native_refit"
    status, covqual, edm = int(result.status()), int(result.covQual()), float(result.edm())
    if status not in (0, 1) or not 0 <= edm <= 1e-4 or (method == "trex" and covqual != 3):
        raise RuntimeError(f"{path}: unaccepted fit (status {status}, covQual {covqual}, EDM {edm:.3g}); "
                           "SF figures need status 0/1, EDM <= 1e-4 and a full covariance")
    names = [p.GetName() for p in result.floatParsFinal()]
    n = len(names)
    matrix = result.covarianceMatrix()
    covariance = np.frombuffer(matrix.GetMatrixArray(), dtype=np.float64, count=n * n).reshape(n, n).copy()
    if not np.isfinite(covariance).all():
        raise RuntimeError(f"{path}: non-finite covariance")
    handle.Close()
    source = ("native refit, installed profile covariance" if method == "native_refit"
              else "TREx HESSE") + f" ({path.name})"
    mode = args.plotting.covariance
    companion = None if mode == "hesse" or method == "native_refit" else _profile_companion(args, path, mode)
    if companion:
        companion_file, record = companion
        floating = {m for m in names if not m.startswith("gamma_")}
        if set(record["names"]) != floating:
            missing, extra = sorted(floating - set(record["names"])), sorted(set(record["names"]) - floating)
            raise RuntimeError(f"{companion_file} does not cover the floating non-gamma parameters of {path} "
                               f"(missing {missing[:5]}, extra {extra[:5]}); regenerate it or set "
                               "[plotting] covariance = hesse")
        n_gamma = len(names) - len(floating)
        names = record["names"]
        covariance = np.asarray(record["covariance"], dtype=float)
        source = (f"exact-clone profile covariance, MC-stat gammas profiled ({companion_file.name}; "
                  f"{len(names)} non-gamma parameters, {n_gamma} gammas not in this matrix)")
    _FIT_RESULTS[key] = FitResult(str(path), method, status, covqual, edm, {m: i for i, m in enumerate(names)},
                                  covariance, source)
    info(f"Fit result {path}: {method}, status {status}, covQual {covqual}, EDM {edm:.2e}; covariance: {source}")
    return _FIT_RESULTS[key]


def record_covariance_source(args, directory) -> None:
    """Write which covariance the SF, NF, AntiSF or correlation outputs in `directory` used."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "COVARIANCE_SOURCE.txt").write_text(fit_result(args).source + "\n")


def fitted_antisf(args, flavour, pt, sf_values):
    """Derived 100-90 AntiSF of the fitted SFs (keyed by tagged interval) with the fit covariance propagated."""
    antisf = efficiencies(args).antisf(flavour, pt)
    result = fit_result(args)
    names = antisf.parameters()
    covariance = {(a, b): result.cov(a, b) for a in names for b in names}
    return antisf.evaluate(sf_values, sf_covariance=covariance)


def selected_error(args, name, fitted):
    """(value, error) of a fitted parameter with the error of the selected covariance ([plotting] covariance)."""
    error = fit_result(args).error(name)
    return (fitted[0], error) if error is not None else fitted


def _finite_float(value, *, context: str) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise RuntimeError(f"Invalid numeric value for {context}: {value!r}") from exc
    if not math.isfinite(result):
        raise RuntimeError(f"Non-finite numeric value for {context}: {value!r}")
    return result


def read_fit_result_parameter(filename, parameter_name):
    """Read one exact parameter from a TREx fit-result text file."""

    path = Path(filename)
    if not path.is_file():
        raise FileNotFoundError(f"Fit result file does not exist: {path}")

    matches: list[tuple[float, float]] = []
    with path.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            values = line.split()
            if not values or values[0].rstrip(":") != parameter_name:
                continue
            if len(values) < 3:
                raise RuntimeError(
                    f"Malformed fit result line for {parameter_name!r} in {path}:"
                    f"{line_number}: {line.rstrip()}"
                )
            matches.append(
                (
                    _finite_float(values[1], context=f"{parameter_name} central value"),
                    abs(_finite_float(values[2], context=f"{parameter_name} uncertainty")),
                )
            )

    if len(matches) > 1:
        raise RuntimeError(
            f"Ambiguous fit parameter {parameter_name!r}: found {len(matches)} "
            f"exact entries in {path}"
        )
    return matches[0] if matches else None


def info_fixed_sf_once(args, flavour):
    policy = args.scale_factors[flavour].mode
    if policy in {"float", "gaussian"}:
        return

    key = (str(getattr(args, "fit_name", "")), str(flavour), str(policy))
    if key in _FIXED_SF_INFO_SHOWN:
        return

    _FIXED_SF_INFO_SHOWN.add(key)
    info(
        f"SF_{flavour} is fixed ({policy}); plotting will use the exact generated "
        "config Nominal value when the fit result omits that parameter."
    )


def _read_constant_normfactor(config_file, normfactor_name):
    """Read an exact constant NormFactor from one generated TREx config."""

    path = Path(config_file)
    if not path.is_file():
        return None

    in_block = False
    nominal = None
    minimum = None
    maximum = None
    constant = False

    with path.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            stripped = raw_line.strip()

            if not in_block:
                if stripped == f"NormFactor: {normfactor_name}":
                    in_block = True
                continue

            if raw_line and not raw_line[0].isspace() and stripped:
                break

            try:
                if stripped.startswith("Nominal:"):
                    nominal = _finite_float(
                        stripped.split(":", 1)[1].strip(),
                        context=f"{normfactor_name} Nominal in {path}:{line_number}",
                    )
                elif stripped.startswith("Min:"):
                    minimum = _finite_float(
                        stripped.split(":", 1)[1].strip(),
                        context=f"{normfactor_name} Min in {path}:{line_number}",
                    )
                elif stripped.startswith("Max:"):
                    maximum = _finite_float(
                        stripped.split(":", 1)[1].strip(),
                        context=f"{normfactor_name} Max in {path}:{line_number}",
                    )
                elif stripped.startswith("Constant:"):
                    value = stripped.split(":", 1)[1].strip().lower()
                    constant = value in {"true", "1", "yes"}
            except IndexError as exc:
                raise RuntimeError(
                    f"Malformed NormFactor block for {normfactor_name!r} in "
                    f"{path}:{line_number}: {raw_line.rstrip()}"
                ) from exc

    fixed_by_range = (
        nominal is not None
        and minimum is not None
        and maximum is not None
        and abs(minimum - maximum) <= 1.0e-12
        and abs(nominal - minimum) <= 1.0e-12
    )

    if nominal is not None and (constant or fixed_by_range):
        return float(nominal), 0.0
    return None


def resolve_sf_point(
    args,
    flav,
    wp,
    bin_lo,
    bin_hi,
    parameter_name,
    fit_result_file,
    *,
    fit_name=None,
    allow_missing=False,
):
    """Resolve an SF from the fit result or the one canonical generated config."""

    requested_fit_name = str(fit_name or getattr(args, "fit_name", "")).strip()
    current_fit_name = str(getattr(args, "fit_name", "")).strip()
    if requested_fit_name != current_fit_name:
        raise ValueError(
            "Resolve a different fit from its own settings file; alternate fit-name "
            "path guessing is not supported"
        )

    tied = sf_parameter(args, flav, str(wp), (int(bin_lo), int(bin_hi)))
    if tied != parameter_name:
        if parameter_name != sf_name(flav, str(wp), (int(bin_lo), int(bin_hi))):
            raise ValueError(f"{parameter_name} is not the SF of flavour={flav}, WP={wp}, pT=[{bin_lo},{bin_hi}]")
        fitted = read_fit_result_parameter(fit_result_file, tied)
        if fitted is None:
            raise RuntimeError(f"{parameter_name} is tied to {tied}, which is missing from {fit_result_file}")
        print(f"INFO: {parameter_name} is tied to {tied} ([scale_factors] l_65 = tie_to_70)")
        return selected_error(args, tied, fitted)

    fitted = read_fit_result_parameter(fit_result_file, parameter_name)
    if fitted is not None:
        return selected_error(args, parameter_name, fitted)

    info_fixed_sf_once(args, flav)
    config_file = resolve_generated_config(args)
    fixed = _read_constant_normfactor(config_file, parameter_name)
    if fixed is not None:
        print(
            f"INFO: using fixed {parameter_name}={fixed[0]:.8g} "
            f"from {config_file}"
        )
        return fixed

    if allow_missing:
        return None

    raise RuntimeError(
        f"Missing fitted or fixed SF point {parameter_name!r} for flavour={flav}, "
        f"WP={wp}, pT=[{bin_lo},{bin_hi}].\n"
        f"Fit result: {fit_result_file}\n"
        f"Generated config: {config_file}"
    )
