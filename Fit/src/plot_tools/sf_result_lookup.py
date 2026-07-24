"""Strict fitted/fixed scale-factor lookup."""

from __future__ import annotations

import math
from pathlib import Path

from messages import info
from config_tools.fit_paths import resolve_generated_config


_FIXED_SF_INFO_SHOWN: set[tuple[str, str, str]] = set()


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
    policy = (getattr(args, "parameter_policies", {}) or {}).get(
        f"SF_{flavour}", "float"
    )
    if policy in {"float", "constrain"}:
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

    fitted = read_fit_result_parameter(fit_result_file, parameter_name)
    if fitted is not None:
        return fitted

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
