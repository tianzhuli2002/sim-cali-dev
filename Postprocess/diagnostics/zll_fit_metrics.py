#!/usr/bin/env python3
"""Summarise the standalone Zll normalisation and score fit diagnostics.

This deliberately reads the maintained settings and the fit products they
name.  It reconstructs the physical Zll flavour-normalisation basis before
forming correlations; primitive rate/ratio parameters are not compared as if
they were the same quantities as independent flavour normalisations.
"""

from __future__ import annotations

import argparse
import configparser
import csv
import re
from pathlib import Path

import numpy as np
import yaml

from config_tools.fit_settings import ParameterSetting, ZllNormSettings
from config_tools import zll_model

try:
    import ROOT
except ImportError as exc:  # pragma: no cover - exercised in the Fit env
    raise SystemExit("zll_fit_metrics.py requires the ROOT/Fit environment") from exc


PT_BINS = ((20, 50), (50, 100), (100, 150), (150, 300))
SF_RE = re.compile(
    r"Truth SF for SF_l WP=(\d+) pT=\[(\d+),(\d+)\].*"
    r"ratio=([0-9.eE+-]+) ± ([0-9.eE+-]+)"
)
FIT_RE = re.compile(
    r"^\s*(\S+)\s+([+-]?[0-9.eE+-]+)\s+\+([0-9.eE+-]+)"
)
SF_NAME_RE = re.compile(r"^SFl_pcbt(\d+)_(\d+)_(\d+)$")
NF_NAME_RE = re.compile(r"^Norm_Zll_(l|c|b)_(\d+)_(\d+)$")
PHYS_NAME_RE = re.compile(r"^mu_Zll_(l|c|b)_(\d+)_(\d+)$")


def _read_settings(path: Path) -> configparser.ConfigParser:
    parser = configparser.ConfigParser(
        interpolation=None, delimiters=("="), comment_prefixes=("#", ";")
    )
    parser.read(path)
    return parser


def _fit_root(settings: configparser.ConfigParser) -> Path:
    tagger = settings["zll"]["tagger"].strip()
    name = settings["fit"]["name"].strip()
    root = Path(settings["paths"]["output_root"].strip())
    fit_dir = root / f"SIM_CAL_{tagger}_PCBT_HyPER_{name}" / "Fits"
    products = sorted(fit_dir.glob("*.root"))
    if not products:
        raise FileNotFoundError(f"no fit ROOT product under {fit_dir}")
    return products[0]


def _fit_text(root_file: Path) -> Path:
    products = sorted(root_file.parent.glob("*.txt"))
    products = [p for p in products if "errDecomp" not in p.name]
    if not products:
        raise FileNotFoundError(f"no main fit text product beside {root_file}")
    return products[0]


def _log_for(stem: str, log_dir: Path) -> Path | None:
    candidates = list(log_dir.glob(f"{stem}*.fit.log")) + list(
        log_dir.glob(f"{stem}*.fit2.log")
    )
    candidates = [p for p in candidates if p.is_file()]
    return max(candidates, key=lambda p: p.stat().st_mtime) if candidates else None


def _truth_log_for(stem: str, tagger: str, log_dir: Path) -> Path | None:
    """Find a completed log containing truth-SF lines for this tagger.

    Some already-completed fits were launched without teeing stdout to the
    conventional stem-specific log.  The truth SF definitions depend on the
    physical tagger and pT grid, not on the NF basis or score split, so a
    same-tagger completed log is a valid provenance source in that case.
    """
    direct = _log_for(stem, log_dir)
    if direct is not None and _truth_sfl(direct):
        return direct
    token = str(tagger).lower()
    candidates = sorted(
        (
            path for path in log_dir.glob("*.fit*.log")
            if token in path.name.lower() and path.is_file()
        ),
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )
    for candidate in candidates:
        if _truth_sfl(candidate):
            return candidate
    return direct


def _fit_parameters(path: Path) -> dict[str, tuple[float, float]]:
    values: dict[str, tuple[float, float]] = {}
    for line in path.read_text(errors="replace").splitlines():
        match = FIT_RE.match(line)
        if match:
            values[match.group(1)] = (float(match.group(2)), float(match.group(3)))
    return values


def _truth_sfl(log: Path | None) -> dict[str, tuple[float, float]]:
    values: dict[str, tuple[float, float]] = {}
    if log is None:
        return values
    for line in log.read_text(errors="replace").splitlines():
        match = SF_RE.search(line)
        if match:
            name = f"SFl_pcbt{match.group(1)}_{match.group(2)}_{match.group(3)}"
            values[name] = (float(match.group(4)), float(match.group(5)))
    return values


def _root_metrics(path: Path) -> dict[str, float]:
    root_file = ROOT.TFile.Open(str(path))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"cannot open fit result {path}")
    result = root_file.Get("RooEvaluatorWrapper")
    if not result:
        raise RuntimeError(f"RooEvaluatorWrapper missing in {path}")
    return {
        "fit_status": int(result.status()),
        "covQual": int(result.covQual()),
        "EDM": float(result.edm()),
        "NLL": float(result.minNll()),
        "number_free_parameters": int(result.floatParsFinal().getSize()),
    }


def _correlation(path: Path) -> tuple[list[str], np.ndarray]:
    payload = yaml.safe_load(path.read_text())
    parameters = list(payload[0]["parameters"])
    matrix = np.asarray(payload[1]["correlation_rows"], dtype=float)
    if matrix.shape != (len(parameters), len(parameters)):
        raise ValueError(f"correlation matrix shape mismatch in {path}")
    return parameters, matrix


def _read_points(root: Path) -> list[dict[str, str]]:
    path = root / "tables" / "normfactor_truth_points.csv"
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _tagger_and_kind(path: Path, settings: configparser.ConfigParser) -> tuple[str, str, str]:
    tagger = settings["zll"]["tagger"].strip()
    stem = path.stem
    if "_oracle_nf_" in stem:
        marker = "_oracle_nf_"
    elif "_norm_" in stem:
        marker = "_norm_"
    else:
        marker = "_score_"
    kind, label = marker.strip("_"), stem.split(marker, 1)[1]
    return tagger, kind, label


def _scheme(settings: configparser.ConfigParser) -> str:
    bins = settings["normalisation.zll"]["light_pt_bins"].replace("[", "").replace("]", "")
    return "common" if "40" in bins and "60" in bins else "native"


def _sfl_metrics(parameters: dict[str, tuple[float, float]], truth: dict[str, tuple[float, float]]) -> dict[str, float]:
    pulls = []
    errors = []
    for name, (value, error) in parameters.items():
        if not name.startswith("SFl_") or name not in truth:
            continue
        reference, reference_error = truth[name]
        pulls.append((value - reference) / np.hypot(error, reference_error))
        errors.append(error)
    if not pulls:
        return {"SF_l_count": 0, "SF_l_max_abs_pull": np.nan, "SF_l_rms_pull": np.nan, "SF_l_mean_uncertainty": np.nan, "SF_l_max_uncertainty": np.nan}
    return {
        "SF_l_count": len(pulls),
        "SF_l_max_abs_pull": float(np.max(np.abs(pulls))),
        "SF_l_rms_pull": float(np.sqrt(np.mean(np.square(pulls)))),
        "SF_l_mean_uncertainty": float(np.mean(errors)),
        "SF_l_max_uncertainty": float(np.max(errors)),
    }


def _physical_rows(
    points: list[dict[str, str]],
    parameters: dict[str, tuple[float, float]],
) -> list[dict[str, object]]:
    rows = []
    for point in points:
        match = PHYS_NAME_RE.match(point["name"])
        if match:
            name = point["name"]
            fit = float(point["fit_value"])
            error = float(point["fit_uncertainty_up"])
            rows.append(
                {
                    "name": name,
                    "flavour": match.group(1),
                    "pt_low": int(match.group(2)),
                    "pt_high": int(match.group(3)),
                    "fit_value": fit,
                    "fit_uncertainty": error,
                    "truth_value": float(point["truth_value"]),
                    "truth_uncertainty": float(point["truth_uncertainty"]),
                    "pull": float(point["pull"]),
                    "relative_delta": float(point["relative_delta"]),
                }
            )
    if rows:
        return rows
    for point in points:
        match = NF_NAME_RE.match(point["name"])
        if not match:
            continue
        rows.append(
            {
                "name": f"mu_Zll_{match.group(1)}_{match.group(2)}_{match.group(3)}",
                "flavour": match.group(1),
                "pt_low": int(match.group(2)),
                "pt_high": int(match.group(3)),
                "fit_value": float(point["fit_value"]),
                "fit_uncertainty": float(point["fit_uncertainty_up"]),
                "truth_value": float(point["truth_value"]),
                "truth_uncertainty": float(point["truth_uncertainty"]),
                "pull": float(point["pull"]),
                "relative_delta": float(point["relative_delta"]),
            }
        )
    return rows


def _zll_model_settings(config: configparser.ConfigParser) -> ZllNormSettings:
    section = config["normalisation.zll"]
    model = section.get("model", "").strip()

    def edges(key: str) -> tuple[int, ...]:
        raw = section.get(key, "").strip().strip("[]")
        return tuple(int(float(item.strip())) for item in raw.split(",") if item.strip())

    policies = {
        key: ParameterSetting("float")
        for key in ("light", "charm", "bottom", "rate", "c_over_l", "b_over_l", "heavy_base", "c_over_b")
        if section.get(key, fallback="").strip()
    }
    return ZllNormSettings(
        model=model,
        light_pt_bins=edges("light_pt_bins"),
        charm_pt_bins=edges("charm_pt_bins"),
        bottom_pt_bins=edges("bottom_pt_bins"),
        policies=policies,
    )


def _physical_groups(settings: ZllNormSettings) -> list[tuple[int, int]]:
    """Return the physical cells implied by the maintained model."""
    if settings.model == "independent_flavours":
        return sorted({tuple(spec.interval) for spec in zll_model.factor_specs(settings)})
    return list(zll_model.intervals(settings.light_pt_bins))


def _physical_jacobian(
    settings: ZllNormSettings,
    group: tuple[int, int],
    parameters: dict[str, tuple[float, float]],
) -> tuple[dict[str, dict[str, float]], dict[str, float]]:
    """Build the physical-NF Jacobian from exact attachment coverage."""
    child = tuple(group)
    jac: dict[str, dict[str, float]] = {}
    values: dict[str, float] = {}
    for flavour in ("l", "c", "b"):
        specs = zll_model.factors_for_attachment(settings, flavour, child)
        if not specs:
            raise KeyError(f"No Zll factor covers {flavour} child {child}")
        if settings.model == "independent_flavours":
            if len(specs) != 1:
                raise ValueError(f"Multiple independent Zll factors cover {flavour} child {child}")
            name = specs[0].name
            jac[flavour] = {name: 1.0}
            values[flavour] = parameters[name][0]
        elif settings.model == "factorised_to_light":
            rate = next(spec.name for spec in specs if spec.family == "Norm_Zll_rate")
            if flavour == "l":
                jac[flavour] = {rate: 1.0}
                values[flavour] = parameters[rate][0]
            else:
                family = f"Ratio_Zll_{flavour}_over_l"
                ratio = next(spec.name for spec in specs if spec.family == family)
                base, residual = parameters[rate][0], parameters[ratio][0]
                jac[flavour] = {rate: residual, ratio: base}
                values[flavour] = base * residual
        elif settings.model == "factorised_heavy_to_bottom":
            if flavour == "l":
                name = next(spec.name for spec in specs if spec.family == "Norm_Zll_l")
                jac[flavour] = {name: 1.0}
                values[flavour] = parameters[name][0]
            elif flavour == "b":
                name = next(spec.name for spec in specs if spec.family == "Norm_Zll_heavy_base")
                jac[flavour] = {name: 1.0}
                values[flavour] = parameters[name][0]
            else:
                heavy = next(spec.name for spec in specs if spec.family == "Norm_Zll_heavy_base")
                ratio = next(spec.name for spec in specs if spec.family == "Ratio_Zll_c_over_b")
                base, residual = parameters[heavy][0], parameters[ratio][0]
                jac[flavour] = {heavy: residual, ratio: base}
                values[flavour] = base * residual
        else:
            raise ValueError(f"Unsupported Zll model {settings.model!r}")
    return jac, values


def _covariance(parameters: dict[str, tuple[float, float]], names: list[str], corr: np.ndarray, index: dict[str, int]) -> np.ndarray:
    errors = np.asarray([parameters[name][1] for name in names])
    sub = np.asarray([[corr[index[a], index[b]] for b in names] for a in names])
    return sub * np.outer(errors, errors)


def _correlation_rows(
    settings: ZllNormSettings,
    parameters: dict[str, tuple[float, float]],
    corr_names: list[str],
    corr: np.ndarray,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    index = {name: i for i, name in enumerate(corr_names)}
    groups = _physical_groups(settings)
    rows = []
    weak = []
    for group in groups:
        try:
            jac, _values = _physical_jacobian(settings, group, parameters)
        except KeyError:
            continue
        primitive = sorted({name for flavour in jac.values() for name in flavour})
        if any(name not in index for name in primitive):
            continue
        covariance = _covariance(parameters, primitive, corr, index)
        positions = {name: i for i, name in enumerate(primitive)}
        jmat = np.zeros((3, len(primitive)))
        flavours = ("l", "c", "b")
        for i, flavour in enumerate(flavours):
            for name, derivative in jac[flavour].items():
                jmat[i, positions[name]] = derivative
        physical_cov = jmat @ covariance @ jmat.T
        for sf_name in corr_names:
            sf_match = SF_NAME_RE.match(sf_name)
            if not sf_match:
                continue
            sf_group = (int(sf_match.group(2)), int(sf_match.group(3)))
            if not (group[0] <= sf_group[0] and sf_group[1] <= group[1]):
                continue
            sf_cov = np.asarray([corr[index[sf_name], index[name]] * parameters[sf_name][1] * parameters[name][1] for name in primitive])
            cross = sf_cov @ jmat.T
            sf_error = parameters[sf_name][1]
            for i, flavour in enumerate(flavours):
                denominator = sf_error * np.sqrt(max(physical_cov[i, i], 0.0))
                value = cross[i] / denominator if denominator else np.nan
                rows.append({
                    "physical_nf_group": f"{group[0]}-{group[1]}",
                    "sf_parameter": sf_name,
                    "pT_low": sf_group[0],
                    "pT_high": sf_group[1],
                    "flavour": flavour,
                    "correlation": float(value),
                })
        block_names = [f"SFl_pcbt{wp}_{group[0]}_{group[1]}" for wp in (100, 90, 85, 77, 70, 65)]
        block_names = [name for name in block_names if name in index and name in parameters]
        if not block_names:
            continue
        full_names = block_names + [f"mu_{f}" for f in flavours]
        block = np.zeros((len(full_names), len(full_names)))
        sf_primitive = [name for name in block_names]
        sf_cov = _covariance(parameters, sf_primitive, corr, index)
        block[: len(block_names), : len(block_names)] = sf_cov
        for i, sf_name in enumerate(block_names):
            cross = np.asarray([corr[index[sf_name], index[name]] * parameters[sf_name][1] * parameters[name][1] for name in primitive]) @ jmat.T
            block[i, len(block_names) :] = cross
            block[len(block_names) :, i] = cross
        block[len(block_names) :, len(block_names) :] = physical_cov
        eigenvalues, eigenvectors = np.linalg.eigh(block)
        direction = eigenvectors[:, -1]
        weak.append({
            "pT_low": group[0],
            "pT_high": group[1],
            "largest_covariance_eigenvalue": float(eigenvalues[-1]),
            **{f"eigenvector_{name}": float(direction[i]) for i, name in enumerate(full_names)},
        })
    return rows, weak


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    fieldnames = []
    for row in rows:
        for name in row:
            if name not in fieldnames:
                fieldnames.append(name)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _plot_model_summary(output: Path, summary: list[dict[str, object]], tagger: str) -> None:
    import matplotlib.pyplot as plt

    selected = [row for row in summary if row["physical_tagger"] == tagger]
    if not selected:
        return
    labels = [str(row["nf_model"]).replace("factorised_to_light", "factorised-light").replace("_", "\n") for row in selected]
    x = np.arange(len(labels))
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), constrained_layout=True)
    axes[0].plot(x, [row["SF_l_rms_pull"] for row in selected], "o-", label="RMS SF_l pull")
    axes[0].plot(x, [row["SF_l_max_abs_pull"] for row in selected], "s--", label="worst |SF_l pull|")
    axes[0].set_ylabel("closure pull")
    axes[0].legend()
    axes[1].plot(x, [row["max_abs_rho_SFl_mu_l"] for row in selected], "o-", label="mu_l")
    axes[1].plot(x, [row["max_abs_rho_SFl_mu_c"] for row in selected], "o-", label="mu_c")
    axes[1].plot(x, [row["max_abs_rho_SFl_mu_b"] for row in selected], "o-", label="mu_b")
    axes[1].set_ylabel("max |physical correlation|")
    axes[1].legend()
    axes[1].set_xticks(x, labels, rotation=25, ha="right")
    fig.savefig(output / f"zll_sfl_nf_model_comparison_{tagger}.png", dpi=150)
    plt.close(fig)


def _plot_closure(output: Path, rows: list[dict[str, object]], tagger: str) -> None:
    import matplotlib.pyplot as plt

    selected = [row for row in rows if row["physical_tagger"] == tagger]
    models = sorted({str(row["nf_model"]) for row in selected})
    if not models:
        return
    fig, axes = plt.subplots(3, 1, figsize=(11, 9), sharex=True, constrained_layout=True)
    for axis, flavour in zip(axes, ("l", "c", "b")):
        for model in models:
            points = sorted((row for row in selected if row["nf_model"] == model and row["flavour"] == flavour), key=lambda r: int(r["pt_low"]))
            if points:
                axis.plot([f"{r['pt_low']}-{r['pt_high']}" for r in points], [r["fit_value"] / r["truth_value"] for r in points], "o-", label=model)
        axis.axhline(1.0, color="black", lw=0.8)
        axis.set_ylabel(f"{flavour}: fit/truth")
    axes[0].legend(fontsize=8, ncol=2)
    axes[-1].set_xlabel("pT bin")
    fig.savefig(output / f"zll_effective_nf_closure_{tagger}.png", dpi=150)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--settings-dir", type=Path, default=Path("Fit/settings/fullstat_run3"))
    parser.add_argument("--log-dir", type=Path, default=Path("/tmp"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    effective_rows: list[dict[str, object]] = []
    correlation_rows: list[dict[str, object]] = []
    weak_rows: list[dict[str, object]] = []
    summary: list[dict[str, object]] = []
    score_summary: list[dict[str, object]] = []
    oracle_summary: list[dict[str, object]] = []

    for path in sorted(args.settings_dir.glob("zll_*.ini")):
        if (
            "_norm_" not in path.stem
            and "_score_" not in path.stem
            and "_oracle_nf_" not in path.stem
        ):
            continue
        settings = _read_settings(path)
        tagger, kind, label = _tagger_and_kind(path, settings)
        try:
            root_file = _fit_root(settings)
            fit_text = _fit_text(root_file)
            parameters = _fit_parameters(fit_text)
            root_metrics = _root_metrics(root_file)
            root_dir = root_file.parent.parent
            points = _read_points(args.output / f"fit_{path.stem}")
            truth = _truth_sfl(_truth_log_for(path.stem, tagger, args.log_dir))
            sfl = _sfl_metrics(parameters, truth)
        except (FileNotFoundError, RuntimeError, KeyError, ValueError) as exc:
            print(f"skip {path.name}: {exc}")
            continue

        physical = _physical_rows(points, parameters)
        model = settings["normalisation.zll"]["model"].strip()
        for row in physical:
            effective_rows.append({
                "physical_tagger": tagger,
                "nf_model": model,
                "fit_name": path.stem,
                "score_model": label if kind == "score" else "none",
                "pT_scheme": _scheme(settings),
                **row,
            })

        corr_file = root_dir / "CorrelationMatrix.yaml"
        if corr_file.exists():
            corr_names, corr = _correlation(corr_file)
            physical_corr, weak = _correlation_rows(
                _zll_model_settings(settings), parameters, corr_names, corr
            )
            for row in physical_corr:
                correlation_rows.append({
                    "physical_tagger": tagger,
                    "nf_model": model,
                    "fit_name": path.stem,
                    "score_model": label if kind == "score" else "none",
                    "pT_scheme": _scheme(settings),
                    **row,
                })
            for row in weak:
                weak_rows.append({
                    "physical_tagger": tagger,
                    "nf_model": model,
                    "fit_name": path.stem,
                    "score_model": label if kind == "score" else "none",
                    **row,
                })

        if kind == "oracle_nf":
            model_corr = [row for row in correlation_rows if row["fit_name"] == path.stem]
            oracle_summary.append({
                "physical_tagger": tagger,
                "oracle_case": path.stem.split("_oracle_nf_", 1)[1],
                "fit_name": path.stem,
                **root_metrics,
                **sfl,
                "fixed_parameter_count": sum(
                    1 for _name, (_value, error) in parameters.items()
                    if abs(error) <= 1e-12
                ),
                "boundary_parameter_count": sum(
                    1 for _name, (value, _error) in parameters.items()
                    if value <= 0.300001 or value >= 1.999999
                ),
                "max_abs_rho_SFl_mu_l": max((abs(float(row["correlation"])) for row in model_corr if row["flavour"] == "l"), default=np.nan),
                "max_abs_rho_SFl_mu_c": max((abs(float(row["correlation"])) for row in model_corr if row["flavour"] == "c"), default=np.nan),
                "max_abs_rho_SFl_mu_b": max((abs(float(row["correlation"])) for row in model_corr if row["flavour"] == "b"), default=np.nan),
            })
        elif kind == "norm":
            nf_pulls = [abs(float(row["pull"])) for row in physical if np.isfinite(float(row["pull"]))]
            nf_rel = [abs(float(row["relative_delta"])) for row in physical if np.isfinite(float(row["relative_delta"]))]
            model_corr = [row for row in correlation_rows if row["fit_name"] == path.stem]
            summary.append({
                "physical_tagger": tagger,
                "nf_model": model,
                "fit_name": path.stem,
                "pT_scheme": _scheme(settings),
                **root_metrics,
                **sfl,
                "effective_NF_max_abs_pull": max(nf_pulls, default=np.nan),
                "effective_NF_rms_pull": float(np.sqrt(np.mean(np.square(nf_pulls)))) if nf_pulls else np.nan,
                "effective_NF_max_relative_deviation": max(nf_rel, default=np.nan),
                "max_abs_rho_SFl_mu_l": max((abs(float(row["correlation"])) for row in model_corr if row["flavour"] == "l"), default=np.nan),
                "max_abs_rho_SFl_mu_c": max((abs(float(row["correlation"])) for row in model_corr if row["flavour"] == "c"), default=np.nan),
                "max_abs_rho_SFl_mu_b": max((abs(float(row["correlation"])) for row in model_corr if row["flavour"] == "b"), default=np.nan),
            })
        else:
            score_summary.append({
                "physical_tagger": tagger,
                "nf_model": model,
                "score_model": label,
                "fit_name": path.stem,
                "pT_scheme": _scheme(settings),
                **root_metrics,
                **sfl,
                "effective_NF_max_abs_pull": max((abs(float(row["pull"])) for row in physical), default=np.nan),
                "effective_NF_rms_pull": float(np.sqrt(np.mean(np.square([float(row["pull"]) for row in physical])))) if physical else np.nan,
            })

    _write_csv(args.output / "zll_effective_nf_fit_comparison.csv", effective_rows)
    _write_csv(args.output / "zll_physical_basis_correlations.csv", correlation_rows)
    _write_csv(args.output / "zll_weak_directions.csv", weak_rows)
    _write_csv(args.output / "zll_nf_model_summary.csv", summary)
    _write_csv(args.output / "zll_score_fit_summary.csv", score_summary)
    # Keep the explicit public name alongside the historical filename.  The
    # latter is already consumed by older local summaries, while the former
    # makes the oracle table unambiguous when it is used outside this script.
    _write_csv(args.output / "zll_oracle_summary.csv", oracle_summary)
    _write_csv(args.output / "zll_oracle_nf_summary.csv", oracle_summary)
    for tagger in ("GN2v01", "GN2Flip"):
        _plot_closure(args.output, effective_rows, tagger)
        _plot_model_summary(args.output, summary, tagger)
    print(f"wrote {len(effective_rows)} effective-NF rows, {len(correlation_rows)} correlation rows, {len(weak_rows)} weak-direction rows")
    print(f"wrote {len(summary)} normalisation summaries, {len(oracle_summary)} oracle summaries and {len(score_summary)} score summaries")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
