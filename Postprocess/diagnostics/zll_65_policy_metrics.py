#!/usr/bin/env python3
"""Summarise the direct-GN2v01 light-PCBT65 policy study.

The tied policy has one fitted parameter for the physical 70--65 union.  This
diagnostic therefore reports both canonical 70/65 truth values and the exact
sum-first union truth used to assess the shared parameter.  Fixed 65 points
are retained in the point table but are not counted as fitted SF closure
points in the summary.
"""

from __future__ import annotations

import argparse
import configparser
import csv
import re
from pathlib import Path

import numpy as np
import yaml

from config_tools import arguments_utils, truth_reference
from config_tools.parameter_policy import sf_parameter_wp
from plot_tools.sf_result_lookup import _read_constant_normfactor

from zll_fit_metrics import (
    PT_BINS,
    _correlation,
    _fit_parameters,
    _fit_root,
    _fit_text,
    _root_metrics,
    _write_csv,
)


SF_NAME_RE = re.compile(r"^SFl_pcbt(\d+)_(\d+)_(\d+)$")
NF_NAME_RE = re.compile(r"^Norm_Zll_(l|c|b)_(\d+)_(\d+)$")
WPS = ("90", "85", "77", "70", "65")


def _settings_args(path: Path):
    parser = arguments_utils.parser_arguments()
    parsed = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(parsed, parser)


def _generated_config(settings: configparser.ConfigParser) -> Path:
    root = Path(settings["paths"]["output_root"].strip())
    config_dir = root / "configs"
    products = sorted(config_dir.glob("*.config"))
    if len(products) != 1:
        raise FileNotFoundError(
            f"expected exactly one generated config under {config_dir}, "
            f"found {len(products)}"
        )
    return products[0]


def _policy(settings: configparser.ConfigParser) -> str:
    return settings.get("scale_factor_policy.zll", "light_65", fallback="free").strip().lower()


def _score_label(settings: configparser.ConfigParser) -> str:
    if settings.has_option("region_split.zll_raw_gn2", "enabled") and settings.getboolean(
        "region_split.zll_raw_gn2", "enabled"
    ):
        return "raw65_3p5"
    if settings.has_option("region_split.zll_c_vs_light", "enabled") and settings.getboolean(
        "region_split.zll_c_vs_light", "enabled"
    ):
        parents = settings.get("region_split.zll_c_vs_light", "parents", fallback="")
        edge = settings.get("region_split.zll_c_vs_light", "edges", fallback="")
        return f"cvslight_{parents.replace(' ', '')}_{edge.replace('[', '').replace(']', '').replace('.', 'p')}"
    return "unsplit"


def _fixed_value(config_file: Path, name: str) -> tuple[float, float] | None:
    return _read_constant_normfactor(config_file, name)


def _effective_parameter(args, wp: str, lo: int, hi: int) -> str:
    effective = sf_parameter_wp(args, "l", wp)
    return f"SFl_pcbt{effective}_{lo}_{hi}"


def _truth(args, wp: str, lo: int, hi: int, policy: str):
    individual = truth_reference.truth_sf_pcbt(
        args, "l", wp, lo, hi, scope="global_ttbar"
    )
    if policy == "tie_to_70" and wp in {"70", "65"}:
        target = truth_reference.truth_sf_union_pcbt(
            args, "l", ("70", "65"), lo, hi, scope="global_ttbar"
        )
    else:
        target = individual
    return individual, target


def _fit_point(
    args,
    parameters: dict[str, tuple[float, float]],
    config_file: Path,
    wp: str,
    lo: int,
    hi: int,
    policy: str,
):
    name = _effective_parameter(args, wp, lo, hi)
    fitted = parameters.get(name)
    if fitted is None:
        fitted = _fixed_value(config_file, name)
    if fitted is None:
        raise RuntimeError(f"missing fitted/fixed point {name} in {config_file}")
    individual, target = _truth(args, wp, lo, hi, policy)
    value, error = fitted
    is_floating = name in parameters
    combined = float(np.hypot(error, target.ratio_error))
    pull = (value - target.ratio) / combined if combined else np.nan
    return {
        "wp": wp,
        "pt_low": lo,
        "pt_high": hi,
        "parameter_name": name,
        "fit_value": float(value),
        "fit_uncertainty": float(error),
        "is_floating": int(is_floating),
        "truth_individual": float(individual.ratio),
        "truth_individual_uncertainty": float(individual.ratio_error),
        "truth_policy_target": float(target.ratio),
        "truth_policy_uncertainty": float(target.ratio_error),
        "residual_to_policy_target": float(value - target.ratio),
        "pull_to_policy_target": float(pull),
        "policy": policy,
    }


def _physical_correlations(
    parameters: dict[str, tuple[float, float]],
    correlation_file: Path,
    point_rows: list[dict[str, object]],
) -> dict[str, float]:
    names, matrix = _correlation(correlation_file)
    index = {name: idx for idx, name in enumerate(names)}
    result = {flavour: np.nan for flavour in ("l", "c", "b")}
    for row in point_rows:
        if not row["is_floating"]:
            continue
        sf_name = str(row["parameter_name"])
        if sf_name not in index or sf_name not in parameters:
            continue
        pt_low = int(row["pt_low"])
        pt_high = int(row["pt_high"])
        sf_error = parameters[sf_name][1]
        for flavour in ("l", "c", "b"):
            nf_name = f"Norm_Zll_{flavour}_{pt_low}_{pt_high}"
            if nf_name not in index or nf_name not in parameters:
                continue
            nf_error = parameters[nf_name][1]
            value = matrix[index[sf_name], index[nf_name]]
            if np.isfinite(value):
                result[flavour] = max(
                    float(result[flavour]) if np.isfinite(result[flavour]) else 0.0,
                    abs(float(value)),
                )
    return result


def _plot_policy_summary(output: Path, rows: list[dict[str, object]]) -> None:
    """Write one compact comparison plot for the tested 65 policies.

    This is deliberately a fit-summary plot, not a threshold scan: the
    categories are the actual policy fits and the fixed-parameter count is
    shown separately so a fixed point is not mistaken for a closure pull.
    """
    import matplotlib.pyplot as plt

    selected = [
        row for row in rows
        if row["physical_tagger"] == "GN2v01"
        and row["score_model"] == "cvslight_100-90,90-85,85-77,77-70_0p90"
    ]
    if not selected:
        return
    order = {"tie_to_70": 0, "fixed_one": 1, "truth": 2}
    selected.sort(key=lambda row: order.get(str(row["policy"]), 99))
    labels = [str(row["policy"]).replace("_", "\n") for row in selected]
    x = np.arange(len(selected))
    fig, axes = plt.subplots(3, 1, figsize=(8.2, 8.0), sharex=True,
                             constrained_layout=True)
    axes[0].bar(x, [float(row["SF_l_max_abs_pull"]) for row in selected],
                color="#4C78A8")
    axes[0].set_ylabel("worst |SF_l pull|")
    axes[1].bar(x, [float(row["SF_l_rms_pull"]) for row in selected],
                color="#F58518")
    axes[1].set_ylabel("RMS SF_l pull")
    axes[2].bar(x, [float(row["SF_l_mean_uncertainty"]) for row in selected],
                color="#54A24B", label="mean uncertainty")
    axes[2].set_ylabel("mean SF_l unc.")
    for axis in axes:
        axis.grid(axis="y", alpha=0.25)
        axis.tick_params(axis="both", labelsize=9)
    axes[2].set_xticks(x, labels)
    axes[0].set_title("GN2v01 PCBT65 light-SF policy study", fontsize=12)
    axes[2].text(
        1.0, 0.96,
        "fixed-one/truth omit PCBT65 from floating-pull summaries",
        transform=axes[2].transAxes, ha="right", va="top", fontsize=8,
    )
    fig.savefig(output / "zll_65_policy_comparison.png", dpi=150)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--settings-dir", type=Path, default=Path("Fit/settings/fullstat_run3"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    point_rows: list[dict[str, object]] = []
    summary_rows: list[dict[str, object]] = []

    for path in sorted(args.settings_dir.glob("zll_*_65_policy_*.ini")):
        settings = configparser.ConfigParser(
            interpolation=None, delimiters=("="), comment_prefixes=("#", ";")
        )
        settings.read(path)
        tagger = settings["zll"]["tagger"].strip()
        policy = _policy(settings)
        root_file = _fit_root(settings)
        fit_text = _fit_text(root_file)
        parameters = _fit_parameters(fit_text)
        config_file = _generated_config(settings)
        fit_args = _settings_args(path)
        rows = [
            _fit_point(fit_args, parameters, config_file, wp, lo, hi, policy)
            for lo, hi in PT_BINS
            for wp in WPS
        ]
        for row in rows:
            point_rows.append(
                {
                    "physical_tagger": tagger,
                    "fit_name": path.stem,
                    "score_model": _score_label(settings),
                    **row,
                }
            )

        unique_floating = {}
        for row in rows:
            if row["is_floating"]:
                unique_floating[str(row["parameter_name"])] = row
        pulls = [float(row["pull_to_policy_target"]) for row in unique_floating.values()]
        errors = [float(row["fit_uncertainty"]) for row in unique_floating.values()]
        metrics = _root_metrics(root_file)
        corr_file = root_file.parent.parent / "CorrelationMatrix.yaml"
        correlations = _physical_correlations(parameters, corr_file, rows)
        summary_rows.append(
            {
                "physical_tagger": tagger,
                "fit_name": path.stem,
                "score_model": _score_label(settings),
                "policy": policy,
                **metrics,
                "floating_SFl_points": len(unique_floating),
                "SF_l_max_abs_pull": max((abs(value) for value in pulls), default=np.nan),
                "SF_l_rms_pull": float(np.sqrt(np.mean(np.square(pulls)))) if pulls else np.nan,
                "SF_l_mean_uncertainty": float(np.mean(errors)) if errors else np.nan,
                "SF_l_max_uncertainty": max(errors, default=np.nan),
                "max_abs_rho_SFl_mu_l": correlations["l"],
                "max_abs_rho_SFl_mu_c": correlations["c"],
                "max_abs_rho_SFl_mu_b": correlations["b"],
                "boundary_parameter_count": sum(
                    1
                    for value, _error in parameters.values()
                    if value <= 0.300001 or value >= 1.999999
                ),
            }
        )

    _write_csv(args.output / "zll_65_policy_points.csv", point_rows)
    _write_csv(args.output / "zll_65_policy_summary.csv", summary_rows)
    _plot_policy_summary(args.output, summary_rows)
    print(f"wrote {len(point_rows)} policy point rows and {len(summary_rows)} summaries")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
