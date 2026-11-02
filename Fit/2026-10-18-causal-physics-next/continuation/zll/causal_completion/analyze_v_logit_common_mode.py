#!/usr/bin/env python3
"""Test one covariance-weighted common usable-SV logit mode at source level.

For each truth-flavour × pT × exclusive-PCBT × C-child parent, the mode acts
only on the usable-SV/no-usable-SV odds. It preserves the C-child parent yield
and the conditional mass distribution within the usable-SV state. This is a
source/Fisher screen, not an exact likelihood fit.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[2]
sys.path.insert(0, str(CAMPAIGN / "tools"))

import analyze_zll_causal_oracles as oracle
import analyze_zll_joint_response_geometry as geometry


RESULTS = CAMPAIGN / "continuation/zll/results"
GENERATORS = ("MadGraph", "Powheg")
CHILDREN = ("C_low_t0p90", "C_high_t0p90")


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty output: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    import hashlib
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sigmoid(value: float) -> float:
    if value >= 0:
        z = math.exp(-value)
        return 1.0 / (1.0 + z)
    z = math.exp(value)
    return z / (1.0 + z)


def logit_fraction(y: np.ndarray, v: np.ndarray, context: str) -> tuple[float, float, float]:
    no_sv = float(y[0])
    usable = math.fsum(map(float, y[1:]))
    v_no = float(v[0])
    v_usable = math.fsum(map(float, v[1:]))
    if (not all(math.isfinite(x) for x in (no_sv, usable, v_no, v_usable))
            or no_sv <= 0 or usable <= 0 or v_no < 0 or v_usable < 0):
        raise RuntimeError(
            f"Invalid usable-SV support for {context}: noSV={no_sv}, usable={usable}, "
            f"Sumw2=({v_no},{v_usable})"
        )
    total = no_sv + usable
    fraction = usable / total
    if not 0 < fraction < 1:
        raise RuntimeError(f"Usable-SV fraction is not interior for {context}: {fraction}")
    # Delta-method variance of log(usable/noSV), with the disjoint states treated
    # as independent weighted bins. This is the same diagonal-Sumw2 metric used
    # by the existing source influence screen.
    variance = v_no / (no_sv * no_sv) + v_usable / (usable * usable)
    return math.log(usable / no_sv), variance, fraction


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=HERE)
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    paths = {
        "geometry": out / "ZLL_V_LOGIT_COMMON_MODE_GEOMETRY.csv",
        "coordinates": out / "ZLL_V_LOGIT_COMMON_MODE_COORDINATES.csv",
        "sf": out / "ZLL_V_LOGIT_COMMON_MODE_SF_INFLUENCE.csv",
        "plot_png": out / "ZLL_V_LOGIT_COMMON_MODE_SF_INFLUENCE.png",
        "plot_pdf": out / "ZLL_V_LOGIT_COMMON_MODE_SF_INFLUENCE.pdf",
        "provenance": out / "ZLL_V_LOGIT_COMMON_MODE_PROVENANCE.json",
    }
    if any(path.exists() for path in paths.values()):
        raise FileExistsError("Existing V-logit common-mode result found; refusing overwrite")

    prior = json.loads((RESULTS / "ZLL_JOINT_RESPONSE_PROVENANCE.json").read_text(encoding="utf-8"))
    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        templates = oracle.load_templates(files)
        truth = oracle.load_direct_truth()
        configs = {g: oracle.config_path(g) for g in oracle.GENERATORS}
        for config in configs.values():
            if not config.is_file():
                raise FileNotFoundError(f"Missing exact generated fit config: {config}")
        for sample, expected_hash in prior["input_root_sha256"].items():
            path = oracle.INPUTS / sample
            if not path.is_file():
                raise FileNotFoundError(f"Missing staged input from audited lineage: {path}")
            observed = sha256(path)
            if observed != expected_hash:
                raise RuntimeError(f"Staged ROOT differs from audited lineage: {path}")

        coordinates = []
        records = {}
        for region in oracle.REGIONS:
            if region.kind != "normal" or region.child != CHILDREN[0]:
                continue
            for flavour in oracle.FLAVOURS:
                for low, high in oracle.PT_BINS:
                    for child in CHILDREN:
                        match = next(r for r in oracle.REGIONS if r.kind == "normal"
                                     and r.interval == region.interval and r.child == child)
                        key = (flavour, low, high, region.interval, region.parameter, child)
                        source = {}
                        for g in ("Sherpa", *GENERATORS):
                            y, v = templates[(oracle.PRIMARY[g], match.key, flavour, low, high)]
                            ell, var, fraction = logit_fraction(y, v, f"{g}/{key}")
                            source[g] = {"logit": ell, "variance": var, "fraction": fraction,
                                         "sumw": float(np.sum(y)), "sumw2": float(np.sum(v))}
                        rec = {"key": key, "source": source}
                        records[key] = rec
                        coordinates.append(key)
        expected = len(oracle.FLAVOURS) * len(oracle.PT_BINS) * len(oracle.NORMAL) * len(CHILDREN)
        if len(coordinates) != expected:
            raise RuntimeError(f"Expected {expected} V coordinates, found {len(coordinates)}")

        # A pooled diagonal covariance in log-odds space gives one shared
        # physically bounded mode, while the two sources retain independent
        # fitted amplitudes.
        residuals = {g: [] for g in GENERATORS}
        pooled_sigmas = []
        for key in coordinates:
            rec = records[key]
            ref = rec["source"]["Sherpa"]
            deltas, residual_vars = {}, {}
            for g in GENERATORS:
                src = rec["source"][g]
                deltas[g] = src["logit"] - ref["logit"]
                residual_vars[g] = src["variance"] + ref["variance"]
            pooled = 0.5 * (residual_vars["MadGraph"] + residual_vars["Powheg"])
            if not math.isfinite(pooled) or pooled <= 0:
                raise RuntimeError(f"Invalid pooled logit variance for {key}: {pooled}")
            sigma = math.sqrt(pooled)
            pooled_sigmas.append(sigma)
            for g in GENERATORS:
                residuals[g].append(deltas[g] / sigma)
            rec["deltas"] = deltas
            rec["residual_vars"] = residual_vars
            rec["sigma"] = sigma

        q = {g: np.asarray(residuals[g], dtype=float) for g in GENERATORS}
        matrix = np.vstack([q[g] for g in GENERATORS])
        _u, singular, vh = np.linalg.svd(matrix, full_matrices=False)
        mode = vh[0]
        amplitudes = {g: float(np.dot(q[g], mode)) for g in GENERATORS}
        if sum(amplitudes.values()) < 0:
            mode = -mode
            amplitudes = {g: float(np.dot(q[g], mode)) for g in GENERATORS}
        total_energy = float(np.sum(matrix * matrix))
        one_fraction = float(singular[0] ** 2 / total_energy) if total_energy else math.nan
        cosine = float(np.dot(q["MadGraph"], q["Powheg"]) /
                       (np.linalg.norm(q["MadGraph"]) * np.linalg.norm(q["Powheg"])))
        residual_q = {g: q[g] - amplitudes[g] * mode for g in GENERATORS}
        residual_energy = float(sum(np.dot(residual_q[g], residual_q[g]) for g in GENERATORS))

        # Apply the shared mode as an odds migration, preserving each C-child
        # yield and the two-bin conditional valid-SV mass proportions.
        transformed = {
            g: {(r.key, f, low, high): tuple(a.copy() for a in templates[(oracle.PRIMARY[g], r.key, f, low, high)])
                for r in oracle.REGIONS for f in oracle.FLAVOURS for low, high in oracle.PT_BINS}
            for g in GENERATORS
        }
        target_rows = []
        for j, key in enumerate(coordinates):
            flavour, low, high, interval, parameter, child = key
            sigma = pooled_sigmas[j]
            physical_mode = sigma * float(mode[j])
            match = next(r for r in oracle.REGIONS if r.kind == "normal"
                         and r.interval == interval and r.child == child)
            for g in GENERATORS:
                rec = records[key]
                before = rec["source"][g]
                correction = amplitudes[g] * physical_mode
                after_logit = before["logit"] - correction
                after_fraction = sigmoid(after_logit)
                y, v = templates[(oracle.PRIMARY[g], match.key, flavour, low, high)]
                no_sv = float(y[0]); usable = math.fsum(map(float, y[1:]))
                total = no_sv + usable
                new_no = total * (1.0 - after_fraction)
                new_valid = total * after_fraction
                if min(new_no, new_valid) <= 0 or min(no_sv, usable) <= 0:
                    raise RuntimeError(f"Non-positive endpoint in V mode for {g}/{key}")
                factors = np.array([new_no / no_sv, new_valid / usable, new_valid / usable])
                transformed[g][(match.key, flavour, low, high)] = (y * factors, v * factors * factors)
                target_rows.append({
                    "generator": g, "truth_flavour": flavour, "pt_low_GeV": low,
                    "pt_high_GeV": high, "exclusive_pc_bt_interval": interval,
                    "pcbt_parameter": parameter, "cvsl_child": child,
                    "source_usable_sv_fraction": f"{before['fraction']:.12g}",
                    "Sherpa_usable_sv_fraction": f"{rec['source']['Sherpa']['fraction']:.12g}",
                    "source_logit_residual_vs_Sherpa": f"{rec['deltas'][g]:.12g}",
                    "pooled_logit_residual_sigma": f"{sigma:.12g}",
                    "common_mode_logit_shift_per_unit": f"{physical_mode:.12g}",
                    "generator_amplitude": f"{amplitudes[g]:.12g}",
                    "applied_logit_correction": f"{correction:.12g}",
                    "after_mode_usable_sv_fraction": f"{after_fraction:.12g}",
                    "C_child_total_preserved": "true",
                    "conditional_valid_SV_mass_shape_preserved": "true",
                })

        sf_rows = []
        candidate_rows = []
        movements = {}
        for g in GENERATORS:
            sample = oracle.PRIMARY[g]
            base = {(r.key, f, low, high): tuple(a.copy() for a in templates[(sample, r.key, f, low, high)])
                    for r in oracle.REGIONS for f in oracle.FLAVOURS for low, high in oracle.PT_BINS}
            _, base_summary = geometry.fit_source_metrics(g, "baseline", base, templates, truth, configs[g])
            _, after_summary = geometry.fit_source_metrics(g, "common_V_logit_mode", transformed[g], templates, truth, configs[g])
            movements[g] = np.asarray([
                (base_summary["shifts"][n]["delta"] - after_summary["shifts"][n]["delta"])
                / base_summary["shifts"][n]["sigma"] for n in geometry.SF_NAMES
            ])
            before_pulls = []
            after_pulls = []
            for name in geometry.SF_NAMES:
                b = base_summary["shifts"][name]
                a = after_summary["shifts"][name]
                before_pull = b["delta"] / b["sigma"]
                after_pull = a["delta"] / b["sigma"]
                before_pulls.append(before_pull); after_pulls.append(after_pull)
                sf_rows.append({
                    "generator": g, "sfl_coordinate": name,
                    "baseline_delta_sf": f"{b['delta']:.12g}",
                    "baseline_sigma": f"{b['sigma']:.12g}",
                    "baseline_pull": f"{before_pull:.12g}",
                    "after_common_V_mode_delta_sf": f"{a['delta']:.12g}",
                    "after_common_V_mode_pull_on_baseline_sigma": f"{after_pull:.12g}",
                    "pull_removed_by_common_V_mode": f"{before_pull-after_pull:.12g}",
                })
            before_rms = math.sqrt(float(np.mean(np.square(before_pulls))))
            after_rms = math.sqrt(float(np.mean(np.square(after_pulls))))
            before_leverage = base_summary["sf_leverage_chi2"]
            after_leverage = after_summary["sf_leverage_chi2"]
            candidate_rows.append({
                "topology": "Zll", "generator": g,
                "physical_mode": "one pooled covariance-weighted usable-SV/no-SV logit mode",
                "conditioning": "truth flavour × probe pT × normal exclusive-PCBT parent × fixed CvsLight child; valid-SV mass shape fixed",
                "generator_amplitude": f"{amplitudes[g]:.12g}",
                "both_generators_same_ray": str(amplitudes["MadGraph"] * amplitudes["Powheg"] > 0).lower(),
                "covariance_weighted_source_cosine_MG_Powheg": f"{cosine:.12g}",
                "one_mode_fraction_two_generator_source_matrix": f"{one_fraction:.12g}",
                "source_residual_energy_after_mode_fraction": f"{residual_energy/total_energy:.12g}" if total_energy else "",
                "baseline_SFl_pull_RMS": f"{before_rms:.12g}",
                "after_common_V_mode_SFl_pull_RMS": f"{after_rms:.12g}",
                "SFl_driving_residual_reduction": f"{(before_leverage-after_leverage)/before_leverage:.12g}" if before_leverage else "",
                "affected_coordinates": ";".join(n for n, p in zip(geometry.SF_NAMES, before_pulls) if abs(p) >= 2),
                "max_SF_error_ratio": "not_fitted", "max_abs_rho_mode_SFl": "not_fitted",
                "fit_status_covQual": "source_oracle_only_no_exact_fit",
                "data_control_handle": "observed CvsLight child × usable-SV/no-SV fit states; exact profile constraint not tested",
                "injection": "not_run; only considered if common-mode source projection passes no-harm",
                "decision": "source_candidate_only_no_promotion_without_exact_monotonic_fit_and_injection",
            })

        movement_cosine = float(np.dot(movements["MadGraph"], movements["Powheg"]) /
                                (np.linalg.norm(movements["MadGraph"]) * np.linalg.norm(movements["Powheg"])))
        movement_s = np.linalg.svd(np.vstack([movements["MadGraph"], movements["Powheg"]]), compute_uv=False)
        movement_one = float(movement_s[0] ** 2 / np.sum(movement_s * movement_s))
        summary_rows = [{
            "metric": "common_V_logit_source_mode",
            "coordinate_count": len(coordinates), "covariance_weighted_MG_Powheg_cosine": f"{cosine:.12g}",
            "one_mode_fraction_source_matrix": f"{one_fraction:.12g}",
            "MadGraph_amplitude": f"{amplitudes['MadGraph']:.12g}",
            "Powheg_amplitude": f"{amplitudes['Powheg']:.12g}",
            "same_positive_physical_ray": str(amplitudes["MadGraph"] > 0 and amplitudes["Powheg"] > 0).lower(),
            "source_residual_energy_fraction": f"{residual_energy/total_energy:.12g}" if total_energy else "",
            "SF_influence_correction_cosine": f"{movement_cosine:.12g}",
            "SF_influence_correction_one_mode_fraction": f"{movement_one:.12g}",
            "definition": "rank-1 right singular vector of MG/Powheg usable-SV logit residuals, whitened by pooled delta-method Sumw2 variance; separate generator amplitudes",
            "transformation": "bounded odds shift in each C child; preserve C-child SumW, usable-SV conditional mSV shape, and scale Sumw2 quadratically",
            "exact_fit": "not_run_source_projection_gate_only",
            "limitation": "data control power, workspace interpolation and injection recovery remain untested",
        }]

        write_csv(paths["geometry"], summary_rows)
        write_csv(paths["coordinates"], target_rows)
        write_csv(paths["sf"], sf_rows)

        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        x = np.arange(len(geometry.SF_NAMES))
        fig, ax = plt.subplots(figsize=(11.5, 5.0), constrained_layout=True)
        for g, offset, color in (("MadGraph", -0.19, "#f58518"), ("Powheg", 0.19, "#e45756")):
            rows = [r for r in sf_rows if r["generator"] == g]
            ax.bar(x + offset, [float(r["baseline_pull"]) for r in rows], 0.36,
                   color=color, alpha=0.38, label=f"{g} baseline")
            ax.scatter(x + offset, [float(r["after_common_V_mode_pull_on_baseline_sigma"]) for r in rows],
                       color=color, marker="x", s=44, label=f"{g} after common V mode")
        ax.axhline(0, color="black", linewidth=0.7)
        ax.set_xticks(x, [n.replace("SFl_pcbt", "").replace("_", "–") for n in geometry.SF_NAMES], rotation=60, ha="right")
        ax.set_ylabel("linearized $SF_l$ pull")
        ax.set_title("One bounded common usable-SV logit source mode")
        ax.grid(axis="y", alpha=0.25)
        ax.legend(frameon=False, fontsize=8, ncol=2)
        fig.savefig(paths["plot_png"], dpi=180)
        fig.savefig(paths["plot_pdf"])
        plt.close(fig)

        paths["provenance"].write_text(json.dumps({
            "source_lineage": "ZLL_JOINT_RESPONSE_PROVENANCE.json SHA-256 inputs reverified before use",
            "coordinates": len(coordinates), "source_residual_variance": "alternative plus Sherpa delta-method logit Sumw2; pooled diagonal covariance averages MG and Powheg residual variances",
            "mode": "rank-one SVD in pooled whitened usable-SV logit residual space",
            "amplitudes": amplitudes, "same_positive_ray": amplitudes["MadGraph"] > 0 and amplitudes["Powheg"] > 0,
            "one_mode_fraction": one_fraction, "source_cosine": cosine,
            "SF_influence_correction_cosine": movement_cosine,
            "SF_influence_correction_one_mode_fraction": movement_one,
            "exact_fit": False,
            "decision": "source-level bounded common V candidate only; exact fit/injection deferred to no-harm and data-identifiability gates",
        }, indent=2) + "\n", encoding="utf-8")
    finally:
        for root_file in files.values():
            root_file.Close()

    print(f"Wrote common V-logit source projection to {out}")


if __name__ == "__main__":
    main()
