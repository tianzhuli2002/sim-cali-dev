#!/usr/bin/env python3
"""Project the Zll source residuals onto a common fit-visible C×V mode.

The four conditional cells are C-low/C-high crossed with no-usable-SV / usable-SV,
within each truth-flavour × probe-pT × normal exclusive-PCBT parent.  The
covariance metric is formed from Sumw2 after parent normalization.  The leading
two-generator mode is an oracle decomposition; it does not define an exact
profiled nuisance or establish injection identifiability.
"""

from __future__ import annotations

import csv
import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[2]
FIT = CAMPAIGN.parent
TOOLS = CAMPAIGN / "tools"
RESULTS = CAMPAIGN / "continuation/zll/results"
OUT = HERE
sys.path.insert(0, str(TOOLS))

import analyze_zll_causal_oracles as oracle  # noqa: E402
import analyze_zll_joint_response_geometry as geometry  # noqa: E402

GENERATORS = ("MadGraph", "Powheg")
CHILDREN = ("C_low_t0p90", "C_high_t0p90")
STATE_NAMES = ("no_usable_SV", "usable_SV")
MODE_CSV = OUT / "ZLL_CV_COMMON_MODE_GEOMETRY.csv"
SF_CSV = OUT / "ZLL_CV_COMMON_MODE_SF_INFLUENCE.csv"
CANDIDATE_CSV = OUT / "ZLL_CV_COMMON_MODE_CANDIDATE.csv"
PLOT_PNG = OUT / "ZLL_CV_COMMON_MODE_SOURCE_AND_RESIDUAL.png"
PLOT_PDF = OUT / "ZLL_CV_COMMON_MODE_SOURCE_AND_RESIDUAL.pdf"


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty output: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def file_sha256(path: Path) -> str:
    import hashlib
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def normalized_covariance(y: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    total = math.fsum(map(float, y))
    if not math.isfinite(total) or total <= 0 or np.any(~np.isfinite(y)) or np.any(~np.isfinite(v)) or np.any(v < 0):
        raise RuntimeError(f"Invalid conditional parent yields: total={total}, y={y}, sumw2={v}")
    p = y / total
    jac = (np.eye(len(y)) - p[:, None] * np.ones((1, len(y)))) / total
    cov = jac @ np.diag(v) @ jac.T
    return p, 0.5 * (cov + cov.T)


def conditional_cv(y: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Collapse the maintained 2×3 C×mSV histograms to a 2×2 C×V table."""
    y2, v2 = y.reshape(2, 3), v.reshape(2, 3)
    out_y = np.column_stack((y2[:, 0], y2[:, 1] + y2[:, 2])).reshape(-1)
    out_v = np.column_stack((v2[:, 0], v2[:, 1] + v2[:, 2])).reshape(-1)
    return out_y, out_v


def main() -> None:
    global OUT, MODE_CSV, SF_CSV, CANDIDATE_CSV, PLOT_PNG, PLOT_PDF
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=HERE)
    args = parser.parse_args()
    OUT = args.output_dir
    MODE_CSV = OUT / "ZLL_CV_COMMON_MODE_GEOMETRY.csv"
    SF_CSV = OUT / "ZLL_CV_COMMON_MODE_SF_INFLUENCE.csv"
    CANDIDATE_CSV = OUT / "ZLL_CV_COMMON_MODE_CANDIDATE.csv"
    PLOT_PNG = OUT / "ZLL_CV_COMMON_MODE_SOURCE_AND_RESIDUAL.png"
    PLOT_PDF = OUT / "ZLL_CV_COMMON_MODE_SOURCE_AND_RESIDUAL.pdf"
    OUT.mkdir(parents=True, exist_ok=True)
    provenance_path = OUT / "ZLL_CV_COMMON_MODE_PROVENANCE.json"
    if any(path.exists() for path in (MODE_CSV, SF_CSV, CANDIDATE_CSV, PLOT_PNG, PLOT_PDF, provenance_path)):
        raise FileExistsError("Existing common-mode result found; refusing overwrite")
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

        # Use the exact staged inputs already hash-audited for the joint-response study.
        for sample, expected_hash in prior["input_root_sha256"].items():
            path = oracle.INPUTS / sample
            if not path.is_file():
                raise FileNotFoundError(f"Missing staged input from prior lineage: {path}")
            digest = file_sha256(path)
            if digest != expected_hash:
                raise RuntimeError(f"Staged ROOT differs from audited lineage: {path}")

        # Build one 4-cell C×V response and a Sumw2 covariance per physical parent.
        groups: dict[tuple, dict] = {}
        source_totals: dict[tuple, dict] = {}
        for region in oracle.REGIONS:
            if region.kind != "normal" or region.child != CHILDREN[0]:
                continue
            for flavour in oracle.FLAVOURS:
                for low, high in oracle.PT_BINS:
                    key = (flavour, low, high, region.interval, region.parameter)
                    groups[key] = {}
                    source_totals[key] = {}
                    for generator in ("Sherpa", *GENERATORS):
                        y_parts, v_parts = [], []
                        child_arrays = {}
                        for child in CHILDREN:
                            match = next(r for r in oracle.REGIONS if r.kind == "normal" and r.interval == region.interval and r.child == child)
                            y, v = templates[(oracle.PRIMARY[generator], match.key, flavour, low, high)]
                            y_parts.extend(map(float, y)); v_parts.extend(map(float, v))
                            child_arrays[child] = (np.asarray(y, dtype=float), np.asarray(v, dtype=float))
                        cv_y, cv_v = conditional_cv(np.asarray(y_parts), np.asarray(v_parts))
                        p, cov = normalized_covariance(cv_y, cv_v)
                        groups[key][generator] = {"y": cv_y, "v": cv_v, "p": p, "cov": cov, "children": child_arrays}
                        source_totals[key][generator] = math.fsum(map(float, cv_y))

        keys = sorted(groups)
        if len(keys) != len(oracle.FLAVOURS) * len(oracle.PT_BINS) * len(oracle.NORMAL):
            raise RuntimeError(f"Incomplete C×V parent set: {len(keys)}")

        # Whiten both residuals using one shared pooled covariance in each parent.
        block_info = {}
        q = {g: [] for g in GENERATORS}
        residual_source = {g: [] for g in GENERATORS}
        for key in keys:
            ref = groups[key]["Sherpa"]
            c_mg = ref["cov"] + groups[key]["MadGraph"]["cov"]
            c_pw = ref["cov"] + groups[key]["Powheg"]["cov"]
            pooled = 0.5 * (c_mg + c_pw)
            eig, vec = np.linalg.eigh(0.5 * (pooled + pooled.T))
            largest = max(float(np.max(eig)), 0.0)
            if largest <= 0 or float(np.min(eig)) < -largest * 1e-8:
                raise RuntimeError(f"Invalid pooled covariance for {key}: {eig}")
            keep = eig > largest * 1e-10
            if not np.any(keep):
                raise RuntimeError(f"No supported covariance modes for {key}")
            vals, basis = eig[keep], vec[:, keep]
            start = sum(len(x) for x in q["MadGraph"])
            stop = start + len(vals)
            block_info[key] = (start, stop, vals, basis)
            for g in GENERATORS:
                delta = groups[key][g]["p"] - ref["p"]
                residual_source[g].append(delta)
                q[g].append((basis.T @ delta) / np.sqrt(vals))
        q = {g: np.concatenate(q[g]) for g in GENERATORS}
        matrix = np.vstack([q["MadGraph"], q["Powheg"]])
        _u, singular, vh = np.linalg.svd(matrix, full_matrices=False)
        mode1 = vh[0]
        amps = {g: float(np.dot(q[g], mode1)) for g in GENERATORS}
        # Fix the arbitrary SVD sign so the common source ray has positive amplitudes.
        if sum(amps.values()) < 0:
            mode1 = -mode1
            amps = {g: float(np.dot(q[g], mode1)) for g in GENERATORS}
        residual_q = {g: q[g] - amps[g] * mode1 for g in GENERATORS}
        total_energy = float(np.sum(singular * singular))
        one_fraction = float(singular[0] ** 2 / total_energy) if total_energy else math.nan
        cosine = float(np.dot(q["MadGraph"], q["Powheg"]) / (np.linalg.norm(q["MadGraph"]) * np.linalg.norm(q["Powheg"])))
        res_mat = np.vstack([residual_q[g] for g in GENERATORS])
        res_singular = np.linalg.svd(res_mat, full_matrices=False)[1]
        res_energy = float(np.sum(res_singular * res_singular))
        res_one_fraction = float(res_singular[0] ** 2 / res_energy) if res_energy else math.nan
        residual_cos = float(np.dot(residual_q["MadGraph"], residual_q["Powheg"]) /
                             (np.linalg.norm(residual_q["MadGraph"]) * np.linalg.norm(residual_q["Powheg"]))) if np.linalg.norm(residual_q["MadGraph"]) * np.linalg.norm(residual_q["Powheg"]) else math.nan

        # Remove only the leading shared source mode, preserving each parent total.
        transformed: dict[str, dict] = {}
        support = {g: {"parents": 0, "invalid_parent": 0, "negative_target_cells": 0, "not_positive_source_cells": 0} for g in GENERATORS}
        for g in GENERATORS:
            transformed[g] = {
                (r.key, f, low, high): tuple(a.copy() for a in templates[(oracle.PRIMARY[g], r.key, f, low, high)])
                for r in oracle.REGIONS for f in oracle.FLAVOURS for low, high in oracle.PT_BINS
            }
        mode_rows = []
        all_targets_valid = True
        for key in keys:
            flavour, low, high, interval, parameter = key
            start, stop, vals, basis = block_info[key]
            ref = groups[key]["Sherpa"]["p"]
            for g in GENERATORS:
                support[g]["parents"] += 1
                qblock = amps[g] * mode1[start:stop]
                delta = basis @ (np.sqrt(vals) * qblock)
                p0 = groups[key][g]["p"]
                p1 = p0 - delta
                # A physical joint fraction table must stay on the probability simplex.
                valid = (np.all(np.isfinite(p1)) and abs(float(np.sum(p1)) - 1.0) < 2e-9
                         and np.all(p1 >= -1e-10) and np.all(p1 <= 1.0 + 1e-10))
                if not valid:
                    support[g]["invalid_parent"] += 1
                    support[g]["negative_target_cells"] += int(np.count_nonzero(p1 < -1e-10))
                    all_targets_valid = False
                mode_rows.append({
                    "generator": g, "truth_flavour": flavour, "pt_low_GeV": low,
                    "pt_high_GeV": high, "exclusive_pc_bt_interval": interval,
                    "pcbt_parameter": parameter, "cell": "|".join(f"{c}:{s}" for c in CHILDREN for s in STATE_NAMES),
                    "source_probability": ";".join(f"{x:.12g}" for x in p0),
                    "Sherpa_probability": ";".join(f"{x:.12g}" for x in ref),
                    "first_mode_source_correction": ";".join(f"{x:.12g}" for x in delta),
                    "after_first_mode_probability": ";".join(f"{x:.12g}" for x in p1),
                    "source_mode_amplitude": f"{amps[g]:.12g}",
                    "probability_simplex_valid": str(valid).lower(),
                })
                if not valid:
                    continue
                total = source_totals[key][g]
                child_map = groups[key][g]["children"]
                for child_i, child in enumerate(CHILDREN):
                    old, oldv = child_map[child]
                    old_state = np.array([old[0], old[1] + old[2]], dtype=float)
                    new_state = np.array([p1[2*child_i], p1[2*child_i+1]], dtype=float) * total
                    factors = np.ones(2, dtype=float)
                    for state_i in range(2):
                        if old_state[state_i] <= 0 or not math.isfinite(old_state[state_i]):
                            if new_state[state_i] > 1e-12:
                                support[g]["not_positive_source_cells"] += 1
                                all_targets_valid = False
                                continue
                            factors[state_i] = 1.0
                        else:
                            factors[state_i] = new_state[state_i] / old_state[state_i]
                    # Apply one common factor to the two valid-mass bins so S is fixed.
                    new_y = old * np.array([factors[0], factors[1], factors[1]])
                    new_v = oldv * np.array([factors[0]**2, factors[1]**2, factors[1]**2])
                    region = next(r for r in oracle.REGIONS if r.kind == "normal" and r.interval == interval and r.child == child)
                    transformed[g][(region.key, flavour, low, high)] = (new_y, new_v)

        # Project the source residuals and residual after removal into the existing SFl influence model.
        source_metrics = {}
        sf_rows = []
        candidate_rows = []
        candidate_available = all_targets_valid
        for g in GENERATORS:
            sample = oracle.PRIMARY[g]
            baseline = {
                (r.key, f, low, high): tuple(a.copy() for a in templates[(sample, r.key, f, low, high)])
                for r in oracle.REGIONS for f in oracle.FLAVOURS for low, high in oracle.PT_BINS
            }
            _, base_summary = geometry.fit_source_metrics(g, "baseline", baseline, templates, truth, configs[g])
            if candidate_available:
                _, candidate_summary = geometry.fit_source_metrics(g, "common_CxV_mode", transformed[g], templates, truth, configs[g])
            else:
                candidate_summary = None
            if candidate_summary is not None:
                for name in geometry.SF_NAMES:
                    b = base_summary["shifts"][name]
                    a = candidate_summary["shifts"][name]
                    sf_rows.append({
                        "generator": g, "sfl_coordinate": name,
                        "baseline_delta_sf": f"{b['delta']:.12g}",
                        "baseline_sigma": f"{b['sigma']:.12g}",
                        "baseline_pull": f"{b['delta']/b['sigma']:.12g}",
                        "after_first_mode_delta_sf": f"{a['delta']:.12g}",
                        "after_first_mode_pull_on_baseline_sigma": f"{a['delta']/b['sigma']:.12g}",
                        "pull_removed_by_common_mode": f"{(b['delta']-a['delta'])/b['sigma']:.12g}",
                    })
            before_rms = math.sqrt(math.fsum((base_summary["shifts"][n]["delta"] / base_summary["shifts"][n]["sigma"])**2 for n in geometry.SF_NAMES) / len(geometry.SF_NAMES))
            after_rms = math.sqrt(math.fsum((candidate_summary["shifts"][n]["delta"] / base_summary["shifts"][n]["sigma"])**2 for n in geometry.SF_NAMES) / len(geometry.SF_NAMES)) if candidate_summary else math.nan
            leverage_before = base_summary["sf_leverage_chi2"]
            leverage_after = candidate_summary["sf_leverage_chi2"] if candidate_summary else math.nan
            source_metrics[g] = {"before": base_summary, "after": candidate_summary}
            candidate_rows.append({
                "topology": "Zll", "generator": g,
                "physical_mode": "leading covariance-weighted joint C-low/high × usable-SV/no-SV mode",
                "conditioning": "truth flavour × probe pT × normal exclusive-PCBT parent; mSV shape fixed within usable-SV state",
                "source_covariance_cosine_MG_Powheg": f"{cosine:.12g}",
                "one_mode_fraction_two_generator_source_matrix": f"{one_fraction:.12g}",
                "generator_mode_amplitude": f"{amps[g]:.12g}",
                "candidate_probability_simplex_valid_all_parents": str(candidate_available).lower(),
                "baseline_SFl_pull_RMS": f"{before_rms:.12g}",
                "after_first_mode_SFl_pull_RMS": f"{after_rms:.12g}" if math.isfinite(after_rms) else "",
                "SFl_driving_residual_reduction": f"{(leverage_before-leverage_after)/leverage_before:.12g}" if candidate_summary and leverage_before else "",
                "affected_coordinates": ";".join(name for name in geometry.SF_NAMES if abs(base_summary["shifts"][name]["delta"] / base_summary["shifts"][name]["sigma"]) >= 2),
                "max_SF_error_ratio": "not_fitted", "max_abs_rho_mode_SFl": "not_fitted",
                "fit_status_covQual": "source_oracle_only_no_exact_fit",
                "data_control_handle": "observed CvsLight child × usable-SV/no-SV fit states; independent constraint not established",
                "injection": "not_run; signed V candidate failed injection and common-mode exact model not yet implemented",
                "decision": "no_promotion_pending_bounded_parameterization_exact_fit_and_injection" if candidate_available else "reject_linear_mode_endpoint_probability_outside_simplex",
            })

        summary_rows = [{
            "metric": "common_joint_CxV_source_mode",
            "scope": "60 truth-flavour × probe-pT × normal exclusive-PCBT parents; pooled Sumw2 covariance",
            "covariance_weighted_generator_cosine": f"{cosine:.17g}",
            "one_mode_fraction_two_generator_matrix": f"{one_fraction:.17g}",
            "MadGraph_mode_amplitude": f"{amps['MadGraph']:.17g}",
            "Powheg_mode_amplitude": f"{amps['Powheg']:.17g}",
            "both_generators_same_ray": str(amps['MadGraph'] * amps['Powheg'] > 0).lower(),
            "source_matrix_energy_after_mode1_fraction": f"{(res_energy/total_energy):.17g}" if total_energy else "",
            "residual_generators_cosine_after_mode1": f"{residual_cos:.17g}",
            "residual_one_mode_fraction": f"{res_one_fraction:.17g}",
            "probability_simplex_valid_all_parents": str(candidate_available).lower(),
            "mode_definition": "rank-1 right singular vector of the two generator residuals whitened with pooled per-parent normalized Sumw2 covariance; amplitudes are signed projections",
            "limitations": "source-level additive fraction projection; exact likelihood interpolation, data constraint, and injection recovery not tested",
        }]

        # SF-influence correction-vector geometry, when the source projection is valid.
        if candidate_available:
            movements = {}
            for g in GENERATORS:
                before, after = source_metrics[g]["before"], source_metrics[g]["after"]
                movements[g] = np.asarray([(before["shifts"][n]["delta"] - after["shifts"][n]["delta"]) / before["shifts"][n]["sigma"] for n in geometry.SF_NAMES])
            sf_cos = float(np.dot(movements["MadGraph"], movements["Powheg"]) / (np.linalg.norm(movements["MadGraph"]) * np.linalg.norm(movements["Powheg"]))) if np.linalg.norm(movements["MadGraph"]) * np.linalg.norm(movements["Powheg"]) else math.nan
            sv = np.linalg.svd(np.vstack([movements["MadGraph"], movements["Powheg"]]), full_matrices=False)[1]
            sf_one = float(sv[0]**2 / np.sum(sv**2)) if np.sum(sv**2) else math.nan
            summary_rows.append({"metric":"common_joint_CxV_SFl_influence_correction", "scope":"20 normal-WP SFl coordinates; diagonal-Sumw2 linear source screen", "covariance_weighted_generator_cosine":"", "one_mode_fraction_two_generator_matrix":"", "MadGraph_mode_amplitude":"", "Powheg_mode_amplitude":"", "both_generators_same_ray":"", "source_matrix_energy_after_mode1_fraction":"", "residual_generators_cosine_after_mode1":"", "residual_one_mode_fraction":"", "probability_simplex_valid_all_parents":"", "mode_definition":f"SF-influence correction cosine={sf_cos:.12g}; one-mode fraction={sf_one:.12g}", "limitations":"linearized SFl response; not an exact fit"})

        # Minimal diagnostic plot: main 60–140 light-jet parent and the global SFl movement.
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        key = ("l", 60, 140, "90-85", "90")
        fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.8), constrained_layout=True)
        labels = ["C low / no SV", "C low / SV", "C high / no SV", "C high / SV"]
        x = np.arange(4); width = 0.19
        palette = {"Sherpa":"#4c78a8", "MadGraph":"#f58518", "Powheg":"#e45756"}
        for j, g in enumerate(("Sherpa", *GENERATORS)):
            p = groups[key][g]["p"]
            axes[0].bar(x + (j-1)*width, p, width, label=g, color=palette[g])
            if g in GENERATORS and candidate_available:
                row = next(r for r in mode_rows if r["generator"]==g and r["truth_flavour"]=="l" and r["pt_low_GeV"]==60 and r["pt_high_GeV"]==140 and r["exclusive_pc_bt_interval"]=="90-85")
                p_after = np.array([float(z) for z in row["after_first_mode_probability"].split(";")])
                axes[0].scatter(x + (j-1)*width, p_after, marker="x", s=34, color="black", zorder=5)
        axes[0].set_xticks(x, labels, rotation=24, ha="right")
        axes[0].set_ylabel("conditional parent fraction")
        axes[0].set_title("Zll 60–140 GeV, light jets, PCBT 90–85\nblack ×: after common mode")
        axes[0].grid(axis="y", alpha=0.25); axes[0].legend(frameon=False, fontsize=8)
        if candidate_available:
            xsf=np.arange(len(geometry.SF_NAMES)); w=.38
            for g, off, col in (("MadGraph",-.19,palette["MadGraph"]),("Powheg",.19,palette["Powheg"])):
                vals=movements[g]
                axes[1].bar(xsf+off, vals, w, label=g, color=col)
            axes[1].set_xticks(xsf, [n.replace("SFl_pcbt", "").replace("_", "–") for n in geometry.SF_NAMES], rotation=65, ha="right")
            axes[1].set_ylabel("linearized SFl pull removed")
            axes[1].set_title("Source-to-SFl influence after first common mode")
            axes[1].axhline(0,color="black",lw=.7); axes[1].grid(axis="y",alpha=.25); axes[1].legend(frameon=False)
        else:
            axes[1].axis("off"); axes[1].text(.05,.8,"No probability-valid source endpoint.\nNo SF projection performed.", transform=axes[1].transAxes)
        fig.savefig(PLOT_PNG,dpi=180); fig.savefig(PLOT_PDF); plt.close(fig)

        write_csv(MODE_CSV, summary_rows)
        write_csv(SF_CSV, sf_rows if sf_rows else [{"status":"not produced because source endpoint was outside the probability simplex"}])
        write_csv(CANDIDATE_CSV, candidate_rows)
        provenance_path.write_text(json.dumps({
            "parent_count": len(keys), "source_lineage": "ZLL_JOINT_RESPONSE_PROVENANCE.json SHA-256 inputs reverified before use",
            "state_definition": "C child crossed with no-usable-SV/usable-SV; usable-SV masses 0–3 and 3–6 GeV merged for C×V mode only",
            "covariance": "independent weighted-bin Sumw2 propagated through conditional parent normalization; MG/Powheg covariance averaged per parent",
            "source_mode": "first right singular vector of the two whitened source residuals; each generator retains its own signed amplitude",
            "candidate_transform": "subtract generator projection on common mode; preserve each parent total and alternative conditional mSV shape within usable-SV state",
            "source_projection_valid": candidate_available,
            "support": support,
            "generator_amplitudes": amps,
            "one_mode_fraction": one_fraction,
            "exact_fit": False,
            "decision": "source geometry is a candidate only; no nuisance promotion without bounded implementation, profile and signed injection recovery",
        }, indent=2) + "\n", encoding="utf-8")
    finally:
        for f in files.values():
            f.Close()
    print(f"Wrote common-mode geometry and candidate tables to {OUT}")


if __name__ == "__main__":
    main()
