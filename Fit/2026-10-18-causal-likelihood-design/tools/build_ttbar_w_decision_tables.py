#!/usr/bin/env python3
"""Summarize retained W-model fit and diagnostic evidence for review.

This reads the existing fit, injection, projection, and parent-hierarchy CSVs.
It does not run fits or label fit-flavour proxies as truth W-decay flavour.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path


CAMPAIGN = Path(__file__).resolve().parents[1]
FIT = CAMPAIGN.parent
RESULTS = CAMPAIGN / "results"
OLD_RESULTS = FIT / "2026-10-16-corrected-sherpa-closure" / "results"


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing result: {path}")
    if not rows:
        raise RuntimeError(f"Refusing to write empty result: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def f(value: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Non-finite input value: {value}")
    return result


def weighted_state_fractions(rows: list[dict[str, str]], source: str) -> dict[str, float]:
    selected = [
        row for row in rows
        if row["source"] == source and row["hierarchy_level"] == "P(M|selected W parent)"
    ]
    totals: dict[str, float] = {}
    for row in selected:
        totals[row["match_state"]] = totals.get(row["match_state"], 0.0) + f(row["sumw"])
    denominator = sum(totals.values())
    if denominator <= 0:
        raise RuntimeError(f"No selected-parent matching-state yield for {source}")
    return {state: value / denominator for state, value in totals.items()}


def pair_proxy_fraction(
    rows: list[dict[str, str]], source: str, pt_cell: str, match_state: str
) -> float:
    selected = [
        row for row in rows
        if row["source"] == source
        and row["ptW1_ptW2_bin"] == pt_cell
        and row["hierarchy_level"] == "P(ordered fit flavour|M)"
        and row["match_state"] == match_state
        and row["fit_flavour_proxy"] in ("ll", "lc", "cl")
    ]
    denominator = sum(f(row["sumw"]) for row in selected)
    if denominator <= 0:
        return math.nan
    numerator = sum(
        f(row["sumw"]) for row in selected if row["fit_flavour_proxy"] in ("lc", "cl")
    )
    return numerator / denominator


def oracle_reduction(path: Path, generator_column: str | None, generator: str) -> float:
    rows = read_csv(path)
    if generator_column:
        rows = [row for row in rows if row[generator_column] == generator]
    total = sum(f(row["full_alt_vs_nominal_chi2"]) for row in rows)
    remaining = sum(f(row["composition_only_oracle_alt_chi2"]) for row in rows)
    if total <= 0:
        raise RuntimeError(f"Invalid composition oracle total in {path}")
    return 1.0 - remaining / total


def make_screen() -> list[dict[str, str]]:
    hierarchy = read_csv(RESULTS / "TTBAR_W_MATCH_FLAVOUR_HIERARCHY.csv")
    common = sorted({
        row["ptW1_ptW2_bin"] for row in hierarchy
        if row["source"] in ("Pythia_full", "Herwig_full")
        and row["hierarchy_level"] == "P(M|selected W parent)"
    })
    proxy_differences = {}
    for state in ("2W", "1W"):
        diffs = []
        for pt_cell in common:
            nominal = pair_proxy_fraction(hierarchy, "Pythia_full", pt_cell, state)
            alternative = pair_proxy_fraction(hierarchy, "Herwig_full", pt_cell, state)
            if math.isfinite(nominal) and math.isfinite(alternative):
                diffs.append(abs(alternative - nominal))
        proxy_differences[state] = (
            sum(diffs) / len(diffs), max(diffs), len(diffs)
        ) if diffs else (math.nan, math.nan, 0)

    pythia = weighted_state_fractions(hierarchy, "Pythia_full")
    herwig = weighted_state_fractions(hierarchy, "Herwig_full")
    sh_comp = oracle_reduction(
        OLD_RESULTS / "TTBAR_WPROBE_ORACLE_SUMMARY.csv", None, ""
    )
    hw_comp = oracle_reduction(
        OLD_RESULTS / "TTBAR_HERWIG_WPROBE_ORACLE_SUMMARY.csv",
        "generator_comparison", "Herwig_full_to_Pythia_full",
    )
    reductions = {}
    decomposition = read_csv(OLD_RESULTS / "TTBAR_W_CONDITIONAL_RESPONSE_DECOMPOSITION.csv")
    for generator in ("Sherpa_SL_to_Pythia_SL", "Herwig_full_to_Pythia_full"):
        reductions[generator] = {}
        for label, oracle in (
            ("tag", "W_A_TAG_STATE_ONLY"),
            ("mSV", "W_B_CONDITIONAL_MSV_SHAPE_ONLY"),
        ):
            subset = [
                row for row in decomposition
                if row["generator_comparison"] == generator and row["response_oracle"] == oracle
            ]
            baseline = sum(f(row["baseline_residual_chi2"]) for row in subset)
            remaining = sum(f(row["oracle_residual_chi2"]) for row in subset)
            reductions[generator][label] = 1.0 - remaining / baseline

    sources = (
        "Fit/2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv",
        "Fit/2026-10-16-corrected-sherpa-closure/results/TTBAR_W_RESPONSE_PROFILE_SCREEN.csv",
        "Fit/2026-10-16-corrected-sherpa-closure/results/TTBAR_W_RESPONSE_INJECTION_RECOVERY.csv",
        "Fit/2026-10-16-corrected-sherpa-closure/results/TTBAR_W_RESPONSE_HERWIG_INJECTION_RECOVERY.csv",
        "Fit/2026-10-18-causal-likelihood-design/results/TTBAR_W_COMMON_MODE_TEMPLATE_ANALYSIS.csv",
        "Fit/2026-10-18-causal-likelihood-design/results/TTBAR_W_MATCH_FLAVOUR_HIERARCHY.csv",
    )
    return [
        {
            "candidate": "rho_c: selected relative 1c/0c efficiency",
            "physical_stage_evidence": (
                "Hard-process 0c/1c within matching states is absent. Fit-pair composition-only oracle residual reduction="
                f"Sherpa {100*sh_comp:.2f}%, Herwig {100*hw_comp:.2f}%; this is a fit-flavour proxy, not true 0c/1c."
            ),
            "causal_and_profile_evidence": (
                "Historical free four-pT 1c exact fits: combined b/c pull RMS Sherpa 1.230 vs lcl 1.103; "
                "Herwig 0.970 vs lcl 1.430. Inclusive R1c RMS is Sherpa 1.423 and Herwig 1.011."
            ),
            "sf_identifiability_and_error_protection": (
                "Free 1c maximum |corr(candidate,SFc)=0.854 Sherpa / 0.851 Herwig; maximum SF shift=1.176σ / 1.995σ; "
                "SF error inflation=1.954x / 1.816x."
            ),
            "fit_stability_and_injection": "Exact historical fits exist; no dedicated 1c injection/recovery was run.",
            "data_handle": "Charm-sensitive CvsLight/CvsC or mSV are possible handles; none tested at fixed matching and true W flavour.",
            "decision": "Do not promote the empirical free-1c factor as rho_c; defer physical rho_c pending true W-flavour support.",
            "evidence_sources": "; ".join(sources[:4]),
        },
        {
            "candidate": "a_c: ordered-leg asymmetry within selected true 1c",
            "physical_stage_evidence": (
                "True 1c ordering is unavailable. Across pT cells, the lc+cl fit-pair proxy differs by mean absolute "
                f"{100*proxy_differences['2W'][0]:.2f}pp (max {100*proxy_differences['2W'][1]:.2f}pp) in 2W and "
                f"{100*proxy_differences['1W'][0]:.2f}pp (max {100*proxy_differences['1W'][1]:.2f}pp) in 1W."
            ),
            "causal_and_profile_evidence": "No ordering-specific likelihood profile or exact fit was run.",
            "sf_identifiability_and_error_protection": "No candidate direction exists to profile against SFc.",
            "fit_stability_and_injection": "Not run; current proxy differences do not motivate an ordering nuisance.",
            "data_handle": "Ordered W1/W2 candidate observables exist in MC parents; a data constraint was not demonstrated.",
            "decision": "Do not float a_c; no conditional true-1c ordering discrepancy is established.",
            "evidence_sources": "; ".join((sources[5],)),
        },
        {
            "candidate": "P(M): 2W/1W/0W/unknown reconstruction-match probabilities",
            "physical_stage_evidence": (
                f"Pythia fractions 2W={pythia.get('2W',0):.4f}, 1W={pythia.get('1W',0):.4f}, "
                f"0W={pythia.get('0W',0):.4f}, unknown={pythia.get('unknown',0):.4f}; Herwig "
                f"2W={herwig.get('2W',0):.4f}, 1W={herwig.get('1W',0):.4f}, "
                f"0W={herwig.get('0W',0):.4f}, unknown={herwig.get('unknown',0):.4f}. "
                "Corrected-Sherpa hybrid has no 1W/2W support."
            ),
            "causal_and_profile_evidence": "Observed match-state difference is mainly 2W versus unknown; no exact likelihood projection/profile was run.",
            "sf_identifiability_and_error_protection": "Candidate direction and SFc profile are unmeasured.",
            "fit_stability_and_injection": "Not run; full true-flavour matching inputs are missing.",
            "data_handle": "mjj, reconstruction/HyPER score, DeltaR(jj), and nJets are candidate handles; fit constraint is not established.",
            "decision": "Prioritize fixed-state truth and data-handle study; do not promote a free matching-mixture nuisance yet.",
            "evidence_sources": "; ".join((sources[5],)),
        },
        {
            "candidate": "P(mSV|T,F,M): conditional mSV template response",
            "physical_stage_evidence": (
                "Exact fixed 2W x true-flavour x tag-state candidate-mSV comparison is unavailable; current source oracle "
                f"shape-only residual reduction is Sherpa {100*reductions['Sherpa_SL_to_Pythia_SL']['mSV']:.1f}% and "
                f"Herwig {100*reductions['Herwig_full_to_Pythia_full']['mSV']:.1f}%."
            ),
            "causal_and_profile_evidence": (
                "Historical exact fits/injections pass numerically; covariance-weighted Sherpa/Herwig template-mode cosine="
                "0.305. Fisher screen partial corr(SFc)=0.071/0.054; predicted omitted-response SFc bias=+2.285σ/+4.583σ; "
                "profile approximation omits backgrounds, gamma-stat and full-fit covariance."
            ),
            "sf_identifiability_and_error_protection": "Source Fisher SF error inflation=1.0025x/1.0015x; exact Herwig covariance can reach |corr(SFc,alpha)|≈0.40.",
            "fit_stability_and_injection": "Separate and joint response/SFc Asimov injections recovered; status 0, covQual 3 for both generators.",
            "data_handle": "Conditional mSV distribution itself is the direct data handle.",
            "decision": "D3: retain as diagnostic only until fixed matching/flavour/tag-state response is measured; no common mode is justified by cosine 0.305.",
            "evidence_sources": "; ".join((sources[1], sources[2], sources[3], sources[4])),
        },
    ]


def make_model_comparison() -> list[dict[str, str]]:
    comparison = read_csv(OLD_RESULTS / "TTBAR_MODEL_COMPARISON.csv")
    directions = read_csv(RESULTS / "TTBAR_W_DIRECTION_PROJECTIONS.csv")
    profile = read_csv(OLD_RESULTS / "TTBAR_W_RESPONSE_PROFILE_SCREEN.csv")
    oracle_paths = {
        "Sherpa_SL_to_Pythia_SL": OLD_RESULTS / "TTBAR_WPROBE_ORACLE_SUMMARY.csv",
        "Herwig_full_to_Pythia_full": OLD_RESULTS / "TTBAR_HERWIG_WPROBE_ORACLE_SUMMARY.csv",
    }
    fits = [
        ("Sherpa_SL_to_Pythia_SL", "ttbar_sherpa_pythia_bnf3_lcl", "fixed shared lcl"),
        ("Sherpa_SL_to_Pythia_SL", "ttbar_sherpa_pythia_bnf3_1c", "ordinary one_charm_ratio, 4 pT parameters"),
        ("Sherpa_SL_to_Pythia_SL", "ttbar_sherpa_pythia_bnf3_r1c", "total_preserving_r1c, inclusive one_charm parameter"),
        ("Herwig_full_to_Pythia_full", "ttbar_herwig_pythia_bnf2_lcl", "fixed shared lcl"),
        ("Herwig_full_to_Pythia_full", "ttbar_herwig_pythia_bnf2_1c", "ordinary one_charm_ratio, 4 pT parameters"),
        ("Herwig_full_to_Pythia_full", "ttbar_herwig_pythia_bnf2_r1c", "total_preserving_r1c, inclusive one_charm parameter"),
    ]
    rows = []
    for generator, fit_id, model in fits:
        source = [
            row for row in comparison
            if row["fit_id"] == fit_id and row["flavour"] in ("b", "c")
        ]
        if len(source) != 40:
            raise RuntimeError(f"Expected 40 b/c fit coordinates for {fit_id}, got {len(source)}")
        rms = math.sqrt(sum(f(row["naive_pull_fit_error_only"]) ** 2 for row in source) / len(source))
        crows = [row for row in source if row["flavour"] == "c" and row["max_abs_corr_with_wprobe_composition"]]
        corrrow = max(crows, key=lambda row: abs(f(row["max_abs_corr_with_wprobe_composition"]))) if crows else None
        drow = next(row for row in directions if row["fit_id"] == fit_id and row["metric"] == "exact-fit SF closure and covariance screen")
        profile_rows = [row for row in directions if row["fit_id"] == fit_id and row["metric"] == "free-1c profile/covariance"]
        varied = [row for row in profile_rows if row["quantity"].startswith("Ratio_W_1c")]
        varied_range = "fixed/shared" if model == "fixed shared lcl" else ", ".join(
            f"{row['quantity']}={f(row['value']):.4f}±{f(row['secondary_value']):.4f}" for row in varied
        )
        if model == "fixed shared lcl":
            decision = "Retain as current reference population model."
        elif "ordinary" in model and generator.startswith("Sherpa"):
            decision = "Do not promote: worsens Sherpa closure, with strong SFc correlation/error inflation and no dedicated injection/recovery."
        elif "ordinary" in model:
            decision = "Do not promote: Herwig closure improves, but with strong SFc correlation/error inflation; no dedicated injection/recovery."
        else:
            decision = "Do not promote: exact closure does not establish a causal selected-efficiency transfer; no dedicated injection/recovery."
        rows.append({
            "generator_comparison": generator,
            "w_composition_model": model,
            "fit_id": fit_id,
            "fit_root_path": "",
            "combined_b_c_pull_rms_fit_errors_only": f"{rms:.6f}",
            "fitted_w_parameter_values": varied_range,
            "max_abs_correlation_with_sfc_coordinate": (
                f"{abs(f(corrrow['max_abs_corr_with_wprobe_composition'])):.6f}" if corrrow else "n/a"
            ),
            "sf_coordinate": corrrow["parameter"] if corrrow else "n/a",
            "correlated_w_parameter": corrrow["max_corr_parameter"] if corrrow else "n/a",
            "max_sf_shift_vs_lcl_in_baseline_errors": drow["secondary_value"],
            "max_sf_uncertainty_inflation_vs_lcl": drow["tertiary_value"],
            "source_level_oracle_residual_reduction": f"{oracle_reduction(oracle_paths[generator], 'generator_comparison' if generator.startswith('Herwig') else None, generator):.6f}",
            "dedicated_injection_recovery": "not run for this 1c model" if model != "fixed shared lcl" else "not applicable to fixed reference",
            "decision": decision,
            "evidence_scope": "retained exact fit truth-pull table plus source-level oracle; composition oracle is not a profiled estimator result",
        })

    # Conditional-mSV exact-fit numbers are retained in the campaign decision
    # record because the legacy RooFitResult object is not fully decodable by
    # uproot. The fit ROOTs and injection tables are named as source evidence.
    msv_rows = [
        {
            "generator_comparison": "Sherpa_SL_to_Pythia_SL",
            "w_composition_model": "conditional mSV shape response (diagnostic)",
            "fit_id": "ttbar_sherpa_pythia_bnf3_lcl_wconditional_msv_common_support_exact",
            "fit_root_path": "/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_sherpa_pythia_bnf3_lcl_wconditional_msv_common_support_exact/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_lcl_C2_SPLIT/Fits/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_lcl_C2_SPLIT.root",
            "combined_b_c_pull_rms_fit_errors_only": "1.079",
            "fitted_w_parameter_values": "alpha=+0.986±0.050",
            "max_abs_correlation_with_sfc_coordinate": "0.071 (source Fisher); small in exact fit",
            "sf_coordinate": "source projection: SFc_pcbt90_140_400",
            "correlated_w_parameter": "alpha_W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT",
            "max_sf_shift_vs_lcl_in_baseline_errors": "2.285 (linearized bias if response omitted)",
            "max_sf_uncertainty_inflation_vs_lcl": "1.002526 (source Fisher if floated)",
            "source_level_oracle_residual_reduction": "0.9144 conditional-mSV oracle; source-level only",
            "dedicated_injection_recovery": "separate and joint Asimov recovery; status 0, covQual 3",
            "decision": "D3 diagnostic only; fixed 2W x true flavour x tag-state origin unresolved",
            "evidence_scope": "exact fit/injection values reused from campaign decision record; diagonal Sumw2 Fisher profile is not a full-fit covariance",
        },
        {
            "generator_comparison": "Herwig_full_to_Pythia_full",
            "w_composition_model": "conditional mSV shape response (diagnostic)",
            "fit_id": "ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact",
            "fit_root_path": "/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt/Fits/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.root",
            "combined_b_c_pull_rms_fit_errors_only": "0.877",
            "fitted_w_parameter_values": "alpha=+0.778±0.062",
            "max_abs_correlation_with_sfc_coordinate": "0.054 (source Fisher); up to 0.40 in one exact-fit coordinate",
            "sf_coordinate": "source projection: SFc_pcbt85_20_40",
            "correlated_w_parameter": "alpha_W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT",
            "max_sf_shift_vs_lcl_in_baseline_errors": "4.583 (linearized bias if response omitted)",
            "max_sf_uncertainty_inflation_vs_lcl": "1.001486 (source Fisher if floated)",
            "source_level_oracle_residual_reduction": "0.9586 conditional-mSV oracle; source-level only",
            "dedicated_injection_recovery": "separate and joint Asimov recovery; status 0, covQual 3",
            "decision": "D3 diagnostic only; fixed 2W x true flavour x tag-state origin unresolved",
            "evidence_scope": "exact fit/injection values reused from campaign decision record; diagonal Sumw2 Fisher profile is not a full-fit covariance",
        },
    ]
    return rows + msv_rows


def main() -> None:
    screen = make_screen()
    comparison = make_model_comparison()
    write_csv(RESULTS / "TTBAR_W_PHYSICAL_CANDIDATE_SCREEN.csv", screen)
    write_csv(RESULTS / "TTBAR_W_PHYSICAL_MODEL_COMPARISON.csv", comparison)
    print(
        "W decision tables written: "
        f"{len(screen)} candidate rows, {len(comparison)} model rows"
    )


if __name__ == "__main__":
    main()
