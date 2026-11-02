#!/usr/bin/env python3
"""Consolidate the retained bLep standardisation evidence for the fit campaign.

This reads the validated 7 October source studies. K0--K2 are selected-parent
or E0-to-E1 acceptance measurements from the aligned mc23e valid-file subset.
K3 is a separate conditional reconstruction/tag response study from the
event-linked 360-shard sample; it is not an accepted-parent rate measurement.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
SOURCE = FIT_DIR / "2026-10-07-fit-convergence"


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required retained source table is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Required retained source table is empty: {path}")
    return rows


def number(row: dict[str, str], key: str, *, path: Path) -> float:
    try:
        value = float(row[key])
    except (KeyError, ValueError) as exc:
        raise RuntimeError(f"Invalid numeric source field {key} in {path}: {row}") from exc
    if not math.isfinite(value):
        raise RuntimeError(f"Non-finite source field {key} in {path}: {row}")
    return value


def independent_ratio_error(numerator: float, numerator_sumw2: float,
                            denominator: float, denominator_sumw2: float) -> float:
    if numerator <= 0 or denominator <= 0 or numerator_sumw2 < 0 or denominator_sumw2 < 0:
        raise RuntimeError("Invalid SumW/SumW2 in independent ratio")
    ratio = numerator / denominator
    return ratio * math.sqrt(numerator_sumw2 / numerator**2 + denominator_sumw2 / denominator**2)


def main() -> None:
    rows: list[dict[str, object]] = []
    origin_path = SOURCE / "ttbar" / "electron" / "ELECTRON_PARENT_ORIGIN.csv"
    parent_rows = read_csv(origin_path)
    parent_bins = ("20_40", "40_60", "60_140", "140_400")
    totals: dict[str, list[float]] = {pt: [0.0, 0.0, 0.0, 0.0] for pt in parent_bins}
    for row in parent_rows:
        pt = row["bLep_pt_bin"]
        if pt not in totals or row["bLep_fit_flavour"] != "bottom":
            continue
        totals[pt][0] += number(row, "nominal_SumW", path=origin_path)
        totals[pt][1] += number(row, "nominal_SumW2", path=origin_path)
        totals[pt][2] += number(row, "alternative_SumW", path=origin_path)
        totals[pt][3] += number(row, "alternative_SumW2", path=origin_path)

    grouped_20_60 = [math.fsum(totals[pt][index] for pt in parent_bins[:2]) for index in range(4)]
    grouped_rate = grouped_20_60[2] / grouped_20_60[0]
    influence_path = SOURCE / "ttbar" / "electron" / "ELECTRON_BNF_INFLUENCE_BY_PARENT.csv"
    influence = read_csv(influence_path)
    expected_20_60 = {
        number(row, "bnf_truth_rate", path=influence_path)
        for row in influence
        if row["record_type"] == "PARENT_CONTRIBUTION" and row["parent_pt_bin"] == "20_60"
    }
    if len(expected_20_60) != 1:
        raise RuntimeError(f"Ambiguous retained 20--60 BNF rate in {influence_path}: {expected_20_60}")
    expected_rate = next(iter(expected_20_60))
    if not math.isclose(grouped_rate, expected_rate, rel_tol=5e-7, abs_tol=1e-12):
        raise RuntimeError(
            f"Fine-bin source yields do not reproduce the retained 20--60 BNF rate: "
            f"sumw ratio={grouped_rate}, expected={expected_rate}"
        )

    for pt in parent_bins:
        nom, nom2, alt, alt2 = totals[pt]
        if min(nom, alt) <= 0:
            raise RuntimeError(f"Empty selected b-parent bin in retained source: {pt}, {totals[pt]}")
        rows.append({
            "stage": "K0_RAW_PARENT_TRANSFER",
            "bin": pt.replace("_", "-"),
            "comparison_level": "selected b-flavour parent yield",
            "quantity": "alternative/nominal SumW",
            "nominal_sumw": nom,
            "nominal_sumw2": nom2,
            "alternative_sumw": alt,
            "alternative_sumw2": alt2,
            "transfer": alt / nom,
            "transfer_error_independent_mc": independent_ratio_error(alt, alt2, nom, nom2),
            "standardisation": "none",
            "support_fraction": "",
            "maximum_weight": "",
            "minimum_source_bin_neff": "",
            "reweighted_neff": "",
            "working_point": "all exclusive PCBT ranks and A90/X90 states",
            "source_scope": "aligned mc23e four-group valid-file subset; source selected-b parent table",
            "interpretation": "Selected parent transfer by reconstructed bLep pT; not a truth acceptance ratio.",
        })

    reweight_path = SOURCE / "ttbar" / "electron" / "ELECTRON_BLEP_KINEMATIC_REWEIGHTING.csv"
    reweight_rows = read_csv(reweight_path)
    for mode, stage in (("BLEP_PT", "K1_PT_STANDARDISED"), ("BLEP_PT_ETA", "K2_PT_ABSETA_STANDARDISED")):
        matches = [row for row in reweight_rows if row["reweight_mode"] == mode and row["region"] == "ElectronKinematicsE1"]
        if len(matches) != 1:
            raise RuntimeError(f"Expected one E1 {mode} row in {reweight_path}; found {len(matches)}")
        source = matches[0]
        rows.append({
            "stage": stage,
            "bin": "20-400 aggregate",
            "comparison_level": "truth bLep E0-to-E1 accepted-yield and retention transfer",
            "quantity": "alternative/nominal E1/E0 retention ratio",
            "nominal_sumw": "",
            "nominal_sumw2": "",
            "alternative_sumw": "",
            "alternative_sumw2": "",
            "transfer": number(source, "alt_over_nominal_E1_over_E0", path=reweight_path),
            "transfer_error_independent_mc": "",
            "unweighted_transfer": number(source, "original_alt_over_nominal_E1_over_E0", path=reweight_path),
            "accepted_yield_transfer": number(source, "alt_over_nominal_total_yield", path=reweight_path),
            "unweighted_accepted_yield_transfer": number(source, "original_alt_over_nominal_total_yield", path=reweight_path),
            "accepted_yield_discrepancy_removed_fraction": number(source, "fraction_of_original_total_yield_discrepancy_removed", path=reweight_path),
            "retention_discrepancy_removed_fraction": number(source, "fraction_of_original_E1_efficiency_ratio_discrepancy_removed", path=reweight_path),
            "standardisation": source["dimensions"],
            "support_fraction": number(source, "target_supported_fraction", path=reweight_path),
            "maximum_weight": number(source, "maximum_reweight", path=reweight_path),
            "minimum_source_bin_neff": number(source, "minimum_source_bin_Neff", path=reweight_path),
            "reweighted_neff": number(source, "weighted_alt_Neff", path=reweight_path),
            "working_point": "exact K1 electron B selection",
            "source_scope": "aligned mc23e four-group valid-file subset; 4,437 files; one known noncontract file excluded",
            "interpretation": (
                "K1/K2 are truth-conditioned E0-to-E1 interventions. They preserve total E0 yield; "
                "they do not directly remeasure the K0 pT-binned reconstructed-parent transfer."
            ),
        })

    fine_path = SOURCE / "closure_cause_audit" / "sfb" / "TTBAR_SFB_BLEP_FINE_KINEMATIC_CONDITIONING.csv"
    fine_rows = read_csv(fine_path)
    selected = [
        row for row in fine_rows
        if row["record_type"] == "COMMON_SUPPORT_STANDARDIZED"
        and row["campaign"] == "combined_mc23a_d_e"
        and row["weight_cap"] == "none"
    ]
    if len(selected) != 20:
        raise RuntimeError(f"Expected 20 combined K3 rows at no weight cap; found {len(selected)}")
    for source in selected:
        rows.append({
            "stage": "K3_PT_ABSETA_NJETS_CONDITIONAL_RESPONSE",
            "bin": source["truth_role_matched_reco_pt_bin_GeV"],
            "comparison_level": "selected-sample assignment and conditional tag response",
            "quantity": "Pythia/Sherpa efficiency ratio after common-support reweighting",
            "role_object_sumw": source["role_object_SumW"],
            "role_object_neff": source["role_object_Neff"],
            "correct_assignment_sumw": source["correct_assignment_SumW"],
            "conditional_tag_sumw": source["conditional_tag_SumW"],
            "assignment_ratio_pythia_over_sherpa": number(source, "assignment_ratio_Pythia_over_Sherpa", path=fine_path),
            "assignment_ratio_error_independent_mc": number(source, "assignment_ratio_uncertainty_independent_MC", path=fine_path),
            "conditional_tag_ratio_pythia_over_sherpa": number(source, "conditional_tag_ratio_Pythia_over_Sherpa", path=fine_path),
            "conditional_tag_ratio_error_independent_mc": number(source, "conditional_tag_ratio_uncertainty_independent_MC", path=fine_path),
            "standardisation": "matched reconstructed bLep pT x |eta| x nJets; Pythia reweighted to Sherpa",
            "support_fraction": number(source, "common_support_fraction", path=fine_path),
            "maximum_weight": number(source, "reweighting_max_weight", path=fine_path),
            "minimum_source_bin_neff": "",
            "reweighted_neff": number(source, "reweighting_effective_Neff", path=fine_path),
            "working_point": source["working_point"],
            "source_scope": "Pythia DSID 601229 vs Sherpa DSIDs 700809+700810; combined mc23a/d/e",
            "interpretation": (
                "Conditional on the selected electron sample with a tagged bHad and a unique fiducial truth bLep match. "
                "This is reconstruction/tag response, not parent acceptance or a corrected-C2 likelihood measurement."
            ),
        })

    output = RESULTS / "TTBAR_BNF_KINEMATIC_STANDARDISATION.csv"
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite existing campaign product: {output}")
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(
        f"Wrote {output}: {len(rows)} rows; K0=4, K1/K2=2, K3=20; "
        f"fine-bin 20--60 transfer closes to {grouped_rate:.12f}"
    )


if __name__ == "__main__":
    main()
