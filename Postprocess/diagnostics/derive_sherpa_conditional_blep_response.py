#!/usr/bin/env python3
"""Derive physical PCBT truth response by CvsB child from existing Sumw tables."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


WP_PASS_MAX_RANK = {"100": 1, "90": 2, "85": 3, "77": 4, "70": 5, "65": 6}
TRUTH = ("b", "c", "light", "other")
CHILDREN = ("low", "high", "invalid")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def _weighted_eff(pass_w: float, fail_w: float, pass_w2: float, fail_w2: float):
    total = pass_w + fail_w
    if total <= 0.0 or not all(math.isfinite(x) for x in (pass_w, fail_w, pass_w2, fail_w2)):
        return math.nan, math.nan
    efficiency = pass_w / total
    variance = (fail_w * fail_w * pass_w2 + pass_w * pass_w * fail_w2) / total**4
    return efficiency, math.sqrt(variance) if variance >= 0.0 else math.nan


def _score_count(lookup, sample, selection, pt, parent, truth, threshold, child):
    if child != "all":
        return lookup.get(
            (sample, selection, pt, parent, truth, f"{threshold:.2f}:{child}"),
            (0.0, 0.0),
        )
    return tuple(
        sum(lookup.get((sample, selection, pt, parent, truth,
                        f"{threshold:.2f}:{category}"), (0.0, 0.0))[i]
            for category in CHILDREN)
        for i in range(2)
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = _read(args.input)
    thresholds = (0.60, 0.70, 0.75, 0.80)
    samples = ("nominal_Sherpa", "alternative_Pythia")
    selections = ("WAnti90", "WAnti90Complement")
    pts = ("20-40", "40-60", "60-140", "140-400")
    parents = ("100", "90", "85", "77", "70", "65")

    score_lookup = {}
    for row in rows:
        if row["variable"] != "CvsB":
            continue
        key = (row["sample"], row["selection"], row["native_probe_pt"],
               row["probe_pcbt_parent"], row["truth_flavour"], row["child"])
        count = score_lookup.setdefault(key, [0.0, 0.0])
        count[0] += float(row["sumw"])
        count[1] += float(row["sumw2"])

    # Check that low/high/invalid CvsB children reproduce the population
    # Sumw and Sumw2 independently at each truth/pT/PCBT source cell.
    source_lookup = {}
    for row in rows:
        if row["variable"] != "population":
            continue
        key = (row["sample"], row["selection"], row["native_probe_pt"],
               row["probe_pcbt_parent"], row["truth_flavour"])
        count = source_lookup.setdefault(key, [0.0, 0.0])
        count[0] += float(row["sumw"])
        count[1] += float(row["sumw2"])
    for sample in samples:
        for selection in selections:
            for pt in pts:
                for parent in parents:
                    for truth in TRUTH:
                        population = source_lookup.get((sample, selection, pt, parent, truth), (0.0, 0.0))
                        for threshold in thresholds:
                            split = [
                                _score_count(score_lookup, sample, selection, pt, parent,
                                             truth, threshold, child)
                                for child in CHILDREN
                            ]
                            residual = population[0] - sum(v[0] for v in split)
                            residual2 = population[1] - sum(v[1] for v in split)
                            tolerance = 1e-9 * max(1.0, abs(population[0]), population[1])
                            if abs(residual) > tolerance or abs(residual2) > tolerance:
                                raise RuntimeError(
                                    f"CvsB Sumw/Sumw2 closure failed: {sample}/{selection}/{pt}/"
                                    f"{parent}/{truth}/{threshold}: {residual}, {residual2}"
                                )

    result = []
    for selection in selections:
        for pt in pts:
            for truth in TRUTH:
                for threshold in thresholds:
                    for child in (*CHILDREN, "all"):
                        for wp, max_rank in WP_PASS_MAX_RANK.items():
                            sample_counts = {}
                            for sample in samples:
                                pass_count = [0.0, 0.0]
                                fail_count = [0.0, 0.0]
                                for rank, parent in enumerate(parents, start=1):
                                    value = _score_count(
                                        score_lookup, sample, selection, pt, parent,
                                        truth, threshold, child,
                                    )
                                    target = pass_count if rank <= max_rank else fail_count
                                    target[0] += value[0]
                                    target[1] += value[1]
                                eff, eff_err = _weighted_eff(
                                    pass_count[0], fail_count[0], pass_count[1], fail_count[1]
                                )
                                sample_counts[sample] = (pass_count, fail_count, eff, eff_err)
                            n_pass, n_fail, n_eff, n_eff_err = sample_counts[samples[0]]
                            a_pass, a_fail, a_eff, a_eff_err = sample_counts[samples[1]]
                            ratio = a_eff / n_eff if math.isfinite(n_eff) and n_eff > 0 else math.nan
                            ratio_err = (
                                math.sqrt((a_eff_err / n_eff) ** 2 + (a_eff * n_eff_err / n_eff**2) ** 2)
                                if math.isfinite(ratio) and math.isfinite(a_eff_err) and math.isfinite(n_eff_err)
                                else math.nan
                            )
                            result.append({
                                "selection": selection, "native_probe_pt": pt,
                                "truth_flavour": truth, "cvsb_threshold": threshold,
                                "cvsb_child": child, "physical_pcbt_wp": wp,
                                "nominal_pass_sumw": n_pass[0], "nominal_pass_sumw2": n_pass[1],
                                "nominal_fail_sumw": n_fail[0], "nominal_fail_sumw2": n_fail[1],
                                "nominal_efficiency": n_eff, "nominal_efficiency_uncertainty": n_eff_err,
                                "alternative_pass_sumw": a_pass[0], "alternative_pass_sumw2": a_pass[1],
                                "alternative_fail_sumw": a_fail[0], "alternative_fail_sumw2": a_fail[1],
                                "alternative_efficiency": a_eff, "alternative_efficiency_uncertainty": a_eff_err,
                                "alternative_over_nominal_conditional_tagging_sf": ratio,
                                "ratio_uncertainty_independent_generators": ratio_err,
                                "pass_definition": f"exclusive probe-PCBT ranks 1 through {max_rank}",
                                "fail_definition": f"exclusive probe-PCBT ranks {max_rank + 1} through 6",
                                "denominator": "all six valid exclusive b-lepton PCBT ranks in this same truth/pT/WMax/CvsB child",
                                "source_truth_sf_warning": "physical PCBT pass/fail response; not the CvsB-child selection-transfer ratio in blep_cvsb_truth_sf_stability.csv",
                            })

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)
    print(f"wrote {len(result)} rows to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
