#!/usr/bin/env python3
"""Build common-grid truth-reference SF and transfer tables.

The numerical SF definition remains owned by ``config_tools.truth_reference``
and the exact weighted-yield readers below are the same Fit contracts used by
the closure plots. This diagnostic only organises those points by topology,
probe and physical tagger. Transfer values are central-only because the stored
truth products do not retain the required joint covariance, including the
shared-background terms in the topology comparisons.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys


REPO = Path(__file__).resolve().parents[2]
for item in (REPO, REPO / "Fit/src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from config_tools import (
    arguments_utils,
    effmc_utils,
    fit_yield_contract,
    sample_renderer,
    truth_reference,
)


COMMON_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
INTERVALS = (
    ("100-90", "100"),
    ("90-85", "90"),
    ("85-77", "85"),
    ("77-70", "77"),
    ("70-65", "70"),
    ("65-0", "65"),
)
FLAVOURS = (("l", "light"), ("c", "charm"), ("b", "bottom"))


def _settings_args(path: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(cli, parser)


def _finite(value: float, label: str) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise RuntimeError(f"non-finite {label}: {value}")
    return value


def _sum_zll(args, samples, flavour: str, wp: str, low: int, high: int):
    """Return exact canonical Zll interval pass/fail Sumw and Sumw2."""
    total = [0.0, 0.0]
    selected = [0.0, 0.0]
    for sample in samples:
        points = {
            interval_wp: fit_yield_contract.zll_truth_interval_point(
                args, sample, flavour, interval_wp, low, high
            )
            for _, interval_wp in INTERVALS
        }
        sample_total = [sum(point[index] for point in points.values()) for index in (0, 1)]
        sample_selected = points[str(wp)]
        total[0] += float(sample_total[0])
        total[1] += float(sample_total[1])
        selected[0] += float(sample_selected[0])
        selected[1] += float(sample_selected[1])
    fail = [total[0] - selected[0], total[1] - selected[1]]
    values = (*selected, *fail, *total)
    if not all(math.isfinite(float(value)) for value in values):
        raise RuntimeError(
            f"non-finite Zll interval yield flavour={flavour}, WP={wp}, "
            f"pT=[{low},{high}): {values}"
        )
    if selected[1] < 0.0 or fail[1] < -1.0e-8:
        raise RuntimeError(
            f"invalid Zll Sumw2 for flavour={flavour}, WP={wp}, "
            f"pT=[{low},{high}): selected={selected}, fail={fail}"
        )
    return selected[0], fail[0], max(selected[1], 0.0), max(fail[1], 0.0)


def _sum_ttbar(
    args,
    samples,
    scope: str,
    flavour: str,
    wp: str,
    low: int,
    high: int,
    sample_blocks,
):
    values = effmc_utils.ttbar_scope_pass_fail_yields(
        flavour,
        args,
        wp,
        low,
        high,
        scope=scope,
        sample_names=samples,
        sample_blocks=sample_blocks,
    )
    values = tuple(_finite(value, f"ttbar {scope} yield") for value in values)
    if values[2] < 0.0 or values[3] < 0.0:
        raise RuntimeError(f"negative ttbar Sumw2 for {scope}/{flavour}/{wp}: {values}")
    return values


def _efficiency(pass_sumw, fail_sumw, pass_sumw2, fail_sumw2):
    return effmc_utils.weighted_efficiency(
        float(pass_sumw), float(fail_sumw), float(pass_sumw2), float(fail_sumw2)
    )


def _truth_row(
    args,
    *,
    process: str,
    probe: str,
    physical_tagger: str,
    scope: str | None,
    flavour: str,
    flavour_label: str,
    interval: str,
    wp: str,
    low: int,
    high: int,
    nominal_samples: list[str],
    alternative_samples: list[str],
    sample_blocks=None,
):
    if process == "zll":
        args.zll_parent_tagger = physical_tagger
        nominal = _sum_zll(args, nominal_samples, flavour, wp, low, high)
        alternative = _sum_zll(args, alternative_samples, flavour, wp, low, high)
        point = truth_reference.truth_sf_pcbt(
            args, flavour, wp, low, high, scope="global_ttbar"
        )
        covariance_status = "marginal_efficiency_propagation"
    else:
        nominal = _sum_ttbar(
            args, nominal_samples, scope, flavour, wp, low, high, sample_blocks
        )
        alternative = _sum_ttbar(
            args, alternative_samples, scope, flavour, wp, low, high, sample_blocks
        )
        point = truth_reference.ttbar_truth_sf_point(
            args,
            flavour,
            wp,
            low,
            high,
            scope=scope,
            sample_blocks=sample_blocks,
        )
        covariance_status = "marginal_efficiency_propagation"

    nominal_eff, nominal_eff_error = _efficiency(*nominal)
    alternative_eff, alternative_eff_error = _efficiency(*alternative)
    nominal_total = nominal[0] + nominal[1]
    alternative_total = alternative[0] + alternative[1]
    nominal_total_sumw2 = nominal[2] + nominal[3]
    alternative_total_sumw2 = alternative[2] + alternative[3]

    return {
        "process": process,
        "probe": probe,
        "physical_tagger": physical_tagger,
        "flavour": flavour_label,
        "flavour_token": flavour,
        "pcbt_interval": interval,
        "pcbt_wp": wp,
        "pt_low": low,
        "pt_high": high,
        "nominal_sample": ";".join(nominal_samples),
        "alternative_sample": ";".join(alternative_samples),
        "nominal_pass_sumw": nominal[0],
        "nominal_fail_sumw": nominal[1],
        "nominal_pass_sumw2": nominal[2],
        "nominal_fail_sumw2": nominal[3],
        "alternative_pass_sumw": alternative[0],
        "alternative_fail_sumw": alternative[1],
        "alternative_pass_sumw2": alternative[2],
        "alternative_fail_sumw2": alternative[3],
        "nominal_efficiency": nominal_eff,
        "nominal_efficiency_error": nominal_eff_error,
        "alternative_efficiency": alternative_eff,
        "alternative_efficiency_error": alternative_eff_error,
        "truth_sf": point.ratio if process == "zll" else point["truth_sf"],
        "truth_sf_error": point.ratio_error if process == "zll" else point["truth_sf_uncertainty"],
        "effective_entries": (
            nominal_total * nominal_total / nominal_total_sumw2
            if nominal_total_sumw2 > 0.0 else 0.0
        ),
        "covariance_status": covariance_status,
        "truth_definition": "canonical alternative/nominal interval efficiency; WP100 is the physical 100-90 interval",
        "status": "ok",
    }


def _truth_samples(args, regime: str, kind: str) -> list[str]:
    samples = truth_reference.source_samples(args, regime, kind)
    if not samples:
        raise RuntimeError(f"No {kind} {regime} truth samples resolved")
    return list(samples)


def _build_rows(zll_direct: Path, zll_flip: Path, ttbar: Path):
    rows = []
    zll_args = {
        "GN2v01": _settings_args(zll_direct),
        "GN2Flip": _settings_args(zll_flip),
    }
    for tagger, args in zll_args.items():
        nominal = _truth_samples(args, "zll", "nominal")
        alternative = _truth_samples(args, "zll", "alt")
        for interval, wp in INTERVALS:
            for low, high in COMMON_PT:
                for flavour, label in FLAVOURS:
                    rows.append(_truth_row(
                        args,
                        process="zll", probe="zll", physical_tagger=tagger,
                        scope=None, flavour=flavour, flavour_label=label,
                        interval=interval, wp=wp, low=low, high=high,
                        nominal_samples=nominal, alternative_samples=alternative,
                    ))

    ttbar_args = _settings_args(ttbar)
    ttbar_sample_blocks = sample_renderer.build_samples(ttbar_args)
    nominal = _truth_samples(ttbar_args, "ttbar_sl", "nominal")
    alternative = _truth_samples(ttbar_args, "ttbar_sl", "alt")
    for probe, scope in (("bLep", "electron_blep"), ("W", "muon_wprobe")):
        for interval, wp in INTERVALS:
            for low, high in COMMON_PT:
                for flavour, label in FLAVOURS:
                    rows.append(_truth_row(
                        ttbar_args,
                        process="ttbar", probe=probe, physical_tagger="GN2v01",
                        scope=scope, flavour=flavour, flavour_label=label,
                        interval=interval, wp=wp, low=low, high=high,
                        nominal_samples=nominal, alternative_samples=alternative,
                        sample_blocks=ttbar_sample_blocks,
                    ))
    return rows


def _transfer_rows(rows):
    grouped = {}
    for row in rows:
        key = (row["process"], row["probe"], row["flavour"], row["pcbt_interval"], row["pt_low"], row["pt_high"])
        grouped.setdefault(key, {})[row["physical_tagger"]] = row

    tagger_rows = []
    process_rows = []
    for key, values in sorted(grouped.items()):
        process, probe, flavour, interval, low, high = key
        if process == "zll" and {"GN2v01", "GN2Flip"}.issubset(values):
            direct, flip = values["GN2v01"], values["GN2Flip"]
            denominator = float(direct["truth_sf"])
            numerator = float(flip["truth_sf"])
            tagger_rows.append({
                "process": process, "probe": probe, "flavour": flavour,
                "pcbt_interval": interval, "pt_low": low, "pt_high": high,
                "numerator_tagger": "GN2Flip", "denominator_tagger": "GN2v01",
                "numerator_sf": numerator, "denominator_sf": denominator,
                "transfer": numerator / denominator if denominator else "",
                "transfer_error": "",
                "covariance_status": "unavailable_shared_Zll_jets",
                "status": "central_value_only",
            })

    zll = {(r["flavour"], r["pcbt_interval"], r["pt_low"], r["pt_high"]): r
           for r in rows if r["process"] == "zll" and r["physical_tagger"] == "GN2v01"}
    for row in rows:
        if row["process"] != "ttbar":
            continue
        key = (row["flavour"], row["pcbt_interval"], row["pt_low"], row["pt_high"])
        denominator_row = zll.get(key)
        if denominator_row is None:
            continue
        denominator = float(denominator_row["truth_sf"])
        numerator = float(row["truth_sf"])
        numerator_error = abs(float(row["truth_sf_error"]))
        denominator_error = abs(float(denominator_row["truth_sf_error"]))
        transfer = numerator / denominator if denominator else math.nan
        process_rows.append({
            "process_numerator": "ttbar",
            "probe_numerator": row["probe"],
            "physical_tagger": "GN2v01",
            "flavour": row["flavour"],
            "pcbt_interval": row["pcbt_interval"],
            "pt_low": row["pt_low"], "pt_high": row["pt_high"],
            "numerator_sf": numerator, "denominator_sf": denominator,
            "numerator_sf_error": numerator_error,
            "denominator_sf_error": denominator_error,
            "transfer": transfer, "transfer_error": "",
            "covariance_status": "unavailable_shared_background_and_topology_covariance",
            "generator_stress": (
                "ttbar "
                f"{row['alternative_sample'].split(';')[0]}/"
                f"{row['nominal_sample'].split(';')[0]} vs Zll "
                f"{denominator_row['alternative_sample'].split(';')[0]}/"
                f"{denominator_row['nominal_sample'].split(';')[0]}"
            ),
            "status": "central_value_only",
        })
    return tagger_rows, process_rows


def _write_csv(path: Path, rows):
    rows = list(rows)
    if not rows:
        raise RuntimeError(f"Refusing to write empty diagnostic table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def build(args):
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    rows = _build_rows(args.zll_direct, args.zll_flip, args.ttbar)
    tagger_rows, process_rows = _transfer_rows(rows)
    _write_csv(output / "tagger_process_sf_points.csv", rows)
    _write_csv(output / "tagger_sf_transfer.csv", tagger_rows)
    _write_csv(output / "process_sf_transfer.csv", process_rows)
    _write_csv(output / "tagger_process_interaction.csv", [{
        "process": "ttbar", "probe": "bLep/W", "physical_tagger_pair": "GN2Flip/GN2v01",
        "status": "unsupported", "reason": "ttbar rich truth parent exposes only the maintained GN2v01 rank axis",
    }])
    summary = {
        "common_pt_bins": [list(item) for item in COMMON_PT],
        "pcbt_intervals": [item[0] for item in INTERVALS],
        "rows": len(rows), "tagger_transfer_rows": len(tagger_rows),
        "process_transfer_rows": len(process_rows),
        "zll_tagger_covariance": "not available from stored aggregate truth products; no formal transfer significance",
        "process_transfer_covariance": "not available for shared-background and topology ratios; transfer errors omitted",
        "ttbar_physical_gn2flip": "unsupported by current rich parent axes",
        "settings": {
            "zll_direct": str(args.zll_direct), "zll_flip": str(args.zll_flip),
            "ttbar": str(args.ttbar),
        },
    }
    (output / "tagger_process_sf_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zll-direct", type=Path, required=True)
    parser.add_argument("--zll-flip", type=Path, required=True)
    parser.add_argument("--ttbar", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    build(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
