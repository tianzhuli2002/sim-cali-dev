#!/usr/bin/env python3
"""Write exact Zll flavour-NF truth tables for the active split campaign.

The calculation is deliberately based on the canonical physical PCBT
interval histograms, not on auxiliary score children.  Each flavour and pT
cell is summed over the six exclusive intervals (100, 90, 85, 77, 70, 65)
before forming alternative/nominal ratios.  This makes the direct-versus-
Flip population check independent of the selected score replacements.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[2]
for item in (REPO, REPO / "Fit/src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from config_tools import arguments_utils, fit_yield_contract, samples_utils


TAGGERS = ("GN2v01", "GN2Flip")
FLAVOURS = (("l", "light"), ("c", "charm"), ("b", "bottom"))
INTERVALS = ("100", "90", "85", "77", "70", "65")
NATIVE = ((20, 50), (50, 100), (100, 150), (150, 300))
COMMON = ((20, 40), (40, 60), (60, 140), (140, 400))


def _ratio_error(alt, alt2, nominal, nominal2):
    if nominal <= 0.0:
        raise ZeroDivisionError(f"Non-positive nominal yield {nominal}")
    return math.sqrt(alt2 / nominal**2 + alt**2 * nominal2 / nominal**4)


def _sample(args, source_kind):
    samples = samples_utils.resolve_yield_source_samples(
        args, "zll", source_kind=source_kind, with_run_tag=True
    )
    if not samples:
        raise RuntimeError(
            "The truth-NF diagnostic requires resolved merged samples for "
            f"source, got {source_kind}={samples!r}"
        )
    return tuple(samples)


def _point(args, samples, flavour, wp, pt):
    sumw = sumw2 = 0.0
    for sample in samples:
        value, variance = fit_yield_contract.zll_truth_interval_point(
            args, sample, flavour, wp, int(pt[0]), int(pt[1])
        )
        sumw += float(value)
        sumw2 += float(variance)
    return sumw, sumw2


def _rows(args):
    rows = []
    nominal = _sample(args, "nominal")
    alternative = _sample(args, "alt")
    for tagger in TAGGERS:
        args.zll_parent_tagger = tagger
        for scheme, intervals in (("native", NATIVE), ("common", COMMON)):
            for low, high in intervals:
                for flavour, label in FLAVOURS:
                    nominal_sumw = nominal_sumw2 = 0.0
                    alternative_sumw = alternative_sumw2 = 0.0
                    for wp in INTERVALS:
                        n, n2 = _point(args, nominal, flavour, wp, (low, high))
                        a, a2 = _point(args, alternative, flavour, wp, (low, high))
                        nominal_sumw += float(n)
                        nominal_sumw2 += float(n2)
                        alternative_sumw += float(a)
                        alternative_sumw2 += float(a2)
                    truth = alternative_sumw / nominal_sumw
                    row = {
                        "physical_tagger": tagger,
                        "pT_scheme": scheme,
                        "pT_bin": f"{low}_{high}",
                        "flavour": label,
                        "nominal_yield": nominal_sumw,
                        "nominal_sumw2": nominal_sumw2,
                        "alternative_yield": alternative_sumw,
                        "alternative_sumw2": alternative_sumw2,
                        "truth_NF": truth,
                        "truth_NF_unc": _ratio_error(
                            alternative_sumw, alternative_sumw2,
                            nominal_sumw, nominal_sumw2,
                        ),
                        "exclusive_intervals": ",".join(INTERVALS),
                        "nominal_samples": ",".join(nominal),
                        "alternative_samples": ",".join(alternative),
                        "truth_definition": "sum over canonical PCBT intervals, then alternative/nominal",
                    }
                    if not all(math.isfinite(float(row[key])) for key in (
                        "nominal_yield", "nominal_sumw2", "alternative_yield",
                        "alternative_sumw2", "truth_NF", "truth_NF_unc",
                    )):
                        raise RuntimeError(f"Non-finite truth-NF row: {row}")
                    rows.append(row)
    return rows


def _write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _check_direct_flip(rows):
    by_cell = {
        (row["pT_scheme"], row["pT_bin"], row["flavour"]): row
        for row in rows
    }
    comparison = []
    maximum = 0.0
    for key in sorted(by_cell):
        direct = next(row for row in rows if row["physical_tagger"] == "GN2v01" and (row["pT_scheme"], row["pT_bin"], row["flavour"]) == key)
        flip = next(row for row in rows if row["physical_tagger"] == "GN2Flip" and (row["pT_scheme"], row["pT_bin"], row["flavour"]) == key)
        difference = float(direct["truth_NF"]) - float(flip["truth_NF"])
        scale = max(abs(float(direct["truth_NF"])), abs(float(flip["truth_NF"])), 1.0)
        relative = abs(difference) / scale
        maximum = max(maximum, relative)
        comparison.append({
            "pT_scheme": key[0],
            "pT_bin": key[1],
            "flavour": key[2],
            "GN2v01_truth_NF": direct["truth_NF"],
            "GN2Flip_truth_NF": flip["truth_NF"],
            "absolute_difference": difference,
            "relative_difference": relative,
        })
    if maximum > 1.0e-8:
        raise RuntimeError(
            "Direct-vs-Flip truth-NF invariant failed: "
            f"maximum relative difference={maximum:.6g}"
        )
    return comparison, maximum


def _plot(rows, output):
    native = [row for row in rows if row["pT_scheme"] == "native"]
    labels = [f"{low}-{high}" for low, high in NATIVE]
    positions = list(range(len(labels)))
    fig, axes = plt.subplots(3, 1, figsize=(7.4, 8.0), sharex=True)
    for axis, (_, flavour) in zip(axes, FLAVOURS):
        for tagger, marker in (("GN2v01", "o"), ("GN2Flip", "s")):
            values = [
                float(next(row for row in native
                          if row["physical_tagger"] == tagger
                          and row["flavour"] == flavour
                          and row["pT_bin"] == f"{low}_{high}")["truth_NF"])
                for low, high in NATIVE
            ]
            axis.plot(positions, values, marker=marker, label=tagger)
        axis.axhline(1.0, color="black", linewidth=0.8)
        axis.set_ylabel(f"NF {flavour}")
        axis.grid(alpha=0.2)
        axis.legend(frameon=False, fontsize=8)
    axes[-1].set_xticks(positions, labels)
    axes[-1].set_xlabel("Zll native pT bin [GeV]")
    fig.suptitle("Zll truth flavour normalisations: direct versus Flip")
    fig.tight_layout()
    fig.savefig(output, dpi=170)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", required=True)
    parser.add_argument("--output", type=Path, required=True)
    cli = parser.parse_args(argv)
    settings_parser = arguments_utils.parser_arguments()
    cli_settings = settings_parser.parse_args(["--settings", cli.settings])
    args = arguments_utils.args_from_config(cli_settings, settings_parser)
    if args.fit_target != "alt_mc" or args.fit_model.zll is None:
        raise ValueError("zll_nf_truth.py requires a Zll alt_mc settings file")
    rows = _rows(args)
    output = cli.output
    output.mkdir(parents=True, exist_ok=True)
    _write_csv(output / "zll_nf_truth.csv", rows)
    comparison, maximum = _check_direct_flip(rows)
    _write_csv(output / "zll_nf_truth_direct_vs_flip.csv", comparison)
    _plot(rows, output / "zll_nf_truth_direct_vs_flip.png")
    print(f"wrote {len(rows)} truth-NF rows; max direct-vs-Flip relative difference={maximum:.6g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
