"""Compact nominal AntiSF source/provenance tables and efficiency plots."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from config_tools import effmc_utils, fit_paths, fit_yield_contract, samples_utils


def _source_points(args, sample, flavour, low, high, sample_blocks):
    regime = effmc_utils._sample_regime(args, sample)
    result = []
    if regime == "ttbar_sl":
        electron = fit_yield_contract.electron_pcbt_bin_points(
            args, sample, flavour, low, high, sample_blocks=sample_blocks
        )
        wprobe = effmc_utils._wprobe_sample_block_bin_points(
            args, sample, flavour, low, high, sample_blocks=sample_blocks
        )
        result.extend((("ttbar", "bLep", electron), ("ttbar", "W", wprobe)))
    elif regime == "zll":
        zll = effmc_utils._fit_interval_bin_points(
            args, sample, flavour, low, high, "zll", sample_blocks=sample_blocks
        )
        result.append(("zll", "Zll", zll))
    else:  # pragma: no cover - explicit Fit model is exhaustive
        raise RuntimeError(f"Unsupported AntiSF source regime: {regime}")
    return result


def _efficiency(points, wp):
    pass_sumw, pass_sumw2 = points[str(wp)]
    total_sumw = sum(value for value, _ in points.values())
    total_sumw2 = sum(value for _, value in points.values())
    fail_sumw = total_sumw - pass_sumw
    fail_sumw2 = total_sumw2 - pass_sumw2
    if fail_sumw2 < -1.0e-8:
        raise RuntimeError(
            f"AntiSF provenance Sumw2 does not close for WP={wp}: "
            f"total={total_sumw2}, pass={pass_sumw2}"
        )
    fail_sumw2 = max(0.0, fail_sumw2)
    efficiency, uncertainty = effmc_utils.weighted_efficiency(
        pass_sumw, fail_sumw, pass_sumw2, fail_sumw2
    )
    return {
        "pass_sumw": pass_sumw,
        "pass_sumw2": pass_sumw2,
        "fail_sumw": fail_sumw,
        "fail_sumw2": fail_sumw2,
        "denominator_sumw": total_sumw,
        "denominator_sumw2": total_sumw2,
        "efficiency": efficiency,
        "efficiency_error": uncertainty,
    }


def collect_antisf_provenance(args, sample_blocks=None):
    """Return source-level and pooled nominal AntiSF provenance rows."""
    if sample_blocks is None:
        sample_blocks = fit_yield_contract.generated_sample_blocks(args)
    samples = effmc_utils._resolved_mc_samples(args, source_kind="nominal")
    rows = []
    grouped = {}
    source_entries = []
    for low, high in (tuple(value) for value in args.jet_pt.values()):
        for flavour in ("b", "c", "l"):
            for sample in samples:
                for topology, probe, points in _source_points(
                    args, sample, flavour, low, high, sample_blocks
                ):
                    key = (topology, probe, flavour, int(low), int(high))
                    pooled_key = ("pooled", "pooled", flavour, int(low), int(high))
                    grouped.setdefault(key, {})
                    grouped.setdefault(pooled_key, {})
                    for wp, point in points.items():
                        value, variance = point
                        grouped[key].setdefault(wp, [0.0, 0.0])
                        grouped[key][wp][0] += value
                        grouped[key][wp][1] += variance
                        grouped[pooled_key].setdefault(wp, [0.0, 0.0])
                        grouped[pooled_key][wp][0] += value
                        grouped[pooled_key][wp][1] += variance
                    source_entries.append(
                        (sample, topology, probe, flavour, int(low), int(high), points)
                    )
    pooled_points = {}
    population_points = {}
    for (topology, probe, flavour, low, high), points in grouped.items():
        if topology == "pooled":
            pooled_points[(flavour, low, high)] = {
                wp: tuple(values) for wp, values in points.items()
            }
        else:
            population_points[(topology, probe, flavour, low, high)] = {
                wp: tuple(values) for wp, values in points.items()
            }

    def append_rows(source, population, topology, probe, flavour, low, high, points, provenance):
        pooled = pooled_points[(flavour, low, high)]
        for wp in sorted(points, key=lambda value: (value == "100", value)):
            metrics = _efficiency(points, wp)
            rows.append({
                "source": source,
                "population": population,
                "topology": topology,
                "probe": probe,
                "flavour": flavour,
                "pcbt_interval": wp,
                "wp": wp,
                "pt_low": low,
                "pt_high": high,
                "sumw": metrics["pass_sumw"],
                "sumw2": metrics["pass_sumw2"],
                "efficiency": metrics["efficiency"],
                "pooled_efficiency": _efficiency(pooled, wp)["efficiency"],
                "provenance": provenance,
                **metrics,
            })

    for sample, topology, probe, flavour, low, high, points in source_entries:
        population = "Zll" if topology == "zll" else f"{topology}_{probe}"
        append_rows(
            sample, population, topology, probe, flavour, low, high, points,
            f"{Path(fit_paths.split_dir_for_args(args)) / (sample + '.root')}::{probe}",
        )

    for (topology, probe, flavour, low, high), points in population_points.items():
        population = "Zll" if topology == "zll" else f"{topology}_{probe}"
        append_rows(
            "population", population, topology, probe, flavour, low, high, points,
            "sum of nominal configured sources for this population",
        )

    for (topology, probe, flavour, low, high), points in grouped.items():
        if topology != "pooled":
            continue
        points = {wp: tuple(values) for wp, values in points.items()}
        append_rows(
            "pooled", "pooled", "pooled", "pooled", flavour, low, high, points,
            "sum of nominal configured MC sources and active probe populations",
        )
    if not rows:
        raise RuntimeError("No nominal AntiSF provenance rows were produced")
    return rows


def write_antisf_provenance(rows, output: Path):
    output = Path(output).expanduser()
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with output.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover
        raise RuntimeError("matplotlib is required for AntiSF provenance plots") from exc
    figure, axes = plt.subplots(1, 3, figsize=(14.0, 4.5), sharey=True)
    populations = ("ttbar_bLep", "ttbar_W", "Zll")
    for axis, flavour in zip(axes, ("b", "c", "l")):
        selected = [
            row for row in rows
            if row["source"] == "population"
            and row["population"] in populations
            and row["flavour"] == flavour
            and row["wp"] == "100"
        ]
        pooled = {
            (row["pt_low"], row["pt_high"]): row["efficiency"]
            for row in rows
            if row["source"] == "pooled"
            and row["flavour"] == flavour
            and row["wp"] == "100"
        }
        for population in populations:
            points = sorted(
                (row for row in selected if row["population"] == population),
                key=lambda row: row["pt_low"],
            )
            if not points:
                continue
            x = [(row["pt_low"] + row["pt_high"]) / 2.0 for row in points]
            axis.plot(
                x,
                [row["efficiency"] / pooled[(row["pt_low"], row["pt_high"])] for row in points],
                marker="o",
                label=population,
            )
        axis.axhline(1.0, color="black", linewidth=0.8)
        axis.set_title(f"{flavour}-probe")
        axis.set_xlabel("Probe pT [GeV]")
        axis.grid(True, alpha=0.25)
    axes[0].set_ylabel("Population / pooled WP100 fail efficiency")
    axes[-1].legend(fontsize=8)
    figure.suptitle("Nominal AntiSF population provenance")
    figure.tight_layout()
    figure.savefig(output.with_suffix(".png"), dpi=160)
    figure.savefig(output.with_suffix(".pdf"))
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parsed = parser.parse_args(argv)
    from config_tools import arguments_utils
    cli = argparse.Namespace(
        settings_file=parsed.settings, mode="production", dry_run=False,
        postprocess_root_override=None,
    )
    args = arguments_utils.args_from_config(cli)
    write_antisf_provenance(collect_antisf_provenance(args), parsed.output)


if __name__ == "__main__":
    main()
