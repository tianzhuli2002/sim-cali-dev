#!/usr/bin/env python3
"""Validate and document the standalone truth-SF contract.

The fitted SFs are attached to physical exclusive PCBT intervals.  This
diagnostic deliberately reads the already-produced truth-SF table for the
numerical comparisons and uses the shared Zll truth parent only for the
separate physical GN2v01/GN2Flip rank-migration diagnostic.
"""

from __future__ import annotations

import argparse
from array import array
import csv
import json
import math
from pathlib import Path
import sys


REPO = Path(__file__).resolve().parents[2]
for import_path in (REPO, REPO / "Fit/src"):
    if str(import_path) not in sys.path:
        sys.path.insert(0, str(import_path))


COMMON_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
INTERVALS = (
    ("100-90", "100"),
    ("90-85", "90"),
    ("85-77", "85"),
    ("77-70", "77"),
    ("70-65", "70"),
    ("65-0", "65"),
)
FLAVOURS = ("light", "charm", "bottom")
FLAVOUR_TOKEN = {"light": "l", "charm": "c", "bottom": "b"}
PT_LABEL = {pt: f"{pt[0]}-{pt[1]}" for pt in COMMON_PT}


def _read(path: Path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def _write_csv(path: Path, rows):
    rows = list(rows)
    if not rows:
        raise RuntimeError(f"Refusing to write empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = []
    for row in rows:
        for field in row:
            if field not in fields:
                fields.append(field)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _float(row, key):
    value = row.get(key, "")
    if value in ("", "nan", "NaN", "None"):
        return math.nan
    value = float(value)
    if not math.isfinite(value):
        raise RuntimeError(f"Non-finite {key} in truth table: {value}")
    return value


def _contract_rows(rows):
    """Add explicit population and fitted-parameter semantics to each row."""
    result = []
    for row in rows:
        interval = row["pcbt_interval"]
        wp = row["pcbt_wp"]
        flavour = row["flavour"]
        process = row["process"]
        probe = row["probe"]
        if interval == "100-90":
            parameter = f"AntiSF{FLAVOUR_TOKEN[flavour]}_{{pt}}"
            attachment = "derived unitary AntiSF for physical FAILWP90/100-90"
        else:
            parameter = f"SF{FLAVOUR_TOKEN[flavour]}_pcbt{wp}_{{pt}}"
            attachment = f"ordinary physical exclusive PCBT {interval} SF"
        if process == "zll":
            population = "selected Zll probe jet"
            scope = "fit_mixture: primary generator source plus nominal backgrounds"
        elif probe == "bLep":
            population = "selected ttbar electron-channel bLep probe jet"
            scope = "fit_mixture: ttbar source plus nominal backgrounds"
        else:
            population = "selected ttbar muon-channel W1/W2 probe jets"
            scope = "fit_mixture: ttbar source plus nominal backgrounds"
        enriched = dict(row)
        enriched.update({
            "truth_reference_scope": scope,
            "probe_population": population,
            "flavour_definition": "canonical truth fit flavour l/c/b from the truth-capable parent",
            "numerator_population": f"{population}; physical exclusive PCBT {interval}; pT [{row['pt_low']},{row['pt_high']})",
            "denominator_population": f"{population}; complete six-interval physical PCBT partition; pT [{row['pt_low']},{row['pt_high']})",
            "pcbt_definition": "exclusive physical PCBT interval, not cumulative WP efficiency",
            "generator_variation": (
                "MadGraph/Sherpa" if process == "zll" else "Herwig/nominal"
            ),
            "weight_convention": "stored weighted Sumw and Sumw2; effective entries=(sumw)^2/sumw2",
            "fit_parameter_family": parameter,
            "fit_attachment_semantics": attachment,
            "ratio_semantics": "alternative exclusive efficiency / nominal exclusive efficiency",
            "yield_ratio_warning": "not an absolute alternative/nominal yield ratio",
        })
        result.append(enriched)
    return result


def _anti_sf_validation(rows):
    """Check direct 100-90 efficiency SF against the derived AntiSF formula."""
    groups = {}
    for row in rows:
        if row["process"] != "zll":
            continue
        key = (
            row["physical_tagger"], row["flavour"],
            int(row["pt_low"]), int(row["pt_high"]),
        )
        groups.setdefault(key, {})[row["pcbt_interval"]] = row

    checks = []
    for (tagger, flavour, low, high), values in sorted(groups.items()):
        if set(values) != {item[0] for item in INTERVALS}:
            raise RuntimeError(f"Incomplete physical PCBT partition for {tagger}/{flavour}/{low}-{high}")
        nominal_eff = {}
        alternative_eff = {}
        for interval, row in values.items():
            nominal_pass = _float(row, "nominal_pass_sumw")
            nominal_fail = _float(row, "nominal_fail_sumw")
            alternative_pass = _float(row, "alternative_pass_sumw")
            alternative_fail = _float(row, "alternative_fail_sumw")
            nominal_total = nominal_pass + nominal_fail
            alternative_total = alternative_pass + alternative_fail
            if nominal_total == 0.0 or alternative_total == 0.0:
                raise RuntimeError(f"Zero truth denominator for {tagger}/{flavour}/{interval}/{low}-{high}")
            nominal_eff[interval] = nominal_pass / nominal_total
            alternative_eff[interval] = alternative_pass / alternative_total
        direct = alternative_eff["100-90"] / nominal_eff["100-90"]
        tagged_sum = sum(
            nominal_eff[interval] * alternative_eff[interval] / nominal_eff[interval]
            for interval in ("90-85", "85-77", "77-70", "70-65", "65-0")
        )
        derived = (1.0 - tagged_sum) / nominal_eff["100-90"]
        residual = direct - derived
        checks.append({
            "physical_tagger": tagger,
            "flavour": flavour,
            "pt_low": low,
            "pt_high": high,
            "direct_sf_100_90": direct,
            "derived_antisf": derived,
            "absolute_residual": residual,
            "status": "pass" if abs(residual) <= 1.0e-8 else "FAIL",
        })
    if not checks:
        raise RuntimeError("No Zll AntiSF checks were produced")
    maximum = max(abs(float(row["absolute_residual"])) for row in checks)
    if maximum > 1.0e-8:
        raise RuntimeError(f"100-90 AntiSF consistency failed: max residual={maximum}")
    return checks


def _settings_args(path: Path):
    from config_tools import arguments_utils

    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(cli, parser)


def _representative_truth_checks(rows, settings):
    """Cross-check selected table cells through the maintained truth utility."""
    from config_tools import truth_reference

    lookup = {
        (row["process"], row["probe"], row["physical_tagger"], row["flavour"], row["pcbt_interval"], int(row["pt_low"]), int(row["pt_high"])): row
        for row in rows
    }
    requests = (
        ("zll", "zll", "GN2v01", "light", "65-0", "65", "global_ttbar"),
        ("zll", "zll", "GN2Flip", "light", "65-0", "65", "global_ttbar"),
        ("zll", "zll", "GN2v01", "charm", "90-85", "90", "global_ttbar"),
        ("ttbar", "W", "GN2v01", "charm", "65-0", "65", "muon_wprobe"),
        ("ttbar", "bLep", "GN2v01", "bottom", "90-85", "90", "electron_blep"),
    )
    output = []
    zll_args = {tagger: _settings_args(settings[tagger]) for tagger in ("GN2v01", "GN2Flip")}
    ttbar_args = _settings_args(settings["ttbar"])
    for process, probe, tagger, flavour, interval, wp, scope in requests:
        args = zll_args[tagger] if process == "zll" else ttbar_args
        args.zll_parent_tagger = tagger
        key = (process, probe, tagger, flavour, interval, 20, 40)
        row = lookup[key]
        if process == "zll":
            point = truth_reference.truth_sf_pcbt(args, FLAVOUR_TOKEN[flavour], wp, 20, 40, scope=scope)
            expected = point.ratio
            expected_error = point.ratio_error
        else:
            point = truth_reference.ttbar_truth_sf_point(args, FLAVOUR_TOKEN[flavour], wp, 20, 40, scope=scope)
            expected = point["truth_sf"]
            expected_error = point["truth_sf_uncertainty"]
        observed = float(row["truth_sf"])
        observed_error = float(row["truth_sf_error"])
        delta = observed - float(expected)
        output.append({
            "process": process,
            "probe": probe,
            "physical_tagger": tagger,
            "flavour": flavour,
            "pcbt_interval": interval,
            "pt_low": 20,
            "pt_high": 40,
            "table_truth_sf": observed,
            "canonical_truth_sf": expected,
            "absolute_difference": delta,
            "table_truth_sf_error": observed_error,
            "canonical_truth_sf_error": expected_error,
            "status": "pass" if abs(delta) <= 1.0e-10 else "FAIL",
        })
    if any(row["status"] != "pass" for row in output):
        raise RuntimeError("Representative truth-reference cross-check failed")
    return output


def _write_contract(output: Path, rows, checks, settings):
    output.mkdir(parents=True, exist_ok=True)
    _write_csv(output / "tagger_process_sf_points_contract.csv", _contract_rows(rows))
    _write_csv(output / "antisf_consistency.csv", checks)
    source_rows = []
    seen = set()
    for row in rows:
        key = (row["process"], row["probe"], row["physical_tagger"], row["nominal_sample"], row["alternative_sample"])
        if key in seen:
            continue
        seen.add(key)
        source_rows.append({
            "process": row["process"],
            "probe": row["probe"],
            "physical_tagger": row["physical_tagger"],
            "nominal_samples": row["nominal_sample"],
            "alternative_samples": row["alternative_sample"],
            "nominal_root_paths": ";".join(
                str(Path(settings["nominal_zll_root" if row["process"] == "zll" else "ttbar_nominal_root"]).parent / f"{sample}.root")
                for sample in row["nominal_sample"].split(";")
            ),
            "alternative_root_paths": ";".join(
                str(Path(settings["alternative_zll_root" if row["process"] == "zll" else "ttbar_alternative_root"]).parent / f"{sample}.root")
                for sample in row["alternative_sample"].split(";")
            ),
            "generator_variation": "MadGraph/Sherpa" if row["process"] == "zll" else "Herwig/nominal",
            "scope": "fit_mixture",
            "comparison_class": (
                "same_process_same_generator_pair" if row["process"] == "zll" and row["physical_tagger"] in {"GN2v01", "GN2Flip"}
                else "same_process_different_probe" if row["process"] == "ttbar"
                else "mixed_generator_stress"
            ),
            "metadata_status": "checked-in sample catalogue; tune/PDF details not available in local catalogue",
        })
    _write_csv(output / "truth_reference_source_manifest.csv", source_rows)
    contract = {
        "definition": "truth_sf = epsilon_alternative / epsilon_nominal",
        "efficiency": "sumw(selected canonical probe jets in one exclusive physical PCBT interval and pT bin) / sumw(all selected canonical probe jets of the same flavour and pT bin across the six-interval physical partition)",
        "not_used_as_truth_sf": ["absolute alternative/nominal yield ratio", "pass/fail odds", "cumulative WP efficiency"],
        "exclusive_intervals": [item[0] for item in INTERVALS],
        "common_pt_bins": [list(item) for item in COMMON_PT],
        "physical_taggers": ["GN2v01", "GN2Flip"],
        "probe_populations": ["Zll selected probe jet", "ttbar electron-channel bLep probe jet", "ttbar muon-channel W1/W2 probe jets"],
        "source_scope": "fit_mixture: source_samples includes the primary alternative/nominal source and nominal background sources exactly as used by the physical SF sample attachments",
        "generator_variations": {
            "zll": "Zll MadGraph / Zll Sherpa",
            "ttbar": "ttbar Herwig / nominal ttbar",
        },
        "generator_comparison_classification": {
            "zll_direct_vs_flip": "same selected Zll probe population and same Sherpa/MadGraph source pair; meaningful tagger comparison",
            "ttbar_blep_vs_w": "same Herwig/nominal source pair but distinct electron bLep and muon W1/W2 probe populations",
            "ttbar_vs_zll": "mixed-generator stress comparison only; not an intrinsic process-dependence measurement",
            "matched_cross_process_variation": "not available in the inspected current inputs",
        },
        "generator_metadata": {
            "zll": "checked-in FastFrames DSID/campaign metadata identifies Sherpa and MadGraph source campaigns; local tune/PDF/order details are not complete",
            "ttbar": "checked-in source metadata identifies nominal ttbar and Herwig alternatives; local tune/PDF/order details are not complete",
            "truth_jet_and_flavour": "canonical truth-capable parent and repository fit-flavour axis",
        },
        "derived_100_90": "AntiSF_f = [1 - sum_{tagged intervals} epsilon_nom_i * SF_i] / epsilon_nom_100-90; validated against direct alternative/nominal 100-90 efficiency ratio for every Zll tagger/flavour/common-pT cell",
        "anti_sf_max_absolute_residual": max(abs(float(row["absolute_residual"])) for row in checks),
        "direct_flip_covariance": "unavailable from stored aggregate products; transfer central values are reported without fabricated compatibility errors",
        "rank_migration_scope": "primary Z+jets source only, because the shared joint-rank parent is used to show physical tagger migration rather than to redefine the fit-mixture SF reference",
        "settings": {key: str(value) for key, value in settings.items()},
    }
    (output / "truth_reference_contract.json").write_text(json.dumps(contract, indent=2) + "\n")
    return contract


def _migration_rows(root_path: Path):
    import ROOT
    from zll_projection import SHARED_ZLL_AXIS, SHARED_ZLL_TRUTH_PARENT, SHARED_ZLL_TRUTH_VARIABLES

    key = "NOSYS/%s/hist_nd_%s_%s" % (
        SHARED_ZLL_TRUTH_PARENT,
        "_vs_".join(SHARED_ZLL_TRUTH_VARIABLES),
        SHARED_ZLL_TRUTH_PARENT,
    )
    root_file = ROOT.TFile.Open(str(root_path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open rank-migration source {root_path}")
    parent = root_file.Get(key)
    if not parent or not parent.InheritsFrom("THnBase"):
        root_file.Close()
        raise RuntimeError(f"Missing joint Zll truth parent {root_path}:{key}")
    coordinates = array("i", [0] * int(parent.GetNdimensions()))
    axes = tuple(parent.GetAxis(index) for index in range(int(parent.GetNdimensions())))
    table = {}
    excluded = {}
    try:
        for linear in range(int(parent.GetNbins())):
            sumw = float(parent.GetBinContent(linear, coordinates))
            sumw2 = float(parent.GetBinError2(linear))
            if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
                raise RuntimeError(f"Invalid joint-rank cell {linear} in {root_path}")
            values = tuple(float(axis.GetBinCenter(coordinates[index])) for index, axis in enumerate(axes))
            pt = values[SHARED_ZLL_AXIS["pt"]]
            if not (20.0 <= pt < 400.0):
                continue
            direct = int(round(values[SHARED_ZLL_AXIS["nominal_rank"]]))
            flip = int(round(values[SHARED_ZLL_AXIS["flip_rank"]]))
            flavour = int(round(values[SHARED_ZLL_AXIS["flavour"]]))
            if flavour not in range(3):
                continue
            pt_bin = next((pt_bin for pt_bin in COMMON_PT if pt_bin[0] <= pt < pt_bin[1]), None)
            if pt_bin is None:
                continue
            if direct not in range(1, 7) or flip not in range(1, 7):
                key_excluded = (flavour, pt_bin)
                old_sumw, old_sumw2 = excluded.get(key_excluded, (0.0, 0.0))
                excluded[key_excluded] = (old_sumw + sumw, old_sumw2 + sumw2)
                continue
            key_row = (flavour, pt_bin, direct, flip)
            sum_entry, sumw2_entry = table.get(key_row, (0.0, 0.0))
            table[key_row] = (sum_entry + sumw, sumw2_entry + sumw2)
    finally:
        parent.Delete()
        root_file.Close()

    rows = []
    for flavour in range(3):
        for pt_bin in COMMON_PT:
            for direct in range(1, 7):
                total = sum(table.get((flavour, pt_bin, direct, flip), (0.0, 0.0))[0] for flip in range(1, 7))
                total_sumw2 = sum(table.get((flavour, pt_bin, direct, flip), (0.0, 0.0))[1] for flip in range(1, 7))
                excluded_sumw, excluded_sumw2 = excluded.get((flavour, pt_bin), (0.0, 0.0))
                neff = total * total / total_sumw2 if total_sumw2 > 0.0 else math.nan
                for flip in range(1, 7):
                    sumw, sumw2 = table.get((flavour, pt_bin, direct, flip), (0.0, 0.0))
                    fraction = sumw / total if total != 0.0 else math.nan
                    rows.append({
                        "flavour": FLAVOURS[flavour],
                        "pt_low": pt_bin[0], "pt_high": pt_bin[1],
                        "direct_rank": direct, "flip_rank": flip,
                        "sumw": sumw, "sumw2": sumw2,
                        "direct_row_sumw": total,
                        "direct_row_sumw2": total_sumw2,
                        "matrix_excluded_sumw": excluded_sumw,
                        "matrix_excluded_sumw2": excluded_sumw2,
                        "row_fraction": fraction,
                        "direct_row_effective_entries": neff,
                        "status": "ok" if math.isfinite(fraction) else "unsupported",
                    })
    return rows


def _score_child_rows(root_path: Path, *, score: str, threshold: float):
    """Read generator-dependent child fractions from the rich truth parent."""
    import ROOT
    from zll_projection import (
        RAW_ZLL_AXIS,
        RAW_ZLL_TRUTH_PARENT,
        RAW_ZLL_TRUTH_VARIABLES,
        SHARED_ZLL_AXIS,
        SHARED_ZLL_TRUTH_PARENT,
        SHARED_ZLL_TRUTH_VARIABLES,
    )

    if score == "c_vs_light":
        parent_name, variables, axis_map, score_axis_name = (
            SHARED_ZLL_TRUTH_PARENT,
            SHARED_ZLL_TRUTH_VARIABLES,
            SHARED_ZLL_AXIS,
            "score",
        )
    elif score == "raw_gn2":
        parent_name, variables, axis_map, score_axis_name = (
            RAW_ZLL_TRUTH_PARENT,
            RAW_ZLL_TRUTH_VARIABLES,
            RAW_ZLL_AXIS,
            "raw_b",
        )
    else:
        raise ValueError(f"Unsupported Zll auxiliary score {score!r}")

    key = "NOSYS/%s/hist_nd_%s_%s" % (
        parent_name, "_vs_".join(variables), parent_name,
    )
    root_file = ROOT.TFile.Open(str(root_path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open score-response source {root_path}")
    parent = root_file.Get(key)
    if not parent or not parent.InheritsFrom("THnBase"):
        root_file.Close()
        raise RuntimeError(f"Missing score-response parent {root_path}:{key}")
    coordinates = array("i", [0] * int(parent.GetNdimensions()))
    axes = tuple(parent.GetAxis(index) for index in range(int(parent.GetNdimensions())))
    table = {}
    try:
        for linear in range(int(parent.GetNbins())):
            sumw = float(parent.GetBinContent(linear, coordinates))
            sumw2 = float(parent.GetBinError2(linear))
            if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
                raise RuntimeError(f"Invalid score-response cell {linear} in {root_path}")
            values = tuple(float(axis.GetBinCenter(coordinates[index])) for index, axis in enumerate(axes))
            pt = values[axis_map["pt"]]
            if not (20.0 <= pt < 400.0):
                continue
            pt_bin = next((item for item in COMMON_PT if item[0] <= pt < item[1]), None)
            if pt_bin is None:
                continue
            flavour = int(round(values[axis_map["flavour"]]))
            if flavour not in range(3):
                continue
            status = int(round(values[axis_map["status"]]))
            score_value = values[axis_map[score_axis_name]]
            if status != 0:
                child = "invalid"
            elif score_value < threshold:
                child = "low"
            else:
                child = "high"
            for tagger, rank_axis in (("GN2v01", "nominal_rank"), ("GN2Flip", "flip_rank")):
                rank = int(round(values[axis_map[rank_axis]]))
                if rank not in range(1, 7):
                    continue
                key_row = (tagger, FLAVOURS[flavour], pt_bin, rank, child)
                sum_entry, sumw2_entry = table.get(key_row, (0.0, 0.0))
                table[key_row] = (sum_entry + sumw, sumw2_entry + sumw2)
    finally:
        parent.Delete()
        root_file.Close()

    rows = []
    for tagger in ("GN2v01", "GN2Flip"):
        for flavour in FLAVOURS:
            for pt_bin in COMMON_PT:
                for rank, (interval, _) in enumerate(INTERVALS, start=1):
                    total = sum(table.get((tagger, flavour, pt_bin, rank, child), (0.0, 0.0))[0] for child in ("low", "high", "invalid"))
                    total_sumw2 = sum(table.get((tagger, flavour, pt_bin, rank, child), (0.0, 0.0))[1] for child in ("low", "high", "invalid"))
                    for child in ("low", "high", "invalid"):
                        sumw, sumw2 = table.get((tagger, flavour, pt_bin, rank, child), (0.0, 0.0))
                        fraction = sumw / total if total != 0.0 else math.nan
                        rows.append({
                            "score": score,
                            "threshold": threshold,
                            "generator_sample": "",
                            "physical_tagger": tagger,
                            "physical_parent": interval,
                            "flavour": flavour,
                            "pt_low": pt_bin[0], "pt_high": pt_bin[1],
                            "child": child,
                            "sumw": sumw, "sumw2": sumw2,
                            "parent_sumw": total, "parent_sumw2": total_sumw2,
                            "fraction": fraction,
                            "effective_entries": total * total / total_sumw2 if total_sumw2 > 0.0 else math.nan,
                            "status": "ok" if math.isfinite(fraction) else "unsupported",
                        })
    return rows


def _plot_child_fractions(rows, output: Path, *, score: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    output.mkdir(parents=True, exist_ok=True)
    for tagger in ("GN2v01", "GN2Flip"):
        selected = [row for row in rows if row["physical_tagger"] == tagger]
        figure, axes = plt.subplots(2, 3, figsize=(13.0, 7.0), sharex=True, sharey=True, constrained_layout=True)
        axes = np.asarray(axes).reshape(2, 3)
        for index, (interval, _) in enumerate(INTERVALS):
            axis = axes.flat[index]
            for sample, marker in (("nominal", "o"), ("alternative", "x")):
                for flavour, colour in (("light", "#1f77b4"), ("charm", "#d62728"), ("bottom", "#2ca02c")):
                    for child, linestyle in (("low", "-"), ("high", "--"), ("invalid", ":")):
                        subset = sorted(
                            [
                                row for row in selected
                                if row["generator_sample"] == sample
                                and row["flavour"] == flavour
                                and row["physical_parent"] == interval
                                and row["child"] == child
                            ],
                            key=lambda row: int(row["pt_low"]),
                        )
                        if not subset:
                            continue
                        axis.plot(
                            range(len(subset)), [float(row["fraction"]) for row in subset],
                            marker=marker, linestyle=linestyle, color=colour,
                            markersize=5,
                            label=f"{flavour} {child}" if index == 0 and sample == "nominal" else None,
                        )
            axis.set_title(f"PCBT {interval}")
            axis.set_xticks(range(len(COMMON_PT)), [PT_LABEL[item] for item in COMMON_PT])
            axis.grid(alpha=0.2)
        for axis in axes[-1]:
            axis.set_xlabel("jet pT [GeV]")
        for axis in axes[:, 0]:
            axis.set_ylabel("conditional child fraction")
        axes.flat[0].legend(frameon=False, fontsize=7, ncol=2, loc="best")
        figure.suptitle(
            f"Zll {tagger}: {score.replace('_', ' ')} child fractions at threshold "
            f"{float(rows[0]['threshold']):g}; primary generator sources\n"
            "circles=nominal, crosses=alternative; solid=low, dashed=high, dotted=invalid"
        )
        figure.savefig(output / f"zll_{score}_child_fractions_{tagger}.png", dpi=170)
        figure.savefig(output / f"zll_{score}_child_fractions_{tagger}.pdf")
        plt.close(figure)


def _selected_shape_cells(shape_path: Path, maximum: int = 2):
    """Select a small number of high-information cells for shape figures."""
    rows = [
        row for row in _read(shape_path)
        if row.get("physical_tagger") == "GN2v01"
        and row.get("population_status") == "all"
    ]
    rows.sort(key=lambda row: float(row["unit_area_shape_chi2"]), reverse=True)
    selected = []
    seen = set()
    for row in rows:
        key = (
            row["physical_parent"], row["flavour"],
            int(row["pT_low"]), int(row["pT_high"]),
        )
        if key in seen:
            continue
        seen.add(key)
        selected.append({
            "physical_parent": key[0], "flavour": key[1],
            "pt_low": key[2], "pt_high": key[3],
            "unit_area_shape_chi2": float(row["unit_area_shape_chi2"]),
            "shape_ndof": int(float(row["shape_ndof"])),
        })
        if len(selected) == maximum:
            break
    if not selected:
        raise RuntimeError(f"No direct-GN2v01 shape cells found in {shape_path}")
    return selected


def _sv_mass_shape(root_path: Path, cell):
    """Read one unit-area SV-mass shape from the canonical Zll truth parent."""
    import ROOT
    from zll_projection import SHARED_ZLL_AXIS, SHARED_ZLL_TRUTH_PARENT, SHARED_ZLL_TRUTH_VARIABLES

    key = "NOSYS/%s/hist_nd_%s_%s" % (
        SHARED_ZLL_TRUTH_PARENT,
        "_vs_".join(SHARED_ZLL_TRUTH_VARIABLES),
        SHARED_ZLL_TRUTH_PARENT,
    )
    root_file = ROOT.TFile.Open(str(root_path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open SV-mass source {root_path}")
    parent = root_file.Get(key)
    if not parent or not parent.InheritsFrom("THnBase"):
        root_file.Close()
        raise RuntimeError(f"Missing SV-mass source parent {root_path}:{key}")

    interval_index = {name: index + 1 for index, (name, _) in enumerate(INTERVALS)}
    rank = interval_index[cell["physical_parent"]]
    flavour = FLAVOURS.index(cell["flavour"])
    axes = tuple(parent.GetAxis(index) for index in range(parent.GetNdimensions()))
    n_sv = int(axes[0].GetNbins())
    x = [float(axes[0].GetBinCenter(index + 1)) for index in range(n_sv)]
    sumw = [0.0] * n_sv
    sumw2 = [0.0] * n_sv
    coordinates = array("i", [0] * int(parent.GetNdimensions()))
    try:
        for linear in range(int(parent.GetNbins())):
            content = float(parent.GetBinContent(linear, coordinates))
            error2 = float(parent.GetBinError2(linear))
            if not math.isfinite(content) or not math.isfinite(error2) or error2 < 0.0:
                raise RuntimeError(f"Invalid SV-mass cell {linear} in {root_path}")
            values = tuple(float(axis.GetBinCenter(coordinates[index])) for index, axis in enumerate(axes))
            if int(round(values[SHARED_ZLL_AXIS["nominal_rank"]])) != rank:
                continue
            if int(round(values[SHARED_ZLL_AXIS["flavour"]])) != flavour:
                continue
            pt = values[SHARED_ZLL_AXIS["pt"]]
            if not (cell["pt_low"] <= pt < cell["pt_high"]):
                continue
            sv_bin = int(coordinates[SHARED_ZLL_AXIS["sv"]])
            if not 1 <= sv_bin <= n_sv:
                continue
            index = sv_bin - 1
            sumw[index] += content
            sumw2[index] += error2
    finally:
        parent.Delete()
        root_file.Close()

    total = sum(sumw)
    if not math.isfinite(total) or total <= 0.0:
        raise RuntimeError(
            f"Non-positive SV-mass shape denominator for {cell} in {root_path}: {total}"
        )
    return {
        "x": x,
        "sumw": sumw,
        "sumw2": sumw2,
        "total": total,
        "shape": [value / total for value in sumw],
    }


def _plot_selected_sv_mass_shapes(nominal_root: Path, alternative_root: Path, output: Path, shape_path: Path):
    """Plot two selected direct-Zll within-flavour nominal/alternative shapes."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    cells = _selected_shape_cells(shape_path)
    nominal_rows = []
    alternative_rows = []
    figure, axes = plt.subplots(
        len(cells), 2, figsize=(12.0, 4.4 * len(cells)), squeeze=False,
        constrained_layout=True,
    )
    for row_index, cell in enumerate(cells):
        nominal = _sv_mass_shape(nominal_root, cell)
        alternative = _sv_mass_shape(alternative_root, cell)
        x = np.asarray(nominal["x"])
        nominal_shape = np.asarray(nominal["shape"])
        alternative_shape = np.asarray(alternative["shape"])
        ratio = np.divide(
            alternative_shape, nominal_shape,
            out=np.full_like(alternative_shape, np.nan),
            where=nominal_shape != 0.0,
        )
        left, right = axes[row_index]
        left.step(x, nominal_shape, where="mid", color="#1f77b4", label="Sherpa nominal")
        left.step(x, alternative_shape, where="mid", color="#d62728", label="MadGraph alternative")
        left.set_ylabel("unit-area density")
        left.set_title(
            f"GN2v01 PCBT {cell['physical_parent']}, {cell['flavour']}, "
            f"pT {cell['pt_low']}-{cell['pt_high']} GeV"
        )
        left.grid(alpha=0.2)
        if row_index == 0:
            left.legend(frameon=False, fontsize=8)
        right.axhline(1.0, color="black", linewidth=0.9)
        right.step(x, ratio, where="mid", color="#444444")
        right.set_ylabel("alternative / nominal")
        right.set_title("unit-area shape ratio")
        right.grid(alpha=0.2)
        for axis in (left, right):
            axis.set_xlabel("SV mass")

        for sample, shape_data, rows in (
            ("nominal", nominal, nominal_rows),
            ("alternative", alternative, alternative_rows),
        ):
            for index, (center, value, error2) in enumerate(
                zip(shape_data["x"], shape_data["shape"], shape_data["sumw2"])
            ):
                rows.append({
                    **cell,
                    "sample": sample,
                    "sv_mass_bin": index + 1,
                    "sv_mass_center": center,
                    "sumw": shape_data["sumw"][index],
                    "sumw2": error2,
                    "total_sumw": shape_data["total"],
                    "unit_area_value": value,
                })
    figure.suptitle(
        "Selected direct-GN2v01 Zll within-flavour SV-mass shapes\n"
        "unit-area comparison; MadGraph/Sherpa generator stress"
    )
    output.mkdir(parents=True, exist_ok=True)
    figure.savefig(output / "zll_sv_mass_shapes_selected.png", dpi=170)
    figure.savefig(output / "zll_sv_mass_shapes_selected.pdf")
    plt.close(figure)
    _write_csv(output.parent / "zll_sv_mass_shapes_selected.csv", nominal_rows + alternative_rows)


def _decision_table(output: Path):
    """Index the completed standalone region diagnostics without refitting."""
    import statistics

    base = output.parent / "final_region_optimisation"
    rows = []

    def add(study, comparison, metric, value, units, source, interpretation, status="observed"):
        rows.append({
            "study": study, "comparison": comparison, "metric": metric,
            "value": value, "units": units, "source": str(source),
            "interpretation": interpretation, "status": status,
        })

    direct_summary = base.parent / "fit_comparisons/zll/compare_direct_baseline_vs_cvslight/tables/sf_compare_summary.csv"
    if direct_summary.exists():
        data = _read(direct_summary)
        for label in ("Direct_baseline", "Direct_CvsLight"):
            values = [
                float(row["rms_pull"])
                for row in data
                if row["fit_label"] == label and row["flavour"] == "l" and row["wp"] != "65"
            ]
            if values:
                add("direct_zll", label, "RMS light-SF pull over fitted WPs", math.sqrt(sum(v * v for v in values) / len(values)), "pull", direct_summary, "historical/native supporting ladder; fixed PCBT65 excluded")

    flip_summary = base.parent / "fit_comparisons/zll/compare_flip_score_ladder/tables/sf_compare_summary.csv"
    if flip_summary.exists():
        data = _read(flip_summary)
        for label in ("Baseline", "CvsLight", "CvsLight_plus_Raw65"):
            values = [
                float(row["rms_pull"])
                for row in data
                if row["fit_label"] == label and row["flavour"] == "l" and row["wp"] != "65"
            ]
            if values:
                add("flip_zll", label, "RMS light-SF pull over fitted WPs", math.sqrt(sum(v * v for v in values) / len(values)), "pull", flip_summary, "historical/native supporting ladder; not a matched tagger ranking")

    oracle_path = base / "zll_diagnosis.csv"
    if oracle_path.exists():
        data = _read(oracle_path)
        for column, label in (("baseline_pull_fit_only", "baseline"), ("bottom_pull_fit_only", "bottom NF oracle"), ("all_pull_fit_only", "all NF oracle")):
            values = [abs(float(row[column])) for row in data if row.get(column, "") not in ("", "nan")]
            if values:
                add("direct_zll", label, "maximum absolute light-SF pull", max(values), "pull", oracle_path, "oracle localisation only; not a data-applicable model")

    shape_path = base / "zll_template_shape_diagnostics.csv"
    if shape_path.exists():
        data = sorted(_read(shape_path), key=lambda row: float(row["unit_area_shape_chi2"]), reverse=True)
        if data:
            top = data[0]
            add("direct_zll", "within-flavour SV-mass", "largest unit-area weighted chi2", top["unit_area_shape_chi2"], "chi2", shape_path, f"top cell {top['physical_parent']} {top['flavour']} pT {top['pT_low']}-{top['pT_high']}; shape evidence is not by itself a fitted bias diagnosis")

    blep_path = base / "blep_diagnosis.csv"
    if blep_path.exists():
        data = _read(blep_path)
        for column, label in (("baseline_pull_fit_only", "charm prior baseline"), ("oracle_pull_fit_only", "charm truth oracle")):
            values = [abs(float(row[column])) for row in data]
            add("ttbar_blep", label, "maximum absolute SFb/SFc pull", max(values), "pull", blep_path, "oracle localises the charm-composition direction; free charm is not the oracle")
        rho = max(abs(float(row["baseline_rho_SF_Norm_bLep_c"])) for row in data)
        add("ttbar_blep", "charm direction", "maximum |rho(SF, Norm_bLep_c)|", rho, "correlation", blep_path, "substantial physical SF/charm-NF degeneracy")

    w_path = base / "wprobe_diagnosis.csv"
    if w_path.exists():
        data = _read(w_path)
        delta_sigma = max(float(row["delta_sigma_no_raw_minus_baseline"]) for row in data)
        add("ttbar_w", "raw-W off minus baseline", "largest SFc uncertainty increase", delta_sigma, "absolute SF uncertainty", w_path, "raw-W controls carry composition information; largest effect is a low-stat PCBT65 cell")
        for key, label in (("delta_abs_rho_one_charm", "one-charm"), ("delta_abs_rho_lb", "lb"), ("delta_abs_rho_bl", "bl")):
            value = max(abs(float(row[key])) for row in data)
            add("ttbar_w", "raw-W ablation", f"largest change in |rho(SFc,{label})|", value, "correlation", w_path, "raw-W controls are not redundant with the W composition factors")

    child_path = output / "zll_c_vs_light_child_response.csv"
    if child_path.exists():
        data = _read(child_path)
        grouped = {}
        for row in data:
            key = (row["generator_sample"], row["physical_tagger"], row["physical_parent"], row["flavour"], row["pt_low"], row["pt_high"])
            grouped.setdefault(key, {})[row["child"]] = float(row["fraction"])
        shifts = []
        for key, states in grouped.items():
            if set(states) == {"low", "high", "invalid"}:
                nominal = key[0] == "nominal"
                if nominal:
                    continue
                nominal_key = ("nominal",) + key[1:]
                if nominal_key in grouped:
                    for child in ("low", "high", "invalid"):
                        shifts.append(abs(states[child] - grouped[nominal_key][child]))
        if shifts:
            add("direct_zll", "CvsLight children", "largest absolute nominal-to-alternative child-fraction shift", max(shifts), "fraction", child_path, "physical parent SF remains common; child redistribution is a conditional-shape/migration effect")

    decision_path = output / "region_improvement_decisions.csv"
    _write_csv(decision_path, rows)
    return rows


def _write_summary(output: Path, contract, decisions):
    def values(study, metric):
        return [row["value"] for row in decisions if row["study"] == study and row["metric"] == metric]

    max_residual = contract["anti_sf_max_absolute_residual"]
    text = f"""# Standalone truth-SF and region study

This report uses the existing common-grid 288-point truth-reference table and
the repaired Zll rich parents.  No new fit was run in this study.

## Truth reference

The reference is the alternative/nominal ratio of exclusive physical-PCBT
efficiencies, with the denominator formed from the complete six-interval
partition of the same selected probe population, truth flavour and pT bin.
The Zll and ttbar tables use the canonical fit-mixture source scope: the
primary nominal/alternative source plus nominal backgrounds attached to the
physical SF samples.  Zll uses MadGraph/Sherpa; ttbar uses Herwig/nominal.
The direct 100-90 interval is the derived AntiSF interval.  Its direct
alternative/nominal ratio agrees with the unitary AntiSF construction in all
24 Zll tagger/flavour/common-pT checks; the maximum residual is
{max_residual:.3e}.

## Tagger and process comparisons

Zll GN2v01 and GN2Flip use the same selected Zll source pair and are therefore
the meaningful same-process tagger comparison.  Their direct/Flip transfer
central values are reported without a formal compatibility significance,
because matched shared-jet covariance is not retained by the aggregate truth
products.  The migration matrices use the shared primary Z+jets truth parent,
with rows=direct GN2v01 intervals and columns=GN2Flip intervals.

The ttbar bLep and W tables use the same Herwig/nominal variation but remain
different probe populations.  Zll-versus-ttbar ratios are a mixed-generator
stress comparison (MadGraph/Sherpa versus Herwig/nominal), not an intrinsic
process-dependence measurement.  No matched cross-process variation is
available in the inspected current inputs.

## Region response

The repaired direct-GN2v01 CvsLight ladder remains the best-supported
standalone composition improvement in the existing matched evidence.  The
conditional-response tables show generator-dependent low/high/invalid child
fractions while preserving the physical parent SF definition.  The existing
within-flavour SV-mass table contains sizeable high-statistics shape
differences in selected cells, so a physical SF or inclusive NF alone cannot
be assumed to absorb every residual.

For bLep, the existing charm-NF oracle materially reduces the worst SFb/SFc
pull while the baseline SF remains correlated with the bLep charm NF; simply
freeing that NF is not established as an improvement.  For the W probe, the
raw-W controls materially stabilise the low-stat charm direction and should be
retained.  The existing exact1c-vs-ll comparison is not a compelling reason to
add another W score category on its headline closure metrics.

## Standalone decision

Retain repaired direct GN2v01 Zll as the baseline physical calibration,
including the selected CvsLight parent subdivisions and treating raw65 as a
diagnostic/control rather than a required production split.  Treat physical
GN2Flip as a separate calibration/control until the missing shared-jet
covariance and the unmatched native/common finalist differences are resolved.
GN2Flip should not be assigned the direct physical SF by assumption.  A
specific auxiliary-Flip fit is not justified by central transfer values alone;
the next useful step is a matched, covariance-capable targeted comparison if
the source products can provide it without new production.
"""
    (output / "standalone_region_summary.md").write_text(text)


def _plot_migration(rows, output: Path, sample_label: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    output.mkdir(parents=True, exist_ok=True)
    for flavour in FLAVOURS:
        figure, axes = plt.subplots(
            2, 2, figsize=(10.5, 9.0), sharex=True, sharey=True,
            constrained_layout=True,
        )
        selected = [row for row in rows if row["flavour"] == flavour]
        for axis, pt_bin in zip(axes.flat, COMMON_PT):
            matrix = np.full((6, 6), np.nan)
            for row in selected:
                if (int(row["pt_low"]), int(row["pt_high"])) == pt_bin:
                    matrix[int(row["direct_rank"]) - 1, int(row["flip_rank"]) - 1] = float(row["row_fraction"])
            image = axis.imshow(matrix, origin="upper", vmin=0.0, vmax=1.0, cmap="viridis", aspect="auto")
            axis.set_title(f"pT {pt_bin[0]}-{pt_bin[1]} GeV")
            axis.set_xticks(range(6), [item[0] for item in INTERVALS], rotation=35, ha="right")
            axis.set_yticks(range(6), [item[0] for item in INTERVALS])
            for i in range(6):
                for j in range(6):
                    value = matrix[i, j]
                    if math.isfinite(value) and value >= 0.005:
                        axis.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=7, color="white")
        axes[0, 0].set_ylabel("GN2v01 physical interval")
        axes[1, 0].set_ylabel("GN2v01 physical interval")
        axes[1, 0].set_xlabel("GN2Flip physical interval")
        axes[1, 1].set_xlabel("GN2Flip physical interval")
        figure.colorbar(image, ax=axes.ravel().tolist(), label="P(GN2Flip interval | GN2v01 interval)")
        figure.suptitle(
            f"Zll physical rank migration: {flavour}, {sample_label}\n"
            "rows are direct GN2v01 intervals; columns are GN2Flip intervals"
        )
        figure.savefig(output / f"rank_migration_{sample_label}_{flavour}.png", dpi=170)
        figure.savefig(output / f"rank_migration_{sample_label}_{flavour}.pdf")
        plt.close(figure)


def build(args):
    points_path = args.tagger_output / "tagger_process_sf_points.csv"
    rows = _read(points_path)
    if len(rows) != 288:
        raise RuntimeError(f"Expected 288 existing common-grid points, found {len(rows)} in {points_path}")
    for row in rows:
        for key in ("nominal_pass_sumw", "nominal_fail_sumw", "alternative_pass_sumw", "alternative_fail_sumw", "truth_sf"):
            _float(row, key)
    checks = _anti_sf_validation(rows)
    settings = {
        "zll_direct": args.zll_direct,
        "zll_flip": args.zll_flip,
        "ttbar": args.ttbar,
        "nominal_zll_root": args.zll_nominal_root,
        "alternative_zll_root": args.zll_alternative_root,
        "ttbar_nominal_root": args.ttbar_nominal_root,
        "ttbar_alternative_root": args.ttbar_alternative_root,
    }
    contract = _write_contract(args.output, rows, checks, settings)
    representative = _representative_truth_checks(
        rows,
        {"GN2v01": args.zll_direct, "GN2Flip": args.zll_flip, "ttbar": args.ttbar},
    )
    _write_csv(args.output / "representative_truth_checks.csv", representative)

    migration_output = args.output / "plots"
    migration_tables = []
    for sample_label, root_path in (("nominal", args.zll_nominal_root), ("alternative", args.zll_alternative_root)):
        migration = _migration_rows(root_path)
        for row in migration:
            row["generator_sample"] = sample_label
            row["source_root"] = str(root_path)
        migration_tables.extend(migration)
        _plot_migration(migration, migration_output, sample_label)
    _write_csv(args.output / "zll_rank_migration.csv", migration_tables)
    (args.output / "zll_rank_migration.json").write_text(json.dumps({
        "source_scope": "primary Z+jets source only",
        "nominal": str(args.zll_nominal_root),
        "alternative": str(args.zll_alternative_root),
        "orientation": "rows=GN2v01 physical interval, columns=GN2Flip physical interval",
        "rows": len(migration_tables),
        "covariance": "rank migration is a central weighted response diagnostic; it does not provide a direct/Flip SF covariance",
        "normalisation": "row fractions are conditional on both physical ranks being in the six canonical intervals; excluded under/overflow rank weight is retained in the table",
    }, indent=2) + "\n")

    for score, threshold in (("c_vs_light", 0.90), ("raw_gn2", 3.5)):
        score_tables = []
        for sample_label, root_path in (("nominal", args.zll_nominal_root), ("alternative", args.zll_alternative_root)):
            score_rows = _score_child_rows(root_path, score=score, threshold=threshold)
            for row in score_rows:
                row["generator_sample"] = sample_label
                row["source_root"] = str(root_path)
            score_tables.extend(score_rows)
        _write_csv(args.output / f"zll_{score}_child_response.csv", score_tables)
        _plot_child_fractions(score_tables, migration_output, score=score)

    decisions = _decision_table(args.output)
    _write_summary(args.output, contract, decisions)

    (args.output / "truth_reference_validation.json").write_text(json.dumps({
        "point_rows": len(rows),
        "antisf_checks": len(checks),
        "antisf_max_absolute_residual": contract["anti_sf_max_absolute_residual"],
        "representative_truth_checks": len(representative),
        "rank_migration_rows": len(migration_tables),
        "cvslight_child_response_rows": len(_read(args.output / "zll_c_vs_light_child_response.csv")),
        "raw_gn2_child_response_rows": len(_read(args.output / "zll_raw_gn2_child_response.csv")),
        "status": "pass",
    }, indent=2) + "\n")
    print(json.dumps({
        "points": len(rows),
        "anti_sf_checks": len(checks),
        "max_anti_sf_residual": contract["anti_sf_max_absolute_residual"],
        "migration_rows": len(migration_tables),
        "output": str(args.output),
    }, indent=2))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tagger-output", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--zll-direct", type=Path, required=True)
    parser.add_argument("--zll-flip", type=Path, required=True)
    parser.add_argument("--ttbar", type=Path, required=True)
    parser.add_argument("--zll-nominal-root", type=Path, required=True)
    parser.add_argument("--zll-alternative-root", type=Path, required=True)
    parser.add_argument("--ttbar-nominal-root", type=Path, required=True)
    parser.add_argument("--ttbar-alternative-root", type=Path, required=True)
    args = parser.parse_args(argv)
    build(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
