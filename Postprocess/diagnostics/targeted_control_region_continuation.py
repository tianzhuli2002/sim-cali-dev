"""Recover and compare the bounded standalone ttbar control-region study.

This is deliberately a small continuation diagnostic.  It reads the three
completed fit results, the maintained truth/NF tables, and the compact truth
parents already used by the interrupted study.  It does not define a new
truth reference or reopen the fit-generation workflow.
"""

from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(REPO / "Postprocess") not in sys.path:
    sys.path.insert(0, str(REPO / "Postprocess"))
if str(REPO / "Fit" / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "Fit" / "src"))

OUT = REPO / "Postprocess/diagnostics_output/fullstat_run3/targeted_control_region_study/continuation"
BLEP_INPUTS = OUT.parent / "inputs/blep_partition/all"

BASE_ROOT = REPO / (
    "Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/ttbar/"
    "blep_cvsb90_w_exact1cll100x90/SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_"
    "blep_cvsb90_w_exact1cll100x90/Fits/"
    "SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_blep_cvsb90_w_exact1cll100x90.root"
)
FIT_ROOTS = {
    "baseline": BASE_ROOT,
    "wanti90_plus_complement": REPO / (
        "Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/ttbar/"
        "blep_wanti90_plus_complement_cvsb90/SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_"
        "blep_wanti90_partition_cvsb90/Fits/"
        "SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_blep_wanti90_partition_cvsb90.root"
    ),
    "raw_gn2_four_parents": REPO / (
        "Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/ttbar/"
        "raw_gn2_four_parents/SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_rawgn2_four_parents/"
        "Fits/SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_rawgn2_four_parents.root"
    ),
    "exact1c_two_ordered_parents": REPO / (
        "Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/ttbar/"
        "exact1c_two_ordered_parents/SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_"
        "exact1c_two_ordered_parents/Fits/"
        "SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_exact1c_two_ordered_parents.root"
    ),
}
SETTINGS = {
    "baseline": REPO / "Fit/settings/fullstat_run3/ttbar_base_plus_raw_gn2_factorised_one_charm_plus_blep_cvsb_90to85_t0p70_plus_w_exact1c_vs_ll_100x90_t0p625.ini",
    "wanti90_plus_complement": REPO / "Fit/settings/fullstat_run3/ttbar_blep_wanti90_plus_complement_cvsb90.ini",
    "raw_gn2_four_parents": REPO / "Fit/settings/fullstat_run3/ttbar_raw_gn2_65x100_100x65_65x90_90x65.ini",
    "exact1c_two_ordered_parents": REPO / "Fit/settings/fullstat_run3/ttbar_exact1c_100x90_90x100.ini",
}

NF_TRUTH = {
    "baseline": REPO / (
        "Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/ttbar/"
        "blep_cvsb90_w_exact1cll100x90/SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_"
        "blep_cvsb90_w_exact1cll100x90/NFTruthPlots/tables/normfactor_truth_points.csv"
    ),
    "wanti90_plus_complement": REPO / (
        "Postprocess/diagnostics_output/fullstat_run3/targeted_control_region_study/"
        "nf_truth/wanti_comp/tables/normfactor_truth_points.csv"
    ),
    "raw_gn2_four_parents": REPO / (
        "Postprocess/diagnostics_output/fullstat_run3/targeted_control_region_study/"
        "nf_truth/raw4/tables/normfactor_truth_points.csv"
    ),
    "exact1c_two_ordered_parents": REPO / (
        "Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/ttbar/"
        "blep_cvsb90_w_exact1cll100x90/SIM_CAL_GN2v01_PCBT_HyPER_fullstat_run3_"
        "blep_cvsb90_w_exact1cll100x90/NFTruthPlots/tables/normfactor_truth_points.csv"
    ),
}

RAW_ROWS = REPO / "Postprocess/diagnostics_output/fullstat_run3/ttbar_raw_gn2_yields.csv"
D1C_ROWS = REPO / "Postprocess/diagnostics_output/fullstat_run3/ttbar_d1c_threshold_cells.csv"
BLEP_CLOSURE = OUT.parent / "continuation/blep_diagnostics/blep_selection_closure.csv"

PARAMETERS = (
    "Norm_bLep_b_20_140", "Norm_bLep_b_140_400",
    "Norm_bLep_c_20_140", "Norm_bLep_c_140_400",
    "Norm_bLep_l_20_40", "Norm_bLep_l_40_60",
    "Norm_bLep_l_60_140", "Norm_bLep_l_140_400",
    "Ratio_W_1c_c20_40", "Ratio_W_1c_c40_140", "Ratio_W_1c_c140_400",
    "Norm_W_lb_20_40_20_40", "Norm_W_bl_20_40_20_40",
    "SFb_pcbt65_20_40", "SFc_pcbt65_20_40",
    "SFc_pcbt85_20_40", "SFc_pcbt90_20_40",
)
CORRELATION_PARTNERS = {
    "Norm_bLep_b_20_140": ("Norm_bLep_c_20_140", "SFb_pcbt65_20_40"),
    "Norm_bLep_c_20_140": ("Norm_bLep_b_20_140", "SFb_pcbt65_20_40"),
    "SFb_pcbt65_20_40": ("Norm_bLep_b_20_140", "Norm_bLep_c_20_140"),
    "SFc_pcbt85_20_40": ("Ratio_W_1c_c20_40", "Norm_bLep_c_20_140"),
    "SFc_pcbt90_20_40": ("Ratio_W_1c_c40_140", "Norm_bLep_c_20_140"),
    "Ratio_W_1c_c20_40": ("SFc_pcbt85_20_40", "SFc_pcbt65_20_40"),
    "Ratio_W_1c_c40_140": ("SFc_pcbt90_20_40", "SFc_pcbt65_20_40"),
}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def number(value: str | None, default: float | None = None) -> float | None:
    if value in (None, "", "None"):
        return default
    return float(value)


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    fields = list(rows[0])
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def fit_snapshot(path: Path) -> dict:
    import ROOT

    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open fit result {path}")
    result = source.Get("RooEvaluatorWrapper")
    if not result:
        source.Close()
        raise RuntimeError(f"Missing RooEvaluatorWrapper in {path}")
    final = result.floatParsFinal()
    parameters = {}
    for index in range(int(final.getSize())):
        item = final.at(index)
        parameters[str(item.GetName())] = (float(item.getVal()), float(item.getError()))
    snapshot = {
        "fit_status": int(result.status()),
        "covQual": int(result.covQual()),
        "EDM": float(result.edm()),
        "invalid_NLL": int(result.numInvalidNLL()),
        "floating_parameters": int(final.getSize()),
        "constant_parameters": int(result.constPars().getSize()),
        "parameters": parameters,
        "result": result,
        "source": source,
    }
    return snapshot


def truth_maps() -> tuple[dict[str, dict], dict[str, dict]]:
    sf_rows = read_csv(REPO / "Postprocess/diagnostics_output/fullstat_run3/targeted_standalone_improvements/joint_sf_nf_closure.csv")
    sf = {
        row["parameter"]: row
        for row in sf_rows
        if row.get("candidate") == "ttbar_exact_cvsb_exact1c"
        and row.get("parameter_kind") == "SF"
    }
    nf = {}
    for candidate, path in NF_TRUTH.items():
        if path is None:
            continue
        nf[candidate] = {row["name"]: row for row in read_csv(path)}
    return sf, nf


def correlation(result, parameter: str) -> tuple[str, float | None]:
    partners = CORRELATION_PARTNERS.get(parameter, ())
    if parameter.startswith(("Norm_W_lb_", "Norm_W_bl_", "Ratio_W_1c_")):
        final = result.floatParsFinal()
        partners = tuple(
            str(final.at(index).GetName())
            for index in range(int(final.getSize()))
            if str(final.at(index).GetName()).startswith("SFc_")
        )
    best_name = ""
    best_value = None
    for partner in partners:
        try:
            value = float(result.correlation(parameter, partner))
        except Exception:
            continue
        if best_value is None or abs(value) > abs(best_value):
            best_name, best_value = partner, value
    return best_name, best_value


def parameter_comparison() -> list[dict]:
    sf_truth, nf_truth = truth_maps()
    snapshots = {name: fit_snapshot(path) for name, path in FIT_ROOTS.items()}
    baseline = snapshots["baseline"]
    rows = []
    for candidate, snapshot in snapshots.items():
        for parameter in PARAMETERS:
            if parameter not in baseline["parameters"] and parameter not in snapshot["parameters"]:
                continue
            bval, berr = baseline["parameters"].get(parameter, (None, None))
            cval, cerr = snapshot["parameters"].get(parameter, (None, None))
            if cval is None:
                continue
            truth_row = sf_truth.get(parameter)
            truth = truth_row and number(truth_row.get("truth_reference"))
            truth_error = truth_row and number(truth_row.get("truth_reference_uncertainty"))
            if parameter not in sf_truth:
                truth_row = nf_truth.get(candidate, {}).get(parameter)
                if truth_row is None:
                    truth_row = nf_truth.get("baseline", {}).get(parameter)
                truth = truth_row and number(truth_row.get("truth_value"))
                truth_error = truth_row and number(truth_row.get("truth_uncertainty"))
            partner, base_rho = correlation(baseline["result"], parameter)
            _, cand_rho = correlation(snapshot["result"], parameter)
            rows.append({
                "candidate": candidate,
                "matched_baseline": "baseline",
                "parameter": parameter,
                "parameter_type": "SF" if parameter.startswith("SF") else "NF",
                "baseline_value": bval,
                "baseline_uncertainty": berr,
                "candidate_value": cval,
                "candidate_uncertainty": cerr,
                "truth_reference": truth,
                "truth_reference_uncertainty": truth_error,
                "baseline_minus_truth": None if bval is None or truth is None else bval - truth,
                "candidate_minus_truth": None if truth is None else cval - truth,
                "baseline_relevant_partner": partner,
                "baseline_relevant_rho": base_rho,
                "candidate_relevant_rho": cand_rho,
                "fit_status": snapshot["fit_status"],
                "covQual": snapshot["covQual"],
                "EDM": snapshot["EDM"],
                "invalid_NLL": snapshot["invalid_NLL"],
                "closure_class": "fitted",
            })
    for snapshot in snapshots.values():
        snapshot["source"].Close()
    return rows


def sparse_yields(path: Path, *, truth: bool, selection: str) -> dict[tuple[str, str], list[float]]:
    from diagnostics.blep_score_diagnostics import iter_cells
    from diagnostics.schemas import BLEP_GN2_RAW_TRUTH, BLEP_GN2_RAW_RECO

    schema = BLEP_GN2_RAW_TRUTH if truth else BLEP_GN2_RAW_RECO
    pt_axis = schema.axis_index("pt")
    status_axis = schema.axis_index("status")
    flavour_axis = schema.axis_index("truth_flavour") if truth else None
    pt_bins = ((20, 40), (40, 60), (60, 140), (140, 400))
    totals = defaultdict(lambda: [0.0, 0.0])
    for values, weight, variance in iter_cells(path, "pc", truth=truth, selection=selection):
        if round(values[status_axis]) != 0:
            continue
        pt = min(pt_bins, key=lambda interval: abs(values[pt_axis] - sum(interval) / 2.0))
        flavour = "all" if not truth else ({2: "b", 1: "c", 0: "light"}.get(round(values[flavour_axis]), "other"))
        totals[(f"{pt[0]}-{pt[1]}", flavour)][0] += weight
        totals[(f"{pt[0]}-{pt[1]}", flavour)][1] += variance
    return totals


def append_blep_control(rows: list[dict]) -> dict:
    source_paths = {
        "nominal": BLEP_INPUTS / "ttbar_nonallhad_run3.root",
        "alternative": BLEP_INPUTS / "ttbar_nonallhad_Herwig_run3.root",
    }
    aggregate = {}
    for sample, path in source_paths.items():
        signal = sparse_yields(path, truth=True, selection="WAnti90")
        complement = sparse_yields(path, truth=True, selection="WAnti90Complement")
        aggregate[sample] = (signal, complement)
        for selection, data in (("WAnti90", signal), ("WAnti90Complement", complement)):
            for (pt, flavour), (sumw, sumw2) in sorted(data.items()):
                rows.append({
                    "intervention": "wanti90_complement",
                    "parent_or_selection": "Base valid",
                    "child": selection,
                    "sample": sample,
                    "pt": pt,
                    "category": flavour,
                    "sumw": sumw,
                    "sumw2": sumw2,
                    "effective_entries": sumw * sumw / sumw2 if sumw2 > 0 else "",
                    "fraction": "",
                    "transfer_double_ratio": "",
                    "target_parameter": "Norm_bLep_c / Norm_bLep_b",
                })
        for pt in ("20-40", "40-60", "60-140", "140-400"):
            for flavour in ("b", "c", "light"):
                s = signal.get((pt, flavour), (0.0, 0.0))[0]
                a = complement.get((pt, flavour), (0.0, 0.0))[0]
                total_s = sum(signal.get((pt, item), (0.0, 0.0))[0] for item in ("b", "c", "light"))
                total_a = sum(complement.get((pt, item), (0.0, 0.0))[0] for item in ("b", "c", "light"))
                for selection, value, total in (("WAnti90", s, total_s), ("WAnti90Complement", a, total_a)):
                    for item in rows:
                        if (item["intervention"], item["sample"], item["child"], item["pt"], item["category"]) == ("wanti90_complement", sample, selection, pt, flavour):
                            item["fraction"] = value / total if total else ""

    # The double ratio compares generator response between the two exclusive
    # categories; it must not be replaced by an enrichment ratio within one
    # generator.  Store it on the complement row for each flavour/pT cell.
    nominal_signal, nominal_complement = aggregate["nominal"]
    alternative_signal, alternative_complement = aggregate["alternative"]
    for pt in ("20-40", "40-60", "60-140", "140-400"):
        for flavour in ("b", "c", "light"):
            ns = nominal_signal.get((pt, flavour), (0.0, 0.0))[0]
            nc = nominal_complement.get((pt, flavour), (0.0, 0.0))[0]
            ass = alternative_signal.get((pt, flavour), (0.0, 0.0))[0]
            ac = alternative_complement.get((pt, flavour), (0.0, 0.0))[0]
            transfer = ""
            if ns and nc and ass and ac:
                transfer = (ac / ass) / (nc / ns)
            for item in rows:
                if (item["intervention"], item["sample"], item["child"], item["pt"], item["category"]) == ("wanti90_complement", "alternative", "WAnti90Complement", pt, flavour):
                    item["transfer_double_ratio"] = transfer
    closure = read_csv(BLEP_CLOSURE)
    for row in closure:
        rows.append({
            "intervention": "wanti90_complement",
            "parent_or_selection": "Base valid",
            "child": "partition_validation",
            "sample": row["sample"],
            "pt": "all",
            "category": "sumw/sumw2 residual",
            "sumw": row["residual_sumw"],
            "sumw2": row["residual_sumw2"],
            "effective_entries": "",
            "fraction": "",
            "transfer_double_ratio": "",
            "target_parameter": "Base = WAnti90 + complement",
        })
    return aggregate


def read_weighted_rows(path: Path) -> list[dict]:
    return [{key: value for key, value in row.items()} for row in read_csv(path)]


def append_grouped_rows(rows: list[dict], source_rows: list[dict], intervention: str, parent_key: str, threshold: str, group_fn, target: str) -> None:
    grouped = defaultdict(lambda: [0.0, 0.0])
    for item in source_rows:
        if item.get("sample") not in ("nominal", "alternative") or item.get(parent_key) not in threshold:
            continue
        group = group_fn(item)
        key = (item["sample"], item[parent_key], item.get("category", ""), group, item.get("w1_pt", ""), item.get("w2_pt", ""))
        grouped[key][0] += number(item.get("sumw"), 0.0) or 0.0
        grouped[key][1] += number(item.get("sumw2"), 0.0) or 0.0
    totals = defaultdict(float)
    for (sample, parent, category, group, w1, w2), (sumw, sumw2) in grouped.items():
        totals[(sample, parent, category, w1, w2)] += sumw
    for (sample, parent, category, group, w1, w2), (sumw, sumw2) in sorted(grouped.items()):
        total = totals[(sample, parent, category, w1, w2)]
        rows.append({
            "intervention": intervention,
            "parent_or_selection": parent,
            "child": category,
            "sample": sample,
            "pt": f"{w1}/{w2}",
            "category": group,
            "sumw": sumw,
            "sumw2": sumw2,
            "effective_entries": sumw * sumw / sumw2 if sumw2 > 0 else "",
            "fraction": sumw / total if total else "",
            "transfer_double_ratio": "",
            "target_parameter": target,
        })


def append_raw_and_exact(rows: list[dict]) -> None:
    raw = read_weighted_rows(RAW_ROWS)
    append_grouped_rows(
        rows, raw, "raw_gn2_added_parents", "parent_pair", {"65x90", "90x65"},
        lambda item: item["flavour_pair"], "Norm_W_lb / Norm_W_bl",
    )
    append_grouped_rows(
        rows, raw, "raw_gn2_added_parents", "parent_pair", {"65x90", "90x65"},
        lambda item: (
            "bottom-containing" if "b" in item["flavour_pair"]
            else "charm-containing-no-bottom" if item["flavour_pair"] in {"bc", "cb", "cc", "cl", "lc"}
            else "ll" if item["flavour_pair"] == "ll" else "other"
        ), "Norm_W_lb / Norm_W_bl",
    )
    d1c = [row for row in read_weighted_rows(D1C_ROWS) if row.get("threshold") == "0.625"]
    append_grouped_rows(
        rows, d1c, "exact1c_added_parent", "parent_pair", {"100x90", "90x100"},
        lambda item: "one_charm" if item["flavour_group"] in {"bc", "cb", "cl", "lc"} else item["flavour_group"],
        "Ratio_W_1c",
    )


def validate_partitions(rows: list[dict]) -> list[dict]:
    from diagnostics.blep_score_diagnostics import iter_cells
    from diagnostics.schemas import BLEP_GN2_SCORE_RECO

    result = []
    for path in sorted(BLEP_INPUTS.glob("*.root")):
        totals = {}
        for selection in ("Base", "WAnti90", "WAnti90Complement"):
            sumw = sumw2 = 0.0
            for _, weight, variance in iter_cells(path, "pc", truth=False, selection=selection):
                sumw += weight
                sumw2 += variance
            totals[selection] = (sumw, sumw2)
        residual_w = totals["Base"][0] - totals["WAnti90"][0] - totals["WAnti90Complement"][0]
        residual_w2 = totals["Base"][1] - totals["WAnti90"][1] - totals["WAnti90Complement"][1]
        result.append({
            "source": path.name,
            "base_sumw": totals["Base"][0],
            "wanti90_sumw": totals["WAnti90"][0],
            "complement_sumw": totals["WAnti90Complement"][0],
            "residual_sumw": residual_w,
            "base_sumw2": totals["Base"][1],
            "wanti90_sumw2": totals["WAnti90"][1],
            "complement_sumw2": totals["WAnti90Complement"][1],
            "residual_sumw2": residual_w2,
            "pass": abs(residual_w) < 1.0e-6 and abs(residual_w2) < 1.0e-6,
        })
    return result


def make_plots(control_rows: list[dict], comparison_rows: list[dict], plot_dir: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    plot_dir.mkdir(parents=True, exist_ok=True)

    def save(fig, name: str) -> None:
        fig.tight_layout()
        fig.savefig(plot_dir / f"{name}.png", dpi=150)
        fig.savefig(plot_dir / f"{name}.pdf")
        plt.close(fig)

    # WAnti90/complement flavour fractions.
    groups = defaultdict(float)
    for row in control_rows:
        if row["intervention"] != "wanti90_complement" or row["category"] not in ("b", "c", "light"):
            continue
        groups[(row["sample"], row["child"], row["category"])] += float(row["sumw"])
    labels = [(sample, child) for sample in ("nominal", "alternative") for child in ("WAnti90", "WAnti90Complement")]
    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    bottom = np.zeros(len(labels))
    colours = {"b": "#2166ac", "c": "#f4a582", "light": "#4dac26"}
    for flavour in ("b", "c", "light"):
        values = []
        for sample, child in labels:
            total = sum(groups[(sample, child, item)] for item in ("b", "c", "light"))
            values.append(groups[(sample, child, flavour)] / total if total else 0.0)
        ax.bar(x, values, bottom=bottom, label=flavour, color=colours[flavour])
        bottom += np.asarray(values)
    ax.set_xticks(x, [f"{sample}\n{child}" for sample, child in labels])
    ax.set_ylim(0, 1)
    ax.set_ylabel("truth-flavour fraction")
    ax.set_title("Electron bLep: exclusive WAnti90 partition")
    ax.legend(ncol=3)
    save(fig, "wanti90_complement_composition")

    # Added raw parents: bottom-containing, charm-without-bottom, ll, other.
    # Keep the sample encoding (hatch) separate from the pair-flavour colours
    # so the legend describes both dimensions correctly.
    from matplotlib.patches import Patch

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)
    raw_groups = ("bottom-containing", "charm-containing-no-bottom", "ll", "other")
    raw_colours = ("#2166ac", "#fdae61", "#4dac26", "#bdbdbd")
    for axis, parent in zip(axes, ("65x90", "90x65")):
        for sample_index, sample in enumerate(("nominal", "alternative")):
            bottom = np.zeros(2)
            offset = np.arange(2) + (sample_index - 0.5) * 0.34
            for group, colour in zip(raw_groups, raw_colours):
                values = []
                for category in ("low", "high"):
                    subset = [r for r in control_rows if r["intervention"] == "raw_gn2_added_parents" and r["parent_or_selection"] == parent and r["sample"] == sample and r["child"] == category and r["category"] in raw_groups]
                    total = sum(float(r["sumw"]) for r in subset)
                    value = sum(float(r["sumw"]) for r in subset if r["category"] == group)
                    values.append(value / total if total else 0.0)
                axis.bar(
                    offset,
                    values,
                    width=0.30,
                    bottom=bottom,
                    color=colour,
                    edgecolor="black",
                    linewidth=0.25,
                    hatch="" if sample == "nominal" else "//",
                )
                bottom += np.asarray(values)
        axis.set_xticks((0, 1), ("GN2lt6", "GN2ge6"))
        axis.set_title(parent)
        axis.set_ylim(0, 1)
    axes[0].set_ylabel("pair-flavour fraction")
    group_handles = [Patch(facecolor=colour, edgecolor="black", label=group.replace("-", " ")) for group, colour in zip(raw_groups, raw_colours)]
    sample_handles = [
        Patch(facecolor="white", edgecolor="black", hatch=hatch, label=sample)
        for sample, hatch in (("nominal", ""), ("alternative", "//"))
    ]
    axes[1].legend(handles=group_handles + sample_handles, fontsize=8, ncol=2)
    fig.suptitle("New PCBT65-side raw-GN2 parents")
    save(fig, "raw_gn2_added_parents")

    # Exact1c ordered-parent composition.
    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    labels = []
    for parent in ("100x90", "90x100"):
        for category in ("low", "high"):
            labels.append(f"{parent}\n{category}")
    x = np.arange(len(labels))
    for sample_index, sample in enumerate(("nominal", "alternative")):
        one = []
        ll = []
        for parent in ("100x90", "90x100"):
            for category in ("low", "high"):
                subset = [r for r in control_rows if r["intervention"] == "exact1c_added_parent" and r["parent_or_selection"] == parent and r["child"] == category and r["sample"] == sample]
                total = sum(float(r["sumw"]) for r in subset)
                one.append(sum(float(r["sumw"]) for r in subset if r["category"] == "one_charm") / total if total else 0.0)
                ll.append(sum(float(r["sumw"]) for r in subset if r["category"] == "ll") / total if total else 0.0)
        offset = x + (sample_index - 0.5) * 0.34
        ax.bar(offset - 0.08, one, width=0.16, label=f"{sample} one charm", color="#fdae61")
        ax.bar(offset + 0.08, ll, width=0.16, label=f"{sample} light-light", color="#4dac26")
    ax.set_xticks(x, labels)
    ax.set_ylim(0, 1)
    ax.set_ylabel("pair-flavour fraction")
    ax.set_title("Exact1c-vs-ll score children in ordered W parents")
    ax.legend()
    save(fig, "exact1c_ordered_parent_composition")

    # One compact parameter comparison per intervention.
    target_sets = {
        "wanti90_plus_complement": ["Norm_bLep_b_20_140", "Norm_bLep_c_20_140", "SFb_pcbt65_20_40", "SFc_pcbt65_20_40"],
        "raw_gn2_four_parents": ["Norm_W_lb_20_40_20_40", "Norm_W_bl_20_40_20_40", "SFc_pcbt65_20_40"],
        "exact1c_two_ordered_parents": ["Ratio_W_1c_c20_40", "Ratio_W_1c_c40_140", "SFc_pcbt65_20_40"],
    }
    for candidate, names in target_sets.items():
        subset = [r for r in comparison_rows if r["candidate"] == candidate and r["parameter"] in names]
        fig, ax = plt.subplots(figsize=(9, 4.8))
        x = np.arange(len(subset))
        ax.errorbar(x - 0.13, [float(r["baseline_value"]) for r in subset], yerr=[float(r["baseline_uncertainty"]) for r in subset], fmt="o", label="baseline")
        ax.errorbar(x + 0.13, [float(r["candidate_value"]) for r in subset], yerr=[float(r["candidate_uncertainty"]) for r in subset], fmt="s", label="candidate")
        for index, row in enumerate(subset):
            if row["truth_reference"] not in (None, ""):
                ax.plot([index - 0.25, index + 0.25], [float(row["truth_reference"])] * 2, "k--", linewidth=1)
        ax.set_xticks(x, [r["parameter"] for r in subset], rotation=35, ha="right")
        ax.set_ylabel("fit parameter")
        ax.set_title(candidate)
        ax.legend()
        save(fig, f"{candidate}_fit_comparison")


def write_report(out: Path, recovery: list[dict], comparison: list[dict], partition: list[dict], control: list[dict]) -> None:
    by = {(row["candidate"], row["parameter"]): row for row in comparison}
    def fmt(candidate, parameter, field):
        value = by[(candidate, parameter)].get(field)
        return "n/a" if value in (None, "") else f"{float(value):.6g}"

    valid = sum(bool(row["pass"]) for row in partition)
    residual = max((abs(float(row["residual_sumw"])) for row in partition), default=0.0)
    text = f"""# Standalone ttbar control-region continuation

This report uses the completed standalone fits and the maintained compact
truth parents.  No combined fit or broad optimisation was run.

## Recovery

| candidate | status | covQual | EDM | invalid NLL | floating parameters |
|---|---:|---:|---:|---:|---:|
"""
    for row in recovery:
        text += f"| {row['candidate']} | {row['fit_status']} | {row['covQual']} | {row['EDM']:.6g} | {row['invalid_NLL']} | {row['floating_parameters']} |\n"
    text += f"""
The baseline is the stored historical `blep_cvsb90_w_exact1cll100x90`
endpoint.  The live settings file for that name is dirty and no longer has
the historical CvsB/exact1c sections, so the stored ROOT result—not the
current edited settings—is the matched baseline used here.

## WAnti90 complement

The compact truth parent closes as Base = WAnti90 + complement for
{valid}/{len(partition)} source files; the largest absolute Sumw residual is
{residual:.3g}.  The diagnostic source carries truth flavour, pT, physical
PCBT and W-rank, but no maintained exact bLep truth-origin axis, so the
complement cannot be labelled as W-origin from truth flavour alone.

The complement is materially more charm-rich than WAnti90 and has useful
statistics.  In the fit, `Norm_bLep_c_20_140` changes from
{fmt('baseline', 'Norm_bLep_c_20_140', 'baseline_value')} ± {fmt('baseline', 'Norm_bLep_c_20_140', 'baseline_uncertainty')}
to {fmt('wanti90_plus_complement', 'Norm_bLep_c_20_140', 'candidate_value')} ± {fmt('wanti90_plus_complement', 'Norm_bLep_c_20_140', 'candidate_uncertainty')};
the relevant b/c-NF correlation changes from
{fmt('baseline', 'Norm_bLep_c_20_140', 'baseline_relevant_rho')} to
{fmt('wanti90_plus_complement', 'Norm_bLep_c_20_140', 'candidate_relevant_rho')}.
The `SFb_pcbt65_20_40` and `SFc_pcbt65_20_40` central values move only at the
sub-percent level and do not acquire a decisive independent closure gain.
The candidate also exposes a light-NF transfer/shape issue: its common
light-NF reference comparison has several approximately 3-sigma fit-only
displacements.  This is not a formal significance, but it prevents treating
the shared category model as validated by convergence alone.

## Four-parent raw-GN2

The added 65x90 and 90x65 children have real bottom-containing pair content,
but their fitted `Norm_W_lb`/`Norm_W_bl` values, uncertainties and relevant
SFc correlations are effectively unchanged.  For example the low-pT `lb`
parameter is {fmt('baseline', 'Norm_W_lb_20_40_20_40', 'baseline_value')} ±
{fmt('baseline', 'Norm_W_lb_20_40_20_40', 'baseline_uncertainty')} versus
{fmt('raw_gn2_four_parents', 'Norm_W_lb_20_40_20_40', 'candidate_value')} ±
{fmt('raw_gn2_four_parents', 'Norm_W_lb_20_40_20_40', 'candidate_uncertainty')}.
The added observations therefore constrain the same existing combination (or
are too weak to separate it); they do not improve the physical charm-SF
direction.  No further raw-parent extension is justified by this result.

## Two-parent exact1c

The 90x100 score children are a distinct, well-populated one-charm/light-light
composition control with stable nominal/alternative conditional response.
Adding them reduces the low-pT one-charm-NF uncertainty from
{fmt('baseline', 'Ratio_W_1c_c20_40', 'baseline_uncertainty')} to
{fmt('exact1c_two_ordered_parents', 'Ratio_W_1c_c20_40', 'candidate_uncertainty')}
and gives smaller reductions in the other one-charm pT bins.  The affected
SFc values and their correlations change negligibly, so this is useful
composition/NF information rather than a physical charm-SF cure.

## Decision

The WAnti complement is a useful composition control but should not be
promoted to the default data-applicable bLep model until its shared
signal/complement flavour-transfer and physical-SF response are modelled or
validated.  The four-parent raw-GN2 extension is rejected for no material
incremental information.  The two-parent exact1c extension is retainable if
one-charm-NF precision is the explicit objective, but it does not justify a
new SFc architecture.  No tighter-WAnti or combined candidate was run.

The remaining limitation is the separation of physical charm tagging from
the bLep/W composition directions: the added observations mostly tighten a
normalisation or reproduce an existing combination, while the residual
generator-stress response is not yet sufficient to claim a more data-applicable
physical-SF determination.
"""
    out.write_text(text)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    comparison = parameter_comparison()
    control = []
    append_blep_control(control)
    append_raw_and_exact(control)
    partition = validate_partitions(control)
    write_csv(OUT / "targeted_parameter_comparison.csv", comparison)
    write_csv(OUT / "control_response.csv", control)
    write_csv(OUT / "blep_partition_validation.csv", partition)
    recovery = []
    for candidate, path in FIT_ROOTS.items():
        snapshot = fit_snapshot(path)
        recovery.append({
            "candidate": candidate,
            "settings": SETTINGS[candidate],
            "fit_root": path,
            "fit_status": snapshot["fit_status"],
            "covQual": snapshot["covQual"],
            "EDM": snapshot["EDM"],
            "invalid_NLL": snapshot["invalid_NLL"],
            "floating_parameters": snapshot["floating_parameters"],
            "constant_parameters": snapshot["constant_parameters"],
            "plot_completion": "completed previously; ROOT result inspected",
        })
        snapshot["source"].Close()
    write_csv(OUT / "recovery_summary.csv", recovery)
    decisions = [
        {"candidate": "wanti90_plus_complement", "intended_direction": "bLep charm/bottom NF versus SFb/SFc", "decision": "useful composition information; defer default", "fit_run": "yes", "reason": "c-NF degeneracy tightens, but shared light/category transfer is displaced and physical SFs do not materially improve"},
        {"candidate": "raw_gn2_four_parents", "intended_direction": "W lb/bl bottom contamination versus SFc", "decision": "reject", "fit_run": "yes", "reason": "lb/bl values, uncertainties and SFc correlations are unchanged within numerical precision"},
        {"candidate": "exact1c_two_ordered_parents", "intended_direction": "one-charm versus light-light NF", "decision": "retain as optional NF-control extension", "fit_run": "yes", "reason": "distinct 90x100 composition and modest one-charm-NF precision gain, negligible SFc change"},
        {"candidate": "tighter_wanti", "intended_direction": "remaining bLep W-origin/charm contamination", "decision": "defer", "fit_run": "no", "reason": "no further fit is justified before interpreting the shared WAnti transfer"},
        {"candidate": "combined_standalone_changes", "intended_direction": "combined ttbar information", "decision": "defer", "fit_run": "no", "reason": "isolated interventions do not yet provide two compatible physical-SF improvements"},
    ]
    write_csv(OUT / "candidate_decisions.csv", decisions)
    make_plots(control, comparison, OUT / "plots")
    write_report(OUT / "continuation_report.md", recovery, comparison, partition, control)
    print(f"wrote continuation outputs to {OUT}")


if __name__ == "__main__":
    main()
