#!/usr/bin/env python3
"""Build the compact Run-3 flavour-origin presentation from validated CSVs.

No ROOT files are opened and no analysis production is run.  The pT-integrated
SFs and ratios come from RUN3_ETA_INTEGRATED_*.csv, which sum primitive yields
and event-cluster moments over the four |eta| cells before forming efficiencies.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from plot_flavour_origin import read_csv, save


RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
HARD_RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/hard_role/run3_results")
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v3")

PT = ((20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0))
PT_LABELS = tuple(f"{int(lo)}–{int(hi)}" for lo, hi in PT)
RANKS = (1, 2, 3, 4, 5, 6)
WPS = {1: "100–90", 2: "90–85", 3: "85–77", 4: "77–70", 5: "70–65", 6: "65–0"}
FLAVOURS = (("light", "Light", "light"), ("c", "Charm", "charm"), ("b", "Bottom", "bottom"))
ASSOCIATIONS = (
    ("inclusive", "Inclusive", "inclusive"),
    ("quark-associated", "q-associated", "q_associated"),
    ("gluon-associated", "g-associated", "g_associated"),
)
ORIGINS = ("quark-associated", "gluon-associated", "other-or-unclassified")
POPS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe", "zll_leading")
POP_LABEL = {
    "tt_combined": "tt combined",
    "tt_e_blep": "e+jets",
    "tt_mu_wprobe": "μ+jets",
    "zll_leading": "Z→ll",
}
POP_COLOR = {
    "tt_combined": "#5E849D",
    "tt_e_blep": "#A08AB8",
    "tt_mu_wprobe": "#65A29B",
    "zll_leading": "#D38B64",
}
POP_MARKER = {"tt_combined": "o", "tt_e_blep": "D", "tt_mu_wprobe": "s", "zll_leading": "^"}
POP_OFFSET = {"tt_combined": -0.27, "tt_e_blep": -0.09, "tt_mu_wprobe": 0.09, "zll_leading": 0.27}
STACK_COLOR = {
    "quark-associated": "#8FB9A9",
    "gluon-associated": "#DDA27D",
    "other-or-unclassified": "#C9CFD2",
}
ASSOC_COLOR = {
    "inclusive": "#596D78",
    "quark-associated": "#65A28E",
    "gluon-associated": "#D18A66",
}
TEXT = "#26343C"
MUTED = "#64727A"
GRID = "#E2E7E9"
REFERENCE = "#758188"
WEAK_FACE = "#E7E9EA"
INVALID_STATUSES = {"ZERO_DENOMINATOR", "SIGNED_WEIGHT_UNSTABLE"}
WEAK_STATUSES = {"LOW_SUPPORT", "WEIGHT_STABILITY_UNVERIFIED"}
SUPPORTED = "VALID"
PRIMITIVES = (
    "den_entries", "den_sumw", "den_sumw2", "num_entries", "num_sumw", "num_sumw2",
    "cluster_sumw2_den", "cluster_sumw2_num", "cluster_cov_num_den", "denominator_events",
    "numerator_events",
)
SIDES = (("", ""), ("reference_", "reference_"))
RATIO_POPS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe")
RATIO_LABEL = {
    "tt_combined": "tt combined / Z→ll",
    "tt_e_blep": "e+jets / Z→ll",
    "tt_mu_wprobe": "μ+jets / Z→ll",
}
RATIO_CMAP = LinearSegmentedColormap.from_list("transfer_diverging", ["#6F98B6", "#F8F7F2", "#D58B70"])
HARD_CMAP = LinearSegmentedColormap.from_list("hard_association", ["#F5F6F2", "#E6EBC6", "#A5C4B1"])


def number(row: dict, key: str) -> float:
    try:
        value = float(row.get(key, ""))
    except (TypeError, ValueError):
        return math.nan
    return value if math.isfinite(value) else math.nan


def close(a: float, b: float, tolerance: float = 1e-10) -> bool:
    return (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=tolerance, abs_tol=tolerance)


def clean_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "figure.dpi": 140,
        "savefig.dpi": 240,
        "text.color": TEXT,
        "axes.labelcolor": TEXT,
        "axes.edgecolor": "#AAB4B9",
        "xtick.color": "#34424A",
        "ytick.color": "#34424A",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def wp_stem(rank: int) -> str:
    return "PCBT" + WPS[rank].replace("–", "_")


def flavour_file(flavour: str) -> str:
    return {"light": "light", "c": "charm", "b": "bottom"}[flavour]


def is_drawable(row: dict) -> bool:
    return row.get("support_status", row.get("status", "")) in ({SUPPORTED} | WEAK_STATUSES) and math.isfinite(number(row, "transfer_sf"))


def value_index(rows: list[dict], keys: tuple[str, ...]) -> dict:
    index = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        if key in index:
            raise ValueError(f"duplicate table key {key}")
        index[key] = row
    return index


def load_tables(results: Path, hard_results: Path) -> dict:
    return {
        "sf": read_csv(results / "RUN3_ETA_INTEGRATED_SF.csv"),
        "ratios": read_csv(results / "RUN3_ETA_INTEGRATED_RATIOS.csv"),
        "composition": read_csv(results / "RUN3_INTEGRATED_COMPOSITION.csv"),
        "partition": read_csv(results / "PARTITION_CLOSURE.csv"),
        "canonical": read_csv(results / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"),
        "hard_matrix": read_csv(hard_results / "TTBAR_HARD_ROLE_ASSOCIATION_MATRIX.csv"),
        "hard_integrated_sf": read_csv(hard_results / "TTBAR_HARD_ROLE_INTEGRATED_SF.csv"),
    }


def aggregate_primitives(rows: list[dict]) -> dict:
    return {
        prefix: {name: sum(number(row, prefix + name) for row in rows) for name in PRIMITIVES}
        for prefix in ("", "reference_")
    }


def efficiency(primitives: dict) -> tuple[float, float]:
    d, n = primitives["den_sumw"], primitives["num_sumw"]
    value = n / d if d else math.nan
    cd, cn, cov = primitives["cluster_sumw2_den"], primitives["cluster_sumw2_num"], primitives["cluster_cov_num_den"]
    if not d or not all(math.isfinite(x) for x in (value, cd, cn, cov)):
        return value, math.nan
    variance = (cn + value * value * cd - 2.0 * value * cov) / (d * d)
    if -1e-12 < variance < 0:
        variance = 0.0
    if variance < 0:
        raise ValueError(f"negative event-cluster variance after aggregation: {variance}")
    return value, math.sqrt(variance)


def integrated_transfer(rows: list[dict]) -> tuple[float, float]:
    sums = aggregate_primitives(rows)
    alt = efficiency(sums[""])
    ref = efficiency(sums["reference_"])
    if not all(math.isfinite(x) for x in (*alt, *ref)) or ref[0] == 0:
        return math.nan, math.nan
    ratio = alt[0] / ref[0]
    variance = alt[1] ** 2 / ref[0] ** 2 + alt[0] ** 2 * ref[1] ** 2 / ref[0] ** 4
    error = math.sqrt(variance) if variance >= 0 and math.isfinite(variance) else math.nan
    return ratio, error


def validate_inputs(tables: dict) -> dict:
    """Check common binning, primitive integration, pooling, ratios and composition."""
    metrics = {}
    sf = [r for r in tables["sf"] if r["probe_population"] in POPS]
    ratio_rows = tables["ratios"]
    expected_bins = [(str(lo), str(hi)) for lo, hi in PT]
    sf_bins = sorted({(str(float(r["pt_low"])), str(float(r["pt_high"]))) for r in sf}, key=lambda x: float(x[0]))
    if sf_bins != expected_bins:
        raise ValueError(f"eta-integrated SF grid is not the required common grid: {sf_bins}")
    if any(float(r["pt_low"]) != float(r["zll_pt_low"]) or float(r["pt_high"]) != float(r["zll_pt_high"]) for r in ratio_rows):
        raise ValueError("a ratio row does not use matched ttbar and Zll pT edges")
    metrics["common_pt_grid"] = "20–40, 40–60, 60–140, 140–400 GeV; SF and ratio rows checked"

    canonical = [r for r in tables["canonical"] if r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa" and r["probe_population"] in POPS]
    grouped = defaultdict(list)
    for row in canonical:
        grouped[(row["probe_population"], row["truth_flavour"], row["origin"], int(row["rank"]),
                 float(row["pt_low"]), float(row["pt_high"]))].append(row)
    sf_index = value_index(sf, ("probe_population", "truth_flavour", "origin", "rank", "pt_low", "pt_high"))
    primitive_checked = 0
    for key, rows in grouped.items():
        if len(rows) != 4:
            raise ValueError(f"expected four eta cells for canonical key {key}, found {len(rows)}")
        calculated, calculated_error = integrated_transfer(rows)
        found = sf_index.get(tuple(str(x) for x in key))
        if found is None or not close(calculated, number(found, "transfer_sf")) or not close(calculated_error, number(found, "transfer_sf_error")):
            raise ValueError(f"primitive eta integration fails to reproduce SF table for {key}")
        primitive_checked += 1
    metrics["primitive_sf_reproduction"] = f"passed {primitive_checked} population × flavour × association × WP × pT aggregates"

    # Verify pooled ttbar rows are primitive sums of the selected electron and muon rows.
    canonical_cell = value_index(canonical, ("probe_population", "truth_flavour", "origin", "rank", "pt_low", "pt_high", "eta_low", "eta_high"))
    pooled_checked = 0
    for row in canonical:
        if row["probe_population"] != "tt_combined":
            continue
        base = (row["truth_flavour"], row["origin"], row["rank"], row["pt_low"], row["pt_high"], row["eta_low"], row["eta_high"])
        erow = canonical_cell[("tt_e_blep", *base)]
        mrow = canonical_cell[("tt_mu_wprobe", *base)]
        for prefix in ("", "reference_"):
            for field in PRIMITIVES:
                target = number(row, prefix + field)
                components = number(erow, prefix + field) + number(mrow, prefix + field)
                if not close(target, components, 2e-10):
                    raise ValueError(f"tt_combined is not a primitive e+mu sum for {base} {prefix}{field}")
        pooled_checked += 1
    metrics["tt_combined_pooling"] = f"passed {pooled_checked} cells for yields, sumw2 and event-cluster moments"

    ratio_index = value_index(ratio_rows, ("probe_population", "truth_flavour", "origin", "rank", "pt_low", "pt_high"))
    sf_by_key = sf_index
    ratio_checked = 0
    for row in ratio_rows:
        key = (row["truth_flavour"], row["origin"], row["rank"], row["pt_low"], row["pt_high"])
        tt = sf_by_key[(row["probe_population"], *key)]
        z = sf_by_key[("zll_leading", *key)]
        a, ea, b, eb = (number(tt, "transfer_sf"), number(tt, "transfer_sf_error"),
                        number(z, "transfer_sf"), number(z, "transfer_sf_error"))
        if all(math.isfinite(x) for x in (a, ea, b, eb)) and b != 0:
            q = a / b
            ratio_variance = ea ** 2 / b ** 2 + a ** 2 * eb ** 2 / b ** 4
            qe = math.sqrt(ratio_variance) if ratio_variance >= 0 else math.nan
        else:
            q, qe = math.nan, math.nan
        if not close(q, number(row, "Q_tt_over_zll")) or not close(100 * qe, number(row, "percent_error")) or not close(100 * (q - 1), number(row, "percent_from_unity")):
            raise ValueError(f"ratio table does not reproduce aligned SF values for {key}")
        ratio_checked += 1
    metrics["matched_ratio_reproduction"] = f"passed {ratio_checked} matched common-bin ratios"

    # Composition is recomputed from the primitive partition closure and compared
    # with the campaign's integrated composition table.
    comp_rows = [r for r in tables["partition"] if r["period"] == "Run3" and r["generator"] in ("pp8", "sherpa")
                 and 20 <= float(r["pt_low"]) < float(r["pt_high"]) <= 400]
    comp_sums = defaultdict(lambda: defaultdict(float))
    comp_groups = defaultdict(list)
    for row in comp_rows:
        key = (row["probe_population"], row["truth_flavour"], row["generator"], float(row["pt_low"]))
        comp_groups[key].append(row)
        comp_sums[key]["inclusive"] += number(row, "inclusive_sumw")
        for origin in ORIGINS:
            comp_sums[key][origin] += number(row, f"{origin}_sumw")
    max_closure = 0.0
    for key, sums in comp_sums.items():
        denominator = sums["inclusive"]
        total = sum(sums[o] for o in ORIGINS)
        if not math.isfinite(denominator) or denominator == 0 or not math.isclose(total, denominator, rel_tol=1e-9, abs_tol=1e-9):
            raise ValueError(f"q/g/other composition does not close for {key}")
        if len(comp_groups[key]) != 4:
            raise ValueError(f"composition pT bin does not contain four eta cells: {key}")
        max_closure = max(max_closure, abs(sum(sums[o] / denominator for o in ORIGINS) - 1.0))
    integrated_comp = value_index(tables["composition"], ("probe_population", "truth_flavour", "generator"))
    comp_compare = 0
    integrated_sums = defaultdict(lambda: defaultdict(float))
    for (pop, flavour, generator, pt), sums in comp_sums.items():
        integrated_sums[(pop, flavour, generator)]["inclusive"] += sums["inclusive"]
        for origin in ORIGINS:
            integrated_sums[(pop, flavour, generator)][origin] += sums[origin]
    for key, sums in integrated_sums.items():
        denominator = sums["inclusive"]
        found = integrated_comp[key]
        for origin in ORIGINS:
            field = f"f_{origin}"
            fraction = sums[origin] / denominator
            if not close(fraction, number(found, field)):
                raise ValueError(f"integrated composition fails to reproduce campaign table for {key}, {origin}")
            comp_compare += 1
    metrics["composition_closure"] = f"passed unity closure for {len(comp_sums)} pT cells; max residual {max_closure:.3g}"
    metrics["integrated_composition_reproduction"] = f"passed {comp_compare} fractions against RUN3_INTEGRATED_COMPOSITION.csv"

    # Expected hard roles: muon W probes for W daughters, electron bLep for top-b.
    hard_rows = [r for r in tables["hard_matrix"] if r["period"] == "Run3" and r["generator"] in ("pp8", "sherpa")
                 and r["pt_low"] == "all" and r["eta_low"] == "all"]
    hard_expected = (
        ("tt_mu_wprobe", "W_light_quark", "light"),
        ("tt_mu_wprobe", "W_charm", "c"),
        ("tt_e_blep", "top_b_matched", "b"),
    )
    hard_check = {}
    for generator in ("pp8", "sherpa"):
        for pop, role, flavour in hard_expected:
            found = [r for r in hard_rows if (r["probe_population"], r["generator"], r["hard_origin"], r["truth_flavour"]) ==
                     (pop, generator, role, flavour)]
            if len(found) != 1 or number(found[0], "P_quark-associated") < 0.99:
                raise ValueError(f"expected q/b association is not >99% for {generator} {role} {flavour}")
            hard_check[f"{generator} {role} {flavour}"] = f"{100*number(found[0], 'P_quark-associated'):.2f}%"
    metrics["hard_origin_expected_association"] = "; ".join(f"{k}: {v}" for k, v in hard_check.items())

    return {
        "metrics": metrics,
        "sf_index": sf_index,
        "canonical": canonical,
        "composition_sums": comp_sums,
        "composition_groups": comp_groups,
        "integrated_composition_sums": integrated_sums,
        "max_composition_closure": max_closure,
    }


def point_limits(rows: list[dict]) -> tuple[float, float]:
    """Symmetric around one, including every VALID point and its error."""
    extents = []
    for row in rows:
        if row.get("support_status") != SUPPORTED:
            continue
        y, error = number(row, "transfer_sf"), number(row, "transfer_sf_error")
        if math.isfinite(y) and math.isfinite(error):
            extents.extend((abs(y - error - 1.0), abs(y + error - 1.0)))
    span = max(0.05, (max(extents) if extents else 0.0) * 1.15)
    return 1.0 - span, 1.0 + span


def build_limits(sf_rows: list[dict]) -> dict:
    limits = {}
    for flavour, _label, _file in FLAVOURS:
        for rank in RANKS:
            for origin, _label2, _file2 in ASSOCIATIONS:
                group = [r for r in sf_rows if r["truth_flavour"] == flavour and int(r["rank"]) == rank and r["origin"] == origin]
                limits[(flavour, rank, origin)] = point_limits(group)
    return limits


def record_value(record: list[dict], *, family: str, figure: str, population: str, flavour: str, origin: str,
                 rank: int | str, pt_low: float | str, pt_high: float | str, value: float, error: float,
                 status: str, source_table: str, drawn: bool, omission_reason: str = "") -> None:
    record.append({
        "family": family, "figure": figure, "population": population, "truth_flavour": flavour, "origin": origin,
        "rank": rank, "pt_low": pt_low, "pt_high": pt_high, "eta_low": "", "eta_high": "", "generator": "",
        "value": value, "error": error, "status": status, "source_table": source_table, "drawn": int(drawn),
        "omission_reason": omission_reason,
    })


def draw_raw_point(ax, x: float, row: dict, pop: str) -> None:
    y, error, status = number(row, "transfer_sf"), number(row, "transfer_sf_error"), row["support_status"]
    weak = status != SUPPORTED
    ax.errorbar(
        [x], [y], yerr=[error] if math.isfinite(error) else None,
        fmt=POP_MARKER[pop], linestyle="none", color=POP_COLOR[pop],
        markerfacecolor="white" if weak else POP_COLOR[pop], markeredgecolor=POP_COLOR[pop],
        markeredgewidth=1.05, ecolor=POP_COLOR[pop], elinewidth=0.9, capsize=1.5,
        markersize=5.2, alpha=0.62 if weak else 0.95, zorder=3,
    )


def raw_figure(rows: list[dict], out: Path, record: list[dict], omissions: list[dict], limits: dict,
               flavour: str, flabel: str, rank: int, origin: str | None, headline: bool) -> str:
    assoc_rows = [a for a in ASSOCIATIONS if origin is None or a[0] == origin]
    n_axes = len(assoc_rows)
    if headline:
        # Keep the association panels on their own VALID-point ranges.  Their
        # matching region figures use the same category-specific limits.
        fig, axes = plt.subplots(1, n_axes, figsize=(10.3, 4.35), sharey=False, squeeze=False)
        axes_list = list(axes[0])
        populations = ("tt_combined", "zll_leading")
        family = "headline_sf"
        stem = f"{flavour_file(flavour)}_{wp_stem(rank)}"
        figure_id = stem
        title = f"{flabel} — PCBT {WPS[rank]}"
        legend_labels = [POP_LABEL[p] for p in populations]
    else:
        fig, axes = plt.subplots(1, 1, figsize=(6.5, 4.45))
        axes_list = [axes]
        populations = POPS
        family = "region_split"
        stem = assoc_rows[0][2]
        figure_id = f"{flavour_file(flavour)}_{wp_stem(rank)}_{stem}"
        title = f"{flabel} — PCBT {WPS[rank]} — {assoc_rows[0][1]}"
        legend_labels = [POP_LABEL[p] for p in populations]
    fig.suptitle(title, x=0.08 if not headline else 0.07, y=0.97, ha="left", fontsize=12.5, fontweight="semibold", color=TEXT)
    if headline:
        fig.subplots_adjust(left=0.085, right=0.99, top=0.80, bottom=0.22, wspace=0.18)
    else:
        fig.subplots_adjust(left=0.13, right=0.98, top=0.83, bottom=0.24)

    for ax, (origin_key, origin_label, origin_file) in zip(axes_list, assoc_rows):
        lo, hi = limits[(flavour, rank, origin_key)]
        ax.axhline(1.0, color=REFERENCE, linewidth=0.85, linestyle=(0, (4, 3)), zorder=0)
        ax.grid(axis="y", color=GRID, linewidth=0.65, zorder=0)
        for pop in populations:
            for pt_idx, (pt_low, pt_high) in enumerate(PT):
                found = next((r for r in rows if r["probe_population"] == pop and r["truth_flavour"] == flavour
                              and r["origin"] == origin_key and int(r["rank"]) == rank
                              and float(r["pt_low"]) == pt_low and float(r["pt_high"]) == pt_high), None)
                if found is None or not math.isfinite(number(found, "transfer_sf")):
                    continue
                y, error, status = number(found, "transfer_sf"), number(found, "transfer_sf_error"), found["support_status"]
                if status in INVALID_STATUSES:
                    continue
                x = pt_idx + (POP_OFFSET[pop] * (0.45 if headline else 1.0))
                is_weak = status in WEAK_STATUSES
                within = lo <= y <= hi and (not math.isfinite(error) or (lo <= y - error and y + error <= hi))
                if is_weak and not within:
                    reason = "low-support point or uncertainty extent outside VALID-point axis range"
                    omissions.append({
                        "family": family, "figure": figure_id,
                        "population": pop, "truth_flavour": flavour, "origin": origin_key, "rank": rank,
                        "pt_low": pt_low, "pt_high": pt_high, "value": y, "error": error, "status": status,
                        "axis_low": lo, "axis_high": hi, "reason": reason,
                    })
                    record_value(record, family=family, figure=figure_id, population=pop, flavour=flavour, origin=origin_key,
                                 rank=rank, pt_low=pt_low, pt_high=pt_high, value=y, error=error, status=status,
                                 source_table="RUN3_ETA_INTEGRATED_SF.csv", drawn=False, omission_reason=reason)
                    continue
                draw_raw_point(ax, x, found, pop)
                record_value(record, family=family, figure=figure_id, population=pop, flavour=flavour, origin=origin_key,
                             rank=rank, pt_low=pt_low, pt_high=pt_high, value=y, error=error, status=status,
                             source_table="RUN3_ETA_INTEGRATED_SF.csv", drawn=True)
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylim(lo, hi)
        ax.set_xticks(range(4), PT_LABELS)
        ax.tick_params(length=0, pad=4)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#AAB4B9")
        if headline:
            ax.set_title(origin_label, fontsize=10, pad=7, color=TEXT)
            ax.set_xlabel("")
        else:
            ax.set_xlabel("Probe pT [GeV]", labelpad=7)
        if ax is axes_list[0]:
            ax.set_ylabel("Transfer SF", labelpad=8)

    handles = [Line2D([0], [0], marker=POP_MARKER[p], color=POP_COLOR[p], markerfacecolor=POP_COLOR[p],
                      linestyle="none", markersize=5.5, label=POP_LABEL[p]) for p in populations]
    handles.append(Line2D([0], [0], marker="o", color="#68757C", markerfacecolor="white", linestyle="none",
                          markersize=5.5, label="low support"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.055), ncol=len(handles), frameon=False,
               handletextpad=0.4, columnspacing=1.4)
    if headline:
        fig.supxlabel("Probe pT [GeV]", y=0.15, fontsize=9, color=TEXT)
        directory = out / "headline_sf"
    else:
        directory = out / "region_split" / flavour_file(flavour) / wp_stem(rank)
    save(fig, directory, stem)
    return stem


def composition_rows(data: dict, flavour: str, pT_low: float | None = None) -> list[tuple[str, str, dict]]:
    source = data["composition_sums"] if pT_low is not None else data["integrated_composition_sums"]
    found = []
    for pop in POPS:
        for generator in ("pp8", "sherpa"):
            key = (pop, flavour, generator, pT_low) if pT_low is not None else (pop, flavour, generator)
            sums = source[key]
            total = sums["inclusive"]
            fracs = {origin: sums[origin] / total for origin in ORIGINS}
            if any(not math.isfinite(v) or v < -1e-8 for v in fracs.values()) or not math.isclose(sum(fracs.values()), 1.0, abs_tol=1e-8):
                raise ValueError(f"invalid composition fractions for {key}: {fracs}")
            found.append((pop, generator, fracs))
    return found


def draw_stack(ax, y: float, fractions: dict, *, height: float = 0.74, label_threshold: float = 0.1) -> None:
    left = 0.0
    for origin in ORIGINS:
        fraction = fractions[origin]
        ax.barh(y, fraction, left=left, height=height, color=STACK_COLOR[origin], edgecolor="white", linewidth=0.9)
        if fraction >= label_threshold:
            ax.text(left + fraction / 2, y, f"{100*fraction:.0f}%", ha="center", va="center", fontsize=7.2, color=TEXT)
        left += fraction


def composition_figures(data: dict, out: Path, record: list[dict]) -> list[str]:
    made = []
    for flavour, flabel, filename in FLAVOURS:
        # Integrated 20–400 GeV.
        fig, ax = plt.subplots(figsize=(8.0, 4.65))
        fig.subplots_adjust(left=0.27, right=0.98, top=0.85, bottom=0.2)
        ticks, labels = [], []
        y = 0.0
        for pop in POPS:
            for generator in ("pp8", "sherpa"):
                fractions = next(fracs for p, g, fracs in composition_rows(data, flavour) if p == pop and g == generator)
                draw_stack(ax, y, fractions, height=0.7, label_threshold=0.1)
                ticks.append(y)
                labels.append(f"{POP_LABEL[pop]} · {generator.upper() if generator == 'pp8' else 'Sherpa'}")
                total = data["integrated_composition_sums"][(pop, flavour, generator)]["inclusive"]
                for origin in ORIGINS:
                    record.append({
                        "family": "composition", "figure": f"{filename}_integrated", "population": pop,
                        "truth_flavour": flavour, "origin": origin, "rank": "", "pt_low": "20", "pt_high": "400",
                        "eta_low": "0", "eta_high": "2.5", "generator": generator,
                        "value": fractions[origin], "error": "", "status": "VALID", "source_table": "PARTITION_CLOSURE.csv",
                        "drawn": 1, "omission_reason": "",
                    })
                y += 1
            y += 0.35
        ax.set_yticks(ticks, labels, fontsize=8.4)
        ax.invert_yaxis()
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.5, 1.0], ["0", "50", "100"])
        ax.set_xlabel("Selected-probe fraction [%]")
        ax.grid(axis="x", color=GRID, linewidth=0.6, zorder=0)
        ax.set_axisbelow(True)
        for spine in ("left", "top", "right"):
            ax.spines[spine].set_visible(False)
        handles = [Patch(facecolor=STACK_COLOR[o], label={"quark-associated": "q-associated", "gluon-associated": "g-associated",
                                                           "other-or-unclassified": "other / unclassified"}[o]) for o in ORIGINS]
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.62, 0.04), ncol=3, frameon=False, fontsize=8)
        fig.suptitle(f"{flabel} — composition", x=0.27, y=0.97, ha="left", fontsize=12.5, fontweight="semibold")
        save(fig, out / "composition", f"{filename}_integrated")
        made.append(f"{filename}_integrated")

        # Four common pT bins; each panel contains adjacent PP8/Sherpa stacks by population.
        fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2), sharex=True, sharey=True)
        fig.subplots_adjust(left=0.22, right=0.98, top=0.88, bottom=0.18, wspace=0.1, hspace=0.22)
        for idx, (ax, (pt_low, pt_high)) in enumerate(zip(axes.flat, PT)):
            ticks, labels = [], []
            y = 0.0
            for pop in POPS:
                for generator in ("pp8", "sherpa"):
                    fractions = next(fracs for p, g, fracs in composition_rows(data, flavour, pt_low) if p == pop and g == generator)
                    draw_stack(ax, y, fractions, height=0.7, label_threshold=0.13)
                    ticks.append(y)
                    labels.append(f"{POP_LABEL[pop]} · {'PP8' if generator == 'pp8' else 'Sherpa'}")
                    sums = data["composition_sums"][(pop, flavour, generator, pt_low)]
                    for origin in ORIGINS:
                        record.append({
                            "family": "composition", "figure": f"{filename}_by_pt", "population": pop,
                            "truth_flavour": flavour, "origin": origin, "rank": "", "pt_low": pt_low, "pt_high": pt_high,
                            "eta_low": "0", "eta_high": "2.5", "generator": generator,
                            "value": fractions[origin], "error": "", "status": "VALID", "source_table": "PARTITION_CLOSURE.csv",
                            "drawn": 1, "omission_reason": "",
                        })
                    y += 1
                y += 0.35
            ax.set_title(f"{int(pt_low)}–{int(pt_high)} GeV", loc="left", fontsize=9.5, pad=6)
            ax.set_xlim(0, 1)
            ax.set_xticks([0, 0.5, 1.0], ["0", "50", "100"])
            ax.grid(axis="x", color=GRID, linewidth=0.6, zorder=0)
            ax.set_axisbelow(True)
            ax.tick_params(length=0)
            if idx in (0, 2):
                ax.set_yticks(ticks, labels, fontsize=7.6)
                ax.invert_yaxis()
            else:
                ax.tick_params(left=False, labelleft=False)
            if idx in (2, 3):
                ax.set_xlabel("Selected-probe fraction [%]")
            for spine in ("left", "top", "right"):
                ax.spines[spine].set_visible(False)
        handles = [Patch(facecolor=STACK_COLOR[o], label={"quark-associated": "q-associated", "gluon-associated": "g-associated",
                                                           "other-or-unclassified": "other / unclassified"}[o]) for o in ORIGINS]
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.62, 0.035), ncol=3, frameon=False, fontsize=8)
        fig.suptitle(f"{flabel} — composition by probe pT", x=0.22, y=0.97, ha="left", fontsize=12.5, fontweight="semibold")
        save(fig, out / "composition", f"{filename}_by_pt")
        made.append(f"{filename}_by_pt")
    return made


def ratio_summary(ratio_rows: list[dict], out: Path, record: list[dict]) -> list[str]:
    made = []
    for flavour, flabel, filename in FLAVOURS:
        for origin, origin_label, origin_file in ASSOCIATIONS:
            selected = [r for r in ratio_rows if r["truth_flavour"] == flavour and r["origin"] == origin]
            valid_values = [abs(number(r, "percent_from_unity")) for r in selected
                            if r["status"] == SUPPORTED and math.isfinite(number(r, "percent_from_unity"))]
            limit = max(5.0, math.ceil(max(valid_values, default=0.0) / 5.0) * 5.0)
            norm = TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)
            fig, axes = plt.subplots(1, 3, figsize=(13.6, 5.35), sharey=True)
            fig.subplots_adjust(left=0.085, right=0.89, top=0.82, bottom=0.18, wspace=0.15)
            mesh = None
            for ax, pop in zip(axes, RATIO_POPS):
                values = np.full((len(RANKS), len(PT)), np.nan)
                states = np.full(values.shape, "", dtype=object)
                cell_rows = {}
                for row in selected:
                    if row["probe_population"] != pop:
                        continue
                    i, j = RANKS.index(int(row["rank"])), next(i for i, (lo, _hi) in enumerate(PT) if float(row["pt_low"]) == lo)
                    values[i, j] = number(row, "percent_from_unity")
                    states[i, j] = row["status"]
                    cell_rows[(i, j)] = row
                strong = (states == SUPPORTED) & np.isfinite(values)
                mesh = ax.imshow(np.ma.masked_where(~strong, values), origin="upper", cmap=RATIO_CMAP, norm=norm, aspect="auto")
                for yi in range(len(RANKS)):
                    for xi in range(len(PT)):
                        value, status = values[yi, xi], states[yi, xi]
                        if status in WEAK_STATUSES and math.isfinite(value):
                            ax.add_patch(Rectangle((xi - 0.5, yi - 0.5), 1, 1, facecolor=WEAK_FACE, edgecolor="white", linewidth=1.0))
                            label = f"{value:+.0f}" if abs(value) >= 10 else f"{value:+.1f}" if abs(value) >= 0.05 else f"{value:+.2f}"
                            ax.text(xi, yi, label, ha="center", va="center", fontsize=8.0, color="#78848A")
                            source = cell_rows[(yi, xi)]
                            record.append({
                                "family": "ratio_summary", "figure": f"{filename}_{origin_file}", "population": pop,
                                "truth_flavour": flavour, "origin": origin, "rank": int(RANKS[yi]),
                                "pt_low": PT[xi][0], "pt_high": PT[xi][1], "eta_low": "", "eta_high": "", "generator": "",
                                "value": value, "error": number(source, "percent_error"), "status": status,
                                "source_table": "RUN3_ETA_INTEGRATED_RATIOS.csv", "drawn": 1, "omission_reason": "",
                            })
                        elif status == SUPPORTED and math.isfinite(value):
                            label = f"{value:+.0f}" if abs(value) >= 10 else f"{value:+.1f}" if abs(value) >= 0.05 else f"{value:+.2f}"
                            ax.text(xi, yi, label, ha="center", va="center", fontsize=8.2, color=TEXT)
                            source = cell_rows[(yi, xi)]
                            record.append({
                                "family": "ratio_summary", "figure": f"{filename}_{origin_file}", "population": pop,
                                "truth_flavour": flavour, "origin": origin, "rank": int(RANKS[yi]),
                                "pt_low": PT[xi][0], "pt_high": PT[xi][1], "eta_low": "", "eta_high": "", "generator": "",
                                "value": value, "error": number(source, "percent_error"),
                                "status": status, "source_table": "RUN3_ETA_INTEGRATED_RATIOS.csv", "drawn": 1, "omission_reason": "",
                            })
                        # Invalid or non-finite cells are intentionally left blank.
                ax.set_title(RATIO_LABEL[pop], fontsize=9.5, pad=7)
                ax.set_xticks(range(len(PT)), PT_LABELS)
                ax.set_yticks(range(len(RANKS)), [WPS[r] for r in RANKS])
                ax.set_xticks(np.arange(-0.5, len(PT), 1), minor=True)
                ax.set_yticks(np.arange(-0.5, len(RANKS), 1), minor=True)
                ax.grid(which="minor", color="white", linewidth=1.2)
                ax.tick_params(which="both", length=0, pad=3)
                for spine in ax.spines.values():
                    spine.set_visible(False)
            fig.supxlabel("Probe pT [GeV]", y=0.08, fontsize=9, color=TEXT)
            fig.supylabel("PCBT interval", x=0.025, fontsize=9, color=TEXT)
            cax = fig.add_axes([0.92, 0.23, 0.018, 0.48])
            cb = fig.colorbar(mesh, cax=cax)
            cb.set_label("100 × (SFtt / SFZ − 1) [%]", fontsize=8.7, color=TEXT)
            cb.ax.tick_params(length=0, labelsize=7.8)
            cb.outline.set_visible(False)
            fig.suptitle(f"{flabel} — {origin_label}", x=0.085, y=0.96, ha="left", fontsize=12.5, fontweight="semibold")
            save(fig, out / "ratio_summary", f"{filename}_{origin_file}")
            made.append(f"{filename}_{origin_file}")
    return made


def hard_matrix_rows(rows: list[dict], generator: str) -> list[dict]:
    cases = (
        (("tt_mu_wprobe",), "W_light_quark", "light", "W→u/d/s · μ W probes"),
        (("tt_mu_wprobe",), "W_charm", "c", "W→c · μ W probes"),
        (("tt_e_blep",), "top_b_matched", "b", "top-b · e bLep"),
        (("tt_e_blep", "tt_mu_wprobe"), "no_top_role_match", "light", "no top-decay role · truth light"),
    )
    result = []
    for populations, hard_origin, flavour, label in cases:
        selected = [r for r in rows if r["generator"] == generator and r["hard_origin"] == hard_origin
                    and r["truth_flavour"] == flavour and r["probe_population"] in populations]
        selected = [r for r in selected if r["pt_low"] == "all" and r["eta_low"] == "all"]
        if len(selected) != len(populations):
            raise ValueError(f"missing integrated hard-role matrix row for {generator}, {label}")
        total = sum(number(r, "hard_sumw") for r in selected)
        if total == 0:
            raise ValueError(f"zero hard-role denominator for {generator}, {label}")
        fractions = {
            origin: sum(number(r, f"{origin}_sumw") for r in selected) / total
            for origin in ORIGINS
        }
        if not math.isclose(sum(fractions.values()), 1.0, rel_tol=1e-8, abs_tol=1e-8):
            raise ValueError(f"hard-origin association matrix does not close for {generator}, {label}: {fractions}")
        result.append({"label": label, "fractions": fractions, "source_rows": selected})
    return result


def hard_origin_figures(tables: dict, out: Path, record: list[dict]) -> list[str]:
    made = []
    matrix = [r for r in tables["hard_matrix"] if r["period"] == "Run3" and r["generator"] in ("pp8", "sherpa")]
    fig, axes = plt.subplots(1, 2, figsize=(11.1, 5.05), sharey=True)
    fig.subplots_adjust(left=0.29, right=0.98, top=0.82, bottom=0.17, wspace=0.15)
    columns = ("quark-associated", "gluon-associated", "other-or-unclassified")
    column_labels = ("q/b-associated", "g-associated", "other")
    for ax, generator, generator_label in zip(axes, ("pp8", "sherpa"), ("PP8", "Sherpa")):
        cases = hard_matrix_rows(matrix, generator)
        values = np.array([[case["fractions"][origin] * 100 for origin in columns] for case in cases])
        mesh = ax.imshow(values, origin="upper", aspect="auto", cmap=HARD_CMAP, vmin=0, vmax=100)
        for y, case in enumerate(cases):
            for x, origin in enumerate(columns):
                value = case["fractions"][origin] * 100
                ax.text(x, y, f"{value:.1f}%", ha="center", va="center", fontsize=8.4, color=TEXT)
                for source in case["source_rows"]:
                    record.append({
                        "family": "hard_origin_matrix", "figure": "association_matrix", "population": source["probe_population"],
                        "truth_flavour": source["truth_flavour"], "origin": origin, "rank": "", "pt_low": "all",
                        "pt_high": "all", "eta_low": "all", "eta_high": "all", "generator": generator,
                        "value": case["fractions"][origin], "error": "", "status": "VALID",
                        "source_table": "TTBAR_HARD_ROLE_ASSOCIATION_MATRIX.csv", "drawn": 1, "omission_reason": "",
                    })
        ax.set_title(generator_label, fontsize=10, pad=7)
        ax.set_xticks(range(3), column_labels)
        ax.set_yticks(range(4), [case["label"] for case in cases])
        ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, 4, 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=1.2)
        ax.tick_params(which="both", length=0, pad=4)
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.suptitle("Hard origin → final-jet association", x=0.29, y=0.96, ha="left", fontsize=12.5, fontweight="semibold")
    cax = fig.add_axes([0.985, 0.25, 0.014, 0.48])
    cb = fig.colorbar(mesh, cax=cax)
    cb.set_label("Fraction [%]", fontsize=8.5)
    cb.ax.tick_params(length=0, labelsize=7.8)
    cb.outline.set_visible(False)
    save(fig, out / "hard_origin", "association_matrix")
    made.append("association_matrix")

    # Fixed hard-role transfer SF: only the expected q/b-associated subset and inclusive.
    hard_sf = tables["hard_integrated_sf"]
    role_specs = (
        ("tt_mu_wprobe|W_light_quark|light", "W→u/d/s", "W light quark"),
        ("tt_mu_wprobe|W_charm|c", "W→c", "W charm"),
        ("tt_e_blep|top_b_matched|b", "top-b", "top-b"),
    )
    selected = []
    for subset, label, _role in role_specs:
        for origin in ("inclusive", "quark-associated"):
            found = [r for r in hard_sf if r["subset"] == subset and r["origin"] == origin]
            if len(found) != len(RANKS):
                raise ValueError(f"hard-role integrated SF rows missing for {subset} {origin}")
            selected.extend((r, label, origin) for r in found)
    role_limits = {}
    for subset, label, _role in role_specs:
        points = [r for r, this_label, _origin in selected if this_label == label and int(float(r["valid_cells"])) == 16]
        extents = []
        for row in points:
            y, error = number(row, "transfer_sf"), number(row, "transfer_sf_error")
            if math.isfinite(y) and math.isfinite(error):
                extents.extend((abs(y - error - 1), abs(y + error - 1)))
        span = max(0.05, max(extents, default=0.0) * 1.15)
        role_limits[label] = (1 - span, 1 + span)
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 4.55), sharey=False)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.82, bottom=0.24, wspace=0.22)
    origin_color = {"inclusive": "#596D78", "quark-associated": "#72A18F"}
    origin_marker = {"inclusive": "o", "quark-associated": "D"}
    for ax, (subset, label, _role) in zip(axes, role_specs):
        lo, hi = role_limits[label]
        for origin in ("inclusive", "quark-associated"):
            for row, this_label, this_origin in selected:
                if this_label != label or this_origin != origin:
                    continue
                rank = int(row["rank"])
                y, error = number(row, "transfer_sf"), number(row, "transfer_sf_error")
                valid_cells = int(float(row["valid_cells"]))
                if not math.isfinite(y) or valid_cells == 0:
                    continue
                weak = valid_cells < 16
                within = lo <= y <= hi and (not math.isfinite(error) or lo <= y-error and y+error <= hi)
                if weak and not within:
                    continue
                ax.errorbar([rank - 1 + (-0.08 if origin == "inclusive" else 0.08)], [y],
                            yerr=[error] if math.isfinite(error) else None, fmt=origin_marker[origin], linestyle="none",
                            color=origin_color[origin], markerfacecolor="white" if weak else origin_color[origin],
                            markeredgecolor=origin_color[origin], ecolor=origin_color[origin], elinewidth=0.85,
                            capsize=1.5, markersize=5, alpha=0.65 if weak else 0.95)
                record_value(record, family="fixed_hard_role_sf", figure="fixed_hard_role_sf", population=subset.split("|")[0],
                             flavour=subset.split("|")[-1], origin=origin, rank=rank, pt_low="all", pt_high="all",
                             value=y, error=error, status="VALID" if not weak else "LOW_SUPPORT",
                             source_table="TTBAR_HARD_ROLE_INTEGRATED_SF.csv", drawn=True,
                             omission_reason="" if within else "partial-cell support")
        ax.axhline(1.0, color=REFERENCE, linewidth=0.8, linestyle=(0, (4, 3)))
        ax.grid(axis="y", color=GRID, linewidth=0.65)
        ax.set_xlim(-0.45, 5.45)
        ax.set_ylim(lo, hi)
        ax.set_xticks(range(6), [WPS[r] for r in RANKS], rotation=30, ha="right")
        ax.set_title(label, fontsize=9.5, pad=7)
        ax.tick_params(length=0)
        ax.set_xlabel("PCBT interval")
    axes[0].set_ylabel("Transfer SF")
    handles = [Line2D([0], [0], marker=origin_marker[o], color=origin_color[o], markerfacecolor=origin_color[o],
                      linestyle="none", markersize=5.5, label="Inclusive" if o == "inclusive" else "q/b-associated")
               for o in ("inclusive", "quark-associated")]
    handles.append(Line2D([0], [0], marker="o", color="#68757C", markerfacecolor="white", linestyle="none",
                          markersize=5.5, label="partial support"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.055), ncol=3, frameon=False)
    fig.suptitle("Fixed hard-role transfer SF", x=0.07, y=0.96, ha="left", fontsize=12.5, fontweight="semibold")
    save(fig, out / "hard_origin", "fixed_hard_role_sf")
    made.append("fixed_hard_role_sf")
    return made


def eta_diagnostics(canonical: list[dict], out: Path, record: list[dict]) -> list[str]:
    made = []
    cases = (("light", "Light", 2), ("c", "Charm", 4))
    eta_edges = ((0.0, 0.6), (0.6, 1.2), (1.2, 1.8), (1.8, 2.5))
    for flavour, flabel, rank in cases:
        category = "quark-associated"
        rows = [r for r in canonical if r["truth_flavour"] == flavour and r["origin"] == category and int(r["rank"]) == rank]
        valid_deviations = [abs(number(r, "transfer_sf") - 1) for r in rows if r["support_status"] == SUPPORTED and math.isfinite(number(r, "transfer_sf"))]
        limit = max(0.03, max(valid_deviations, default=0.0) * 1.1)
        norm = TwoSlopeNorm(vmin=1 - limit, vcenter=1.0, vmax=1 + limit)
        fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.4), sharex=True, sharey=True)
        fig.subplots_adjust(left=0.1, right=0.88, top=0.84, bottom=0.12, wspace=0.16, hspace=0.2)
        mesh = None
        for ax, pop in zip(axes.flat, POPS):
            values = np.full((len(eta_edges), len(PT)), np.nan)
            states = np.full(values.shape, "", dtype=object)
            chosen = [r for r in rows if r["probe_population"] == pop]
            for row in chosen:
                i = next(i for i, (lo, _hi) in enumerate(eta_edges) if float(row["eta_low"]) == lo)
                j = next(i for i, (lo, _hi) in enumerate(PT) if float(row["pt_low"]) == lo)
                values[i, j] = number(row, "transfer_sf")
                states[i, j] = row["support_status"]
            strong = (states == SUPPORTED) & np.isfinite(values)
            mesh = ax.imshow(np.ma.masked_where(~strong, values), origin="upper", cmap=RATIO_CMAP, norm=norm, aspect="auto")
            for yi in range(len(eta_edges)):
                for xi in range(len(PT)):
                    value, status = values[yi, xi], states[yi, xi]
                    if status in WEAK_STATUSES and math.isfinite(value):
                        ax.add_patch(Rectangle((xi-.5, yi-.5), 1, 1, facecolor=WEAK_FACE, edgecolor="white", linewidth=1.0))
                        ax.text(xi, yi, f"{value:.2f}", ha="center", va="center", fontsize=7.2, color="#78848A")
                    elif status == SUPPORTED and math.isfinite(value):
                        ax.text(xi, yi, f"{value:.2f}", ha="center", va="center", fontsize=7.2, color=TEXT)
                    if math.isfinite(value) and status in ({SUPPORTED} | WEAK_STATUSES):
                        record.append({
                            "family": "diagnostics_eta", "figure": f"{flavour_file(flavour)}_{wp_stem(rank)}_q_associated",
                            "population": pop, "truth_flavour": flavour, "origin": category, "rank": rank,
                            "pt_low": PT[xi][0], "pt_high": PT[xi][1], "eta_low": eta_edges[yi][0], "eta_high": eta_edges[yi][1],
                            "generator": "", "value": value, "error": number(next(r for r in chosen
                                if float(r["eta_low"]) == eta_edges[yi][0] and float(r["pt_low"]) == PT[xi][0]), "transfer_sf_error"),
                            "status": status, "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv", "drawn": 1, "omission_reason": "",
                        })
            ax.set_title(POP_LABEL[pop], fontsize=9.2, pad=6)
            ax.set_xticks(range(4), PT_LABELS)
            ax.set_yticks(range(4), [f"{lo:.1f}–{hi:.1f}" for lo, hi in eta_edges])
            ax.set_xticks(np.arange(-.5, 4, 1), minor=True)
            ax.set_yticks(np.arange(-.5, 4, 1), minor=True)
            ax.grid(which="minor", color="white", linewidth=1.1)
            ax.tick_params(which="both", length=0, pad=3)
            for spine in ax.spines.values():
                spine.set_visible(False)
        fig.supxlabel("Probe pT [GeV]", y=0.025, fontsize=9)
        fig.supylabel("|η| interval", x=0.025, fontsize=9)
        cax = fig.add_axes([0.92, 0.22, 0.018, 0.5])
        cb = fig.colorbar(mesh, cax=cax)
        cb.set_label("Transfer SF", fontsize=8.5)
        cb.ax.tick_params(length=0, labelsize=7.8)
        cb.outline.set_visible(False)
        fig.suptitle(f"{flabel} — PCBT {WPS[rank]} — q-associated", x=0.1, y=0.96, ha="left",
                     fontsize=12.2, fontweight="semibold")
        save(fig, out / "diagnostics_eta", f"{flavour_file(flavour)}_{wp_stem(rank)}_q_associated")
        made.append(f"{flavour_file(flavour)}_{wp_stem(rank)}_q_associated")
    return made


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_validation(out: Path, metrics: dict, plotted: list[dict], omissions: list[dict], limits: dict, sf_rows: list[dict],
                     counts: dict, data: dict) -> None:
    out.mkdir(parents=True, exist_ok=True)
    png_counts = {
        "composition": len(list((out / "composition").glob("*.png"))),
        "headline_sf": len(list((out / "headline_sf").glob("*.png"))),
        "region_split": len(list((out / "region_split").rglob("*.png"))),
        "ratio_summary": len(list((out / "ratio_summary").glob("*.png"))),
    }
    expected = {"composition": 6, "headline_sf": 18, "region_split": 54, "ratio_summary": 9}
    for family, value in expected.items():
        if png_counts[family] != value:
            raise ValueError(f"expected {value} {family} PNG figures, found {png_counts[family]}")
        pdf_count = len(list((out / family).rglob("*.pdf")))
        if pdf_count != value:
            raise ValueError(f"expected {value} {family} PDF figures, found {pdf_count}")
    hard_count = len(list((out / "hard_origin").glob("*.png")))
    eta_count = len(list((out / "diagnostics_eta").glob("*.png")))
    if hard_count != 2 or eta_count != 2:
        raise ValueError(f"expected two hard-origin and two eta diagnostic figures; found {hard_count} and {eta_count}")
    if counts["headline"] != 18 or counts["region"] != 54 or counts["ratio"] != 9:
        raise ValueError(f"figure generator count mismatch: {counts}")

    drawn_regions = {
        (row["truth_flavour"], int(row["rank"]), row["origin"], row["population"])
        for row in plotted if row["family"] == "region_split" and row["drawn"]
    }
    region_coverage = 0
    for flavour, _label, _filename in FLAVOURS:
        for rank in RANKS:
            for origin, _origin_label, _origin_file in ASSOCIATIONS:
                for pop in POPS:
                    has_supported_value = any(
                        row["probe_population"] == pop and row["truth_flavour"] == flavour
                        and int(row["rank"]) == rank and row["origin"] == origin
                        and row["support_status"] == SUPPORTED and math.isfinite(number(row, "transfer_sf"))
                        for row in sf_rows
                    )
                    if has_supported_value:
                        region_coverage += 1
                        if (flavour, rank, origin, pop) not in drawn_regions:
                            raise ValueError(f"region plot omits supported {pop} values for {flavour}, WP {rank}, {origin}")
    metrics["region_population_coverage"] = f"all {region_coverage} supported population/category combinations appear in the single-panel region figures"

    raw_drawn = {
        (row["family"], row["truth_flavour"], int(row["rank"]), row["origin"], row["population"],
         float(row["pt_low"]), float(row["pt_high"]))
        for row in plotted if row["family"] in ("headline_sf", "region_split") and row["drawn"]
    }
    raw_cells_checked = 0
    for source in sf_rows:
        if source["origin"] not in {item[0] for item in ASSOCIATIONS}:
            continue
        pop_families = (("headline_sf", ("tt_combined", "zll_leading")), ("region_split", POPS))
        for family, populations in pop_families:
            if source["probe_population"] not in populations:
                continue
            key = (family, source["truth_flavour"], int(source["rank"]), source["origin"], source["probe_population"],
                   float(source["pt_low"]), float(source["pt_high"]))
            drawable = source["support_status"] in ({SUPPORTED} | WEAK_STATUSES) and math.isfinite(number(source, "transfer_sf"))
            if source["support_status"] == SUPPORTED and drawable and key not in raw_drawn:
                raise ValueError(f"supported raw SF is absent from {family}: {key}")
            if source["support_status"] in INVALID_STATUSES and key in raw_drawn:
                raise ValueError(f"invalid raw SF cell was drawn: {key}")
            raw_cells_checked += 1
    metrics["raw_support_mask"] = f"checked {raw_cells_checked} raw SF cells; supported values are present and invalid values are absent"

    ratio_drawn = {
        (row["truth_flavour"], row["origin"], row["population"], int(row["rank"]),
         float(row["pt_low"]), float(row["pt_high"]))
        for row in plotted if row["family"] == "ratio_summary" and row["drawn"]
    }
    ratio_invalid = 0
    for source in data["ratios"]:
        if source["origin"] not in {item[0] for item in ASSOCIATIONS}:
            continue
        key = (source["truth_flavour"], source["origin"], source["probe_population"], int(source["rank"]),
               float(source["pt_low"]), float(source["pt_high"]))
        drawable = source["status"] in ({SUPPORTED} | WEAK_STATUSES) and math.isfinite(number(source, "percent_from_unity"))
        if drawable and key not in ratio_drawn:
            raise ValueError(f"supported ratio cell is absent from its heatmap: {key}")
        if not drawable:
            ratio_invalid += 1
            if key in ratio_drawn:
                raise ValueError(f"invalid ratio cell was drawn: {key}")
    metrics["ratio_support_mask"] = f"all supported ratio cells are drawn; {ratio_invalid} invalid/non-finite ratio cells are blank"

    for row in sf_rows:
        if row["origin"] in {item[0] for item in ASSOCIATIONS} and row["support_status"] == SUPPORTED and math.isfinite(number(row, "transfer_sf")):
            lo, hi = limits[(row["truth_flavour"], int(row["rank"]), row["origin"])]
            y, error = number(row, "transfer_sf"), number(row, "transfer_sf_error")
            if not math.isfinite(error) or y - error < lo - 1e-12 or y + error > hi + 1e-12:
                raise ValueError(f"supported SF point/error is clipped: {row}")
    if any(row["status"] == SUPPORTED and row["drawn"] == 0 for row in plotted if row["family"] in ("headline_sf", "region_split")):
        raise ValueError("a supported raw-SF point was omitted")
    if any(row["status"] in INVALID_STATUSES and row["drawn"] for row in plotted):
        raise ValueError("an invalid cell was drawn")
    if any(row["status"] == "VALID" and not row["drawn"] for row in plotted if row["family"] in ("headline_sf", "region_split")):
        raise ValueError("a supported point was not drawn")

    csv_rows = []
    for key, value in metrics.items():
        csv_rows.append({"check": key, "result": "PASS", "details": value})
    csv_rows.extend([
        {"check": "figure_counts", "result": "PASS", "details": f"composition={png_counts['composition']}; headline={png_counts['headline_sf']}; region={png_counts['region_split']}; ratio={png_counts['ratio_summary']}"},
        {"check": "supported_raw_sf_clipping", "result": "PASS", "details": "every VALID pT-integrated SF error extent is inside its flavour/WP/association axis"},
        {"check": "low_support_axis_policy", "result": "PASS", "details": f"axis limits use VALID points only; {len(omissions)} low-support rows omitted from primary axes and listed under diagnostics_fullrange"},
        {"check": "invalid_cells", "result": "PASS", "details": "invalid SF and ratio cells remain blank; no invalid cell is drawn as zero"},
        {"check": "heavy_production", "result": "PASS", "details": "CSV-only presentation; no FastFrames, truth extraction or fit production run"},
    ])
    write_csv(out / "VALIDATION.csv", csv_rows)
    text_lines = [
        "Run-3 flavour-origin final_v3 validation",
        f"pT bins: {', '.join(PT_LABELS)} GeV",
        f"PNG/PDF figure pairs: composition {png_counts['composition']}; headline SF {png_counts['headline_sf']}; region split {png_counts['region_split']}; ratio summary {png_counts['ratio_summary']}; hard origin {hard_count}; eta diagnostics {eta_count}",
        f"Primary y axes use VALID points only and contain every VALID SF ± uncertainty; omitted low-support points: {len(omissions)} (see diagnostics_fullrange/OMITTED_LOW_SUPPORT.csv).",
        "Invalid cells are blank. Ratio cells use matched common pT edges. Composition q/g/other fractions close to one.",
        "SF and ratio values were checked against validated CSV tables; eta-integrated SFs were independently reconstructed from primitive yields and event-cluster moments.",
        "No FastFrames, truth extraction, fit, or other analysis production was run.",
        "",
        "Checks:",
    ]
    text_lines.extend(f"- {key}: {value}" for key, value in metrics.items())
    (out / "VALIDATION.txt").write_text("\n".join(text_lines) + "\n")


def make_prototype(tables: dict, checks: dict, out: Path) -> None:
    rows, limits = tables["sf"], build_limits(tables["sf"])
    record, omissions = [], []
    for flavour, flabel, _file in FLAVOURS:
        rank = {"light": 2, "c": 4, "b": 6}[flavour]
        raw_figure(rows, out, record, omissions, limits, flavour, flabel, rank, None, True)
        for origin, _label, _file2 in ASSOCIATIONS:
            raw_figure(rows, out, record, omissions, limits, flavour, flabel, rank, origin, False)
    write_csv(out / "PLOTTED_VALUES.csv", record)
    write_csv(out / "diagnostics_fullrange" / "OMITTED_LOW_SUPPORT.csv", omissions)
    print(f"prototype saved to {out} ({len(record)} displayed/omitted raw-SF rows)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--hard-results", type=Path, default=HARD_RESULTS)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--prototype", action="store_true", help="write only the three visual stress cases")
    args = parser.parse_args()

    clean_style()
    tables = load_tables(args.results, args.hard_results)
    checks = validate_inputs(tables)
    if args.prototype:
        make_prototype(tables, checks, args.output)
        return

    out = args.output
    plotted, omissions = [], []
    sf_rows = tables["sf"]
    limits = build_limits(sf_rows)

    composition_names = composition_figures(checks, out, plotted)
    headline_count = 0
    region_count = 0
    for flavour, flabel, _file in FLAVOURS:
        for rank in RANKS:
            raw_figure(sf_rows, out, plotted, omissions, limits, flavour, flabel, rank, None, True)
            headline_count += 1
            for origin, _label, _file2 in ASSOCIATIONS:
                raw_figure(sf_rows, out, plotted, omissions, limits, flavour, flabel, rank, origin, False)
                region_count += 1
    ratio_names = ratio_summary(tables["ratios"], out, plotted)
    hard_names = hard_origin_figures(tables, out, plotted)
    eta_names = eta_diagnostics(checks["canonical"], out, plotted)

    write_csv(out / "PLOTTED_VALUES.csv", plotted)
    write_csv(out / "diagnostics_fullrange" / "OMITTED_LOW_SUPPORT.csv", omissions)
    write_validation(out, checks["metrics"], plotted, omissions, limits, sf_rows,
                     {"headline": headline_count, "region": region_count, "ratio": len(ratio_names)}, tables)
    print(f"saved {len(composition_names)} composition, {headline_count} headline, {region_count} region, "
          f"{len(ratio_names)} ratio, {len(hard_names)} hard-origin and {len(eta_names)} eta-diagnostic figures under {out}")


if __name__ == "__main__":
    main()
