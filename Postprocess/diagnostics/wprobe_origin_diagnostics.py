"""Exact HyPER W-pair origin diagnostics from the compact MC THnSparse parent."""

from __future__ import annotations

from array import array
import argparse
import csv
from dataclasses import dataclass
import math
from pathlib import Path

from diagnostics.schemas import WPROBE_ORIGIN, W_AMBIGUITY_REASONS, W_PRIMARY_ORIGINS
from selection_catalogue import DIAGNOSTIC_SELECTIONS, diagnostic_selection


REGION = "Muon_basic_final_HyPER_WOriginDiagnostics"
AXES = (
    "jet_W1_HyPER_pt_origin", "jet_W2_HyPER_pt_origin",
    "jet_W1_HyPER_flavour_origin", "jet_W2_HyPER_flavour_origin",
    "wprobe_W_daughter_match_count", "wprobe_primary_origin",
    "wprobe_leptonic_top_b_in_W", "wprobe_hadronic_top_b_in_W",
    "wprobe_additional_b_in_W", "wprobe_additional_c_in_W",
)
ORIGINS = W_PRIMARY_ORIGINS
RAW_W_PAIRS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
SV_STATE_AXES = (
    "jet_W1_HyPER_pt_origin", "jet_W2_HyPER_pt_origin",
    "jet_W1_HyPER_flavour_origin", "jet_W2_HyPER_flavour_origin",
    "wprobe_W1_pcbt_rank", "wprobe_W2_pcbt_rank",
    "wprobe_primary_origin", "wprobe_sv_state",
)
SV_STATES = {0: "both_valid", 1: "W1_only", 2: "W2_only", 3: "neither"}


def _semantic_pt_axes(pair: str) -> tuple[str, str]:
    if pair in {"lc", "cl"}:
        return "charm_pt", "light_pt"
    if pair in {"lb", "bl"}:
        return "bottom_pt", "light_pt"
    return "leading_pt", "subleading_pt"


@dataclass(slots=True)
class Yield:
    sumw: float = 0.0
    sumw2: float = 0.0

    def add(self, weight: float, variance: float) -> None:
        if not math.isfinite(weight) or not math.isfinite(variance) or variance < 0:
            raise RuntimeError(f"Invalid W-origin Sumw/Sumw2: {weight}, {variance}")
        self.sumw += weight
        self.sumw2 += variance

    @property
    def neff(self):
        return self.sumw**2 / self.sumw2 if self.sumw2 > 0 else 0.0


def _parent_name() -> str:
    return "hist_nd_" + "_vs_".join(AXES) + "_" + REGION


def read_cells(path: Path):
    import ROOT
    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open W-origin input: {path}")
    key = f"NOSYS/{REGION}/{_parent_name()}"
    parent = source.Get(key)
    if not parent or not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != len(AXES):
        source.Close()
        raise RuntimeError(f"Missing exact 10D W-origin parent {key} in {path}")
    coordinates = array("i", [0] * len(AXES))
    cells = []
    try:
        for linear in range(int(parent.GetNbins())):
            weight = float(parent.GetBinContent(linear, coordinates))
            variance = float(parent.GetBinError2(linear))
            values = tuple(
                float(parent.GetAxis(i).GetBinCenter(coordinate))
                for i, coordinate in enumerate(coordinates)
            )
            lows = tuple(float(parent.GetAxis(i).GetBinLowEdge(coordinates[i])) for i in (0, 1))
            highs = tuple(float(parent.GetAxis(i).GetBinUpEdge(coordinates[i])) for i in (0, 1))
            cells.append((values, lows, highs, weight, variance))
    finally:
        parent.Delete()
        source.Close()
    return cells


def read_matrix_cells(path: Path):
    """Read the exact low-dimensional schema used for rank selections."""
    import ROOT
    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open W-origin input: {path}")
    key = WPROBE_ORIGIN.root_key()
    parent = source.Get(key)
    if not parent or not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != WPROBE_ORIGIN.ndim:
        source.Close()
        raise RuntimeError(
            f"Missing exact {WPROBE_ORIGIN.ndim}D schema-v{WPROBE_ORIGIN.version} "
            f"W-origin parent {key} in {path}"
        )
    coordinates = array("i", [0] * WPROBE_ORIGIN.ndim)
    cells = []
    try:
        for linear in range(int(parent.GetNbins())):
            weight = float(parent.GetBinContent(linear, coordinates))
            variance = float(parent.GetBinError2(linear))
            if not math.isfinite(weight) or not math.isfinite(variance) or variance < 0:
                raise RuntimeError(f"Invalid W-origin sparse cell {linear} in {path}:{key}")
            values = tuple(
                float(parent.GetAxis(i).GetBinCenter(coordinate))
                for i, coordinate in enumerate(coordinates)
            )
            lows = tuple(
                float(parent.GetAxis(i).GetBinLowEdge(coordinates[i]))
                for i in (WPROBE_ORIGIN.axis_index("leading_pt"), WPROBE_ORIGIN.axis_index("subleading_pt"))
            )
            highs = tuple(
                float(parent.GetAxis(i).GetBinUpEdge(coordinates[i]))
                for i in (WPROBE_ORIGIN.axis_index("leading_pt"), WPROBE_ORIGIN.axis_index("subleading_pt"))
            )
            cells.append((values, lows, highs, weight, variance))
    finally:
        parent.Delete()
        source.Close()
    return cells


def read_sv_state_cells(path: Path):
    """Read the direct SV-validity state correlated with exact W origin."""
    import ROOT
    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open W-origin input: {path}")
    name = "hist_nd_" + "_vs_".join(SV_STATE_AXES) + "_" + REGION
    key = f"NOSYS/{REGION}/{name}"
    parent = source.Get(key)
    if not parent or not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != len(SV_STATE_AXES):
        source.Close()
        raise RuntimeError(f"Missing exact {len(SV_STATE_AXES)}D W SV-state parent {key} in {path}")
    coordinates = array("i", [0] * len(SV_STATE_AXES))
    rows = []
    try:
        for linear in range(int(parent.GetNbins())):
            weight = float(parent.GetBinContent(linear, coordinates))
            variance = float(parent.GetBinError2(linear))
            if not math.isfinite(weight) or not math.isfinite(variance) or variance < 0:
                raise RuntimeError(f"Invalid W SV-state sparse cell {linear} in {path}:{key}")
            values = tuple(float(parent.GetAxis(i).GetBinCenter(coordinates[i])) for i in range(len(SV_STATE_AXES)))
            lows = tuple(float(parent.GetAxis(i).GetBinLowEdge(coordinates[i])) for i in (0, 1))
            highs = tuple(float(parent.GetAxis(i).GetBinUpEdge(coordinates[i])) for i in (0, 1))
            rows.append((values, lows, highs, weight, variance))
    finally:
        parent.Delete()
        source.Close()
    return rows


def build_sv_state_diagnostics(paths: dict[str, Path], output_dir: Path) -> dict:
    totals: dict[tuple, Yield] = {}
    states: dict[tuple, Yield] = {}
    rows = []
    for sample, path in paths.items():
        for values, lows, highs, weight, variance in read_sv_state_cells(path):
            pair = _flavour(values[2]) + _flavour(values[3])
            key = (
                sample, pair, lows[0], highs[0], lows[1], highs[1],
                round(values[4]), round(values[5]), round(values[6]), round(values[7]),
            )
            base = key[:-1]
            totals.setdefault(base, Yield()).add(weight, variance)
            states.setdefault(key, Yield()).add(weight, variance)
    for key in sorted(states):
        sample, pair, w1lo, w1hi, w2lo, w2hi, rank1, rank2, origin, state = key
        item, total = states[key], totals[key[:-1]]
        rows.append({
            "sample": sample, "flavour_pair": pair,
            "W1_pT": f"{w1lo:g}-{w1hi:g}", "W2_pT": f"{w2lo:g}-{w2hi:g}",
            "W1_pcbt_rank": rank1, "W2_pcbt_rank": rank2,
            "origin": ORIGINS.get(origin, str(origin)),
            "sv_state": SV_STATES.get(state, str(state)),
            "sumw": item.sumw, "sumw2": item.sumw2, "effective_entries": item.neff,
            "fraction_in_origin_cell": _fraction(item, total),
        })
    _write(output_dir / "wprobe_sv_state_by_origin.csv", rows)
    _plot_sv_state_summary(output_dir / "wprobe_sv_state_by_flavour.png", rows)
    return {"rows": len(rows), "states": SV_STATES}


def _plot_sv_state_summary(path: Path, rows: list[dict]) -> None:
    """Show the four physical SV-validity states without connecting categories."""
    import matplotlib.pyplot as plt

    pairs = RAW_W_PAIRS
    states = tuple(SV_STATES.values())
    totals: dict[tuple[str, str], float] = {}
    state_yields: dict[tuple[str, str, str], float] = {}
    for row in rows:
        pair = row["flavour_pair"]
        sample = row["sample"]
        state = row["sv_state"]
        weight = float(row["sumw"])
        totals[(sample, pair)] = totals.get((sample, pair), 0.0) + weight
        key = sample, pair, state
        state_yields[key] = state_yields.get(key, 0.0) + weight

    fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    for ax, sample in zip(axes, ("nominal", "alternative"), strict=True):
        bottoms = [0.0] * len(pairs)
        for state in states:
            fractions = []
            for pair in pairs:
                denominator = totals.get((sample, pair), 0.0)
                fractions.append(
                    state_yields.get((sample, pair, state), 0.0) / denominator
                    if denominator else 0.0
                )
            ax.bar(range(len(pairs)), fractions, bottom=bottoms, label=state)
            bottoms = [left + value for left, value in zip(bottoms, fractions, strict=True)]
        ax.set_ylim(0, 1)
        ax.set_ylabel("fraction")
        ax.set_title(sample)
    axes[0].legend(ncol=4, fontsize=8)
    axes[-1].set_xticks(range(len(pairs)), pairs)
    axes[-1].set_xlabel("ordered reconstructed W truth-flavour pair")
    fig.suptitle("W secondary-vertex reconstruction state")
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _flavour(value: float) -> str:
    code = round(value)
    return "c" if code == 4 else "b" if code == 5 else "l"


def _key(values, lows, highs):
    pair = _flavour(values[2]) + _flavour(values[3])
    if pair not in RAW_W_PAIRS:
        raise RuntimeError(f"Unregistered raw W pair {pair}")
    return pair, lows[0], highs[0], lows[1], highs[1]


def _write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty W-origin table {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _fraction(num: Yield, den: Yield):
    return num.sumw / den.sumw if den.sumw != 0 else ""


def _aggregate(cells):
    totals = {}
    matches = {}
    origins = {}
    flags = {}
    for values, lows, highs, weight, variance in cells:
        key = _key(values, lows, highs)
        totals.setdefault(key, Yield()).add(weight, variance)
        match = round(values[4])
        matches.setdefault((key, match), Yield()).add(weight, variance)
        origin = round(values[5])
        origins.setdefault((key, origin), Yield()).add(weight, variance)
        for name, index in (
            ("leptonic_top_b_in_W", 6), ("hadronic_top_b_in_W", 7),
            ("additional_b_in_W", 8), ("additional_c_in_W", 9),
        ):
            if values[index] > 0.5:
                flags.setdefault((key, name), Yield()).add(weight, variance)
    return totals, matches, origins, flags


def _cell_fields(key):
    pair, llo, lhi, slo, shi = key
    axis1, axis2 = _semantic_pt_axes(pair)
    if pair in {"lc", "lb"}:
        semantic = (slo, shi, llo, lhi)
    else:
        semantic = (llo, lhi, slo, shi)
    return {
        "raw_pair": pair,
        "leading_pt_low": llo, "leading_pt_high": lhi,
        "subleading_pt_low": slo, "subleading_pt_high": shi,
        "semantic_axis_1": axis1, "semantic_axis_1_low": semantic[0],
        "semantic_axis_1_high": semantic[1], "semantic_axis_2": axis2,
        "semantic_axis_2_low": semantic[2], "semantic_axis_2_high": semantic[3],
    }


def _make_plots(output_dir: Path, yield_rows, match_rows, origin_rows, migration_rows):
    import matplotlib.pyplot as plt
    output_dir.mkdir(parents=True, exist_ok=True)

    def bar(path, rows, label_key, value_key, title, ylabel):
        labels = [str(row[label_key]) for row in rows]
        values = [float(row[value_key]) if row[value_key] != "" else 0.0 for row in rows]
        fig, ax = plt.subplots(figsize=(max(7, len(labels) * 0.42), 4.8))
        ax.bar(range(len(labels)), values)
        ax.set_xticks(range(len(labels)), labels, rotation=60, ha="right")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        fig.tight_layout()
        fig.savefig(output_dir / path, dpi=160)
        plt.close(fig)

    nominal_pairs = [row for row in yield_rows if row["sample"] == "nominal"]
    bar("wprobe_flavour_pair_vs_pt.png", nominal_pairs, "cell", "sumw",
        "Nominal W-pair yield by native pT cell", "weighted yield")
    both = [r for r in match_rows if r["sample"] == "nominal" and r["match_category"] == "both"]
    bar("wprobe_exact_match_fraction_vs_pt.png", both, "cell", "fraction",
        "Exact hadronic-W match fraction", "fraction")
    nominal_origins = [r for r in origin_rows if r["sample"] == "nominal"]
    bar("wprobe_wrong_jet_origin.png", nominal_origins, "origin", "fraction",
        "Exclusive W-pair origins", "fraction")
    bar("wprobe_alt_over_nominal_maps.png", migration_rows, "cell", "alternative_over_nominal",
        "Alternative / nominal W-pair yields", "ratio")
    lccl = [r for r in migration_rows if r["raw_pair"] in {"lc", "cl"}]
    bar("wprobe_lc_cl_transposed_comparison.png", lccl, "cell", "alternative_over_nominal",
        "lc/cl in charm-light coordinates", "alternative / nominal")
    lbbl = [r for r in migration_rows if r["raw_pair"] in {"lb", "bl"}]
    bar("wprobe_lb_bl_orientation_comparison.png", lbbl, "cell", "alternative_over_nominal",
        "lb/bl in bottom-light coordinates", "alternative / nominal")
    borigin = [r for r in nominal_origins if r["raw_pair"] in {"lb", "bl"} and "b" in r["origin"]]
    bar("wprobe_b_origin_by_orientation.png", borigin, "origin", "fraction",
        "b origin by W-pair orientation", "fraction")
    bar("wprobe_effective_entries.png", nominal_pairs, "cell", "effective_entries",
        "W-pair effective entries", "effective entries")


def _matrix_key(values, lows, highs):
    pair = (
        _flavour(values[WPROBE_ORIGIN.axis_index("w1_flavour")])
        + _flavour(values[WPROBE_ORIGIN.axis_index("w2_flavour")])
    )
    if pair not in RAW_W_PAIRS:
        raise RuntimeError(f"Unregistered raw W pair {pair}")
    return pair, lows[0], highs[0], lows[1], highs[1]


def _ratio_with_subset_error(selected: Yield, complement: Yield):
    total = selected.sumw + complement.sumw
    if total == 0:
        return "", ""
    ratio = selected.sumw / total
    variance = (
        complement.sumw**2 * selected.sumw2
        + selected.sumw**2 * complement.sumw2
    ) / total**4
    return ratio, math.sqrt(max(0.0, variance))


def _plot_origin_matrix(path: Path, rows: list[dict], selection: str, sample: str) -> None:
    import matplotlib.pyplot as plt
    pairs = RAW_W_PAIRS
    origins = tuple(ORIGINS.values())
    matrix = [[0.0 for _ in origins] for _ in pairs]
    for row in rows:
        if row["selection"] == selection and row["sample"] == sample:
            matrix[pairs.index(row["raw_pair"])][origins.index(row["primary_origin"])] += float(row["sumw"])
    fig, ax = plt.subplots(figsize=(11, 6.5))
    image = ax.imshow(matrix, aspect="auto")
    ax.set_xticks(range(len(origins)), origins, rotation=35, ha="right")
    ax.set_yticks(range(len(pairs)), pairs)
    ax.set_xlabel("exclusive exact-origin category")
    ax.set_ylabel("reconstructed W flavour pair")
    ax.set_title(f"{sample}: {selection}")
    fig.colorbar(image, ax=ax, label="weighted yield")
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _plot_rank_outputs(output_dir: Path, retention_rows: list[dict],
                       ambiguity_rows: list[dict]) -> None:
    """Render compact summaries from the same direct rank projections."""
    import matplotlib.pyplot as plt

    def cell_label(row):
        return (
            f'{row["raw_pair"]} '
            f'{row["leading_pt_low"]:g}-{row["leading_pt_high"]:g}/'
            f'{row["subleading_pt_low"]:g}-{row["subleading_pt_high"]:g}'
        )

    for sample in ("nominal", "alternative"):
        rows = [row for row in retention_rows if row["sample"] == sample and row["retention"] != ""]
        fig, ax = plt.subplots(figsize=(max(9, 0.32 * len(rows)), 5.2))
        ax.errorbar(
            range(len(rows)), [float(row["retention"]) for row in rows],
            yerr=[float(row["retention_uncertainty"]) for row in rows], fmt="o", ms=3,
        )
        ax.set_xticks(range(len(rows)), [cell_label(row) for row in rows], rotation=70, ha="right")
        ax.set_ylim(0, 1.05); ax.set_ylabel("WAnti90 / Base")
        ax.set_title(f"{sample} WAnti90 retention by physical W-pair cell")
        fig.tight_layout()
        fig.savefig(output_dir / f"wprobe_wanti90_retention_{sample}.png", dpi=160)
        plt.close(fig)

    alternative = {
        (row["raw_pair"], row["leading_pt_low"], row["leading_pt_high"],
         row["subleading_pt_low"], row["subleading_pt_high"]): row
        for row in retention_rows if row["sample"] == "alternative"
    }
    differences, labels = [], []
    for row in (item for item in retention_rows if item["sample"] == "nominal"):
        key = (row["raw_pair"], row["leading_pt_low"], row["leading_pt_high"],
               row["subleading_pt_low"], row["subleading_pt_high"])
        other = alternative.get(key)
        if other is not None and row["retention"] != "" and other["retention"] != "":
            differences.append(float(other["retention"]) - float(row["retention"]))
            labels.append(cell_label(row))
    fig, ax = plt.subplots(figsize=(max(9, 0.32 * len(labels)), 5.2))
    ax.bar(range(len(labels)), differences); ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(range(len(labels)), labels, rotation=70, ha="right")
    ax.set_ylabel("alternative - nominal retention")
    ax.set_title("Generator difference in WAnti90 retention")
    fig.tight_layout()
    fig.savefig(output_dir / "wprobe_wanti90_retention_generator_difference.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 4.8))
    pairs = RAW_W_PAIRS
    width = 0.38
    for offset, sample in ((-width / 2, "nominal"), (width / 2, "alternative")):
        values = []
        for pair in pairs:
            selected = sum(float(row["wanti90_sumw"]) for row in retention_rows
                           if row["sample"] == sample and row["raw_pair"] == pair)
            base = sum(float(row["base_sumw"]) for row in retention_rows
                       if row["sample"] == sample and row["raw_pair"] == pair)
            values.append(selected / base if base else 0.0)
        ax.bar([index + offset for index in range(len(pairs))], values, width, label=sample)
    ax.set_xticks(range(len(pairs)), pairs); ax.set_ylim(0, 1.05)
    ax.set_ylabel("integrated WAnti90 / Base"); ax.legend()
    ax.set_title("WAnti90 retention integrated by reconstructed flavour pair")
    fig.tight_layout(); fig.savefig(output_dir / "wprobe_wanti90_retention_pair_summary.png", dpi=160)
    plt.close(fig)

    for filename, selection, grouping, title in (
        ("wprobe_ambiguity_reason_fractions.png", "Base", "ambiguity_reason", "Base ambiguity reasons"),
        ("wprobe_ambiguity_by_pair.png", "Base", "raw_pair", "Base ambiguity by pair"),
        ("wprobe_ambiguity_Base_vs_WAnti90.png", None, "selection", "Ambiguity: Base versus WAnti90"),
        ("wprobe_ambiguity_nominal_vs_alternative.png", "Base", "sample", "Base ambiguity by generator"),
    ):
        selected = [row for row in ambiguity_rows if selection is None or row["selection"] == selection]
        sums = {}
        for row in selected:
            sums[row[grouping]] = sums.get(row[grouping], 0.0) + float(row["sumw"])
        labels = list(sums)
        fig, ax = plt.subplots(figsize=(max(7, 0.7 * len(labels)), 4.8))
        ax.bar(range(len(labels)), [sums[label] for label in labels])
        ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right")
        ax.set_ylabel("weighted ambiguous yield"); ax.set_title(title)
        fig.tight_layout(); fig.savefig(output_dir / filename, dpi=160); plt.close(fig)


def _build_modelling_ranking(output_dir: Path, yield_rows: list[dict],
                             retention_rows: list[dict], residual_path: Path | None) -> int:
    """Combine origin quality with the already-generated factorisation residuals."""
    residuals = {}
    if residual_path is not None:
        if not residual_path.is_file():
            raise FileNotFoundError(f"Missing W-probe factorisation residual table: {residual_path}")
        with residual_path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                key = (
                    row["raw_pair"], float(row["leading_pt_low"]), float(row["leading_pt_high"]),
                    float(row["subleading_pt_low"]), float(row["subleading_pt_high"]),
                )
                residuals[key] = row

    def key(row):
        return (
            row["raw_pair"], float(row["leading_pt_low"]), float(row["leading_pt_high"]),
            float(row["subleading_pt_low"]), float(row["subleading_pt_high"]),
        )

    indexed = {
        (row["sample"], row["selection"], key(row), row["primary_origin"]): row
        for row in yield_rows
    }
    ret = {(row["sample"], key(row)): row for row in retention_rows}
    rows = []
    origins = tuple(ORIGINS.values())
    cells = sorted({key(row) for row in yield_rows if row["selection"] == "Base"})
    for cell in cells:
        nominal_total = sum(float(indexed.get(("nominal", "Base", cell, origin), {"sumw": 0})["sumw"])
                            for origin in origins)
        alternative_total = sum(float(indexed.get(("alternative", "Base", cell, origin), {"sumw": 0})["sumw"])
                                for origin in origins)
        exact = float(indexed.get(("nominal", "Base", cell, "both_W_daughters"), {"sumw": 0})["sumw"])
        ambiguous = float(indexed.get(("nominal", "Base", cell, "ambiguous"), {"sumw": 0})["sumw"])
        residual = residuals.get(cell, {})
        residual_value = float(residual["residual"]) if residual else math.nan
        residual_unc = float(residual["statistical_uncertainty"]) if residual else math.nan
        for origin in origins:
            nominal = indexed.get(("nominal", "Base", cell, origin), {"sumw": 0.0, "sumw2": 0.0, "effective_entries": 0.0})
            alternative = indexed.get(("alternative", "Base", cell, origin), {"sumw": 0.0, "sumw2": 0.0, "effective_entries": 0.0})
            nominal_sumw = float(nominal["sumw"])
            alt_sumw = float(alternative["sumw"])
            generator_ratio = alt_sumw / nominal_sumw if nominal_sumw != 0 else ""
            if nominal_total == 0 or float(nominal.get("effective_entries", 0)) < 10:
                quality = "statistically_weak"
            elif origin == "ambiguous" or ambiguous / nominal_total > 0.5:
                quality = "ambiguity_dominated"
            elif origin != "both_W_daughters" and exact / nominal_total < 0.5:
                quality = "wrong_assignment_dominated"
            elif generator_ratio != "" and abs(generator_ratio - 1.0) > 0.2:
                quality = "generator_dependent"
            else:
                quality = "well_modelled_useful"
            rows.append({
                "raw_pair": cell[0], "leading_pt_low": cell[1], "leading_pt_high": cell[2],
                "subleading_pt_low": cell[3], "subleading_pt_high": cell[4],
                "primary_origin": origin, "nominal_sumw": nominal_sumw,
                "nominal_sumw2": float(nominal["sumw2"]),
                "nominal_effective_entries": float(nominal.get("effective_entries", 0.0)),
                "alternative_sumw": alt_sumw, "alternative_sumw2": float(alternative["sumw2"]),
                "alternative_effective_entries": float(alternative.get("effective_entries", 0.0)),
                "alternative_over_nominal": generator_ratio,
                "exact_match_fraction": exact / nominal_total if nominal_total else "",
                "ambiguous_fraction": ambiguous / nominal_total if nominal_total else "",
                "wanti90_retention_nominal": ret.get(("nominal", cell), {}).get("retention", ""),
                "wanti90_retention_alternative": ret.get(("alternative", cell), {}).get("retention", ""),
                "factorised_predicted_ratio": residual.get("factorised_predicted_ratio", ""),
                "factorisation_residual": residual.get("residual", ""),
                "factorisation_residual_significance": (
                    residual_value / residual_unc if residual and residual_unc > 0 else ""
                ),
                "quality_classification": quality,
            })
    _write(output_dir / "wprobe_pair_origin_ranking.csv", rows)
    import matplotlib.pyplot as plt
    summary = {}
    for row in rows:
        if row["factorisation_residual_significance"] != "":
            summary[row["raw_pair"]] = max(
                summary.get(row["raw_pair"], 0.0), abs(float(row["factorisation_residual_significance"]))
            )
    fig, ax = plt.subplots(figsize=(8, 4.8))
    labels = list(summary); ax.bar(range(len(labels)), [summary[label] for label in labels])
    ax.set_xticks(range(len(labels)), labels); ax.set_ylabel("max |factorisation residual significance|")
    ax.set_title("W-pair modelling closure summary")
    fig.tight_layout(); fig.savefig(output_dir / "wprobe_pair_origin_closure_summary.png", dpi=160); plt.close(fig)
    return len(rows)


def build_rank_origin_diagnostics(sample_cells: dict[str, list], output_dir: Path,
                                  residual_path: Path | None = None) -> dict:
    """Build direct Base/WAnti90 matrices, retention maps and ambiguity tables."""
    totals = {}
    by_origin = {}
    by_reason = {}
    for sample, cells in sample_cells.items():
        for values, lows, highs, weight, variance in cells:
            rank = values[WPROBE_ORIGIN.axis_index("w_rank")]
            key = _matrix_key(values, lows, highs)
            origin = round(values[WPROBE_ORIGIN.axis_index("primary_origin")])
            reason = round(values[WPROBE_ORIGIN.axis_index("ambiguity_reason")])
            if origin not in ORIGINS or reason not in W_AMBIGUITY_REASONS:
                raise RuntimeError(f"Unknown W-origin codes origin={origin}, ambiguity={reason}")
            if (origin == 7) != (reason != 0):
                raise RuntimeError(
                    f"Ambiguity contract mismatch for {sample}, {key}: origin={origin}, reason={reason}"
                )
            for selection in DIAGNOSTIC_SELECTIONS:
                if not diagnostic_selection(selection).accepts_rank(rank):
                    continue
                totals.setdefault((sample, selection, key), Yield()).add(weight, variance)
                by_origin.setdefault((sample, selection, key, origin), Yield()).add(weight, variance)
                if origin == 7:
                    by_reason.setdefault((sample, selection, key, reason), Yield()).add(weight, variance)

    yield_rows = []
    row_fraction_rows = []
    effective_rows = []
    column_totals = {}
    for (sample, selection, key, origin), item in sorted(by_origin.items()):
        total = totals[(sample, selection, key)]
        fields = _cell_fields(key)
        row = {
            "sample": sample, "selection": selection, **fields,
            "primary_origin": ORIGINS[origin], "sumw": item.sumw,
            "sumw2": item.sumw2, "stat_uncertainty": math.sqrt(item.sumw2),
            "effective_entries": item.neff,
        }
        yield_rows.append(row)
        row_fraction_rows.append({**row, "row_fraction": _fraction(item, total)})
        effective_rows.append(row.copy())
        column_totals.setdefault((sample, selection, origin), Yield()).add(item.sumw, item.sumw2)

    column_fraction_rows = []
    for row in yield_rows:
        origin_code = next(code for code, label in ORIGINS.items() if label == row["primary_origin"])
        denominator = column_totals[(row["sample"], row["selection"], origin_code)]
        column_fraction_rows.append({
            **row,
            "column_fraction": row["sumw"] / denominator.sumw if denominator.sumw != 0 else "",
        })

    retention_rows = []
    for sample in sample_cells:
        keys = sorted({key for candidate, _, key in totals if candidate == sample})
        for key in keys:
            base = totals.get((sample, "Base", key), Yield())
            selected = totals.get((sample, "WAnti90", key), Yield())
            complement = totals.get((sample, "WAnti90Complement", key), Yield())
            retention, uncertainty = _ratio_with_subset_error(selected, complement)
            retention_rows.append({
                "sample": sample, **_cell_fields(key),
                "base_sumw": base.sumw, "base_sumw2": base.sumw2,
                "wanti90_sumw": selected.sumw, "wanti90_sumw2": selected.sumw2,
                "complement_sumw": complement.sumw, "complement_sumw2": complement.sumw2,
                "retention": retention, "retention_uncertainty": uncertainty,
                "base_effective_entries": base.neff,
                "wanti90_effective_entries": selected.neff,
            })
            for field in ("sumw", "sumw2"):
                residual = getattr(base, field) - getattr(selected, field) - getattr(complement, field)
                if not math.isclose(residual, 0.0, rel_tol=1e-10, abs_tol=1e-8):
                    raise RuntimeError(f"W-origin rank closure failed: {sample}, {key}, {field}={residual}")

    ambiguity_rows = []
    for (sample, selection, key, reason), item in sorted(by_reason.items()):
        all_events = totals[(sample, selection, key)]
        ambiguous = by_origin[(sample, selection, key, 7)]
        ambiguity_rows.append({
            "sample": sample, "selection": selection, **_cell_fields(key),
            "ambiguity_reason": W_AMBIGUITY_REASONS[reason],
            "sumw": item.sumw, "sumw2": item.sumw2,
            "effective_entries": item.neff,
            "fraction_of_all": _fraction(item, all_events),
            "fraction_of_ambiguous": _fraction(item, ambiguous),
        })
    for sample, selection, key in totals:
        ambiguous = by_origin.get((sample, selection, key, 7), Yield())
        reasons = [
            value for (candidate, chosen, candidate_key, _), value in by_reason.items()
            if candidate == sample and chosen == selection and candidate_key == key
        ]
        for field in ("sumw", "sumw2"):
            if not math.isclose(
                sum(getattr(value, field) for value in reasons), getattr(ambiguous, field),
                rel_tol=1e-10, abs_tol=1e-8,
            ):
                raise RuntimeError(f"Ambiguity-reason {field} closure failed for {sample}, {selection}, {key}")

    _write(output_dir / "wprobe_pair_origin_yields.csv", yield_rows)
    _write(output_dir / "wprobe_pair_origin_row_fractions.csv", row_fraction_rows)
    _write(output_dir / "wprobe_pair_origin_column_fractions.csv", column_fraction_rows)
    _write(output_dir / "wprobe_pair_origin_effective_entries.csv", effective_rows)
    _write(output_dir / "wprobe_wanti90_retention.csv", retention_rows)
    _write(output_dir / "wprobe_ambiguity_reasons.csv", ambiguity_rows)
    _plot_origin_matrix(output_dir / "wprobe_pair_origin_matrix_Base.png", yield_rows, "Base", "nominal")
    _plot_origin_matrix(output_dir / "wprobe_pair_origin_matrix_WAnti90.png", yield_rows, "WAnti90", "nominal")
    _plot_origin_matrix(output_dir / "wprobe_pair_origin_matrix_comparison.png", yield_rows, "WAnti90", "alternative")
    _plot_rank_outputs(output_dir, retention_rows, ambiguity_rows)
    ranking_rows = _build_modelling_ranking(output_dir, yield_rows, retention_rows, residual_path)
    return {
        "matrix_rows": len(yield_rows), "retention_rows": len(retention_rows),
        "ambiguity_rows": len(ambiguity_rows), "ranking_rows": ranking_rows,
    }


def build(nominal: Path, alternative: Path, output_dir: Path,
          residual_path: Path | None = None):
    sample_cells = {"nominal": read_cells(nominal), "alternative": read_cells(alternative)}
    rank_report = build_rank_origin_diagnostics(
        {"nominal": read_matrix_cells(nominal), "alternative": read_matrix_cells(alternative)},
        output_dir, residual_path,
    )
    all_totals = {}
    yield_rows = []
    match_rows = []
    origin_rows = []
    confusion_rows = []
    effective_rows = []
    for sample, cells in sample_cells.items():
        totals, matches, origins, flags = _aggregate(cells)
        all_totals[sample] = totals
        for key in sorted(totals):
            total = totals[key]
            fields = _cell_fields(key)
            cell = f"{key[0]} lead{key[1]:g}-{key[2]:g} sub{key[3]:g}-{key[4]:g}"
            yield_rows.append({"sample": sample, "cell": cell, **fields,
                               "sumw": total.sumw, "sumw2": total.sumw2,
                               "effective_entries": total.neff})
            effective_rows.append(yield_rows[-1].copy())
            for match_value, label in ((2, "both"), (1, "one"), (0, "none"), (-1, "ambiguous")):
                item = matches.get((key, match_value), Yield())
                match_rows.append({"sample": sample, "cell": cell, **fields,
                                   "match_category": label, "sumw": item.sumw,
                                   "sumw2": item.sumw2, "fraction": _fraction(item, total)})
            for code, label in ORIGINS.items():
                item = origins.get((key, code), Yield())
                row = {"sample": sample, "cell": cell, **fields, "origin": label,
                       "sumw": item.sumw, "sumw2": item.sumw2,
                       "fraction": _fraction(item, total)}
                origin_rows.append(row)
                confusion_rows.append(row.copy())
            for flag in ("leptonic_top_b_in_W", "hadronic_top_b_in_W",
                         "additional_b_in_W", "additional_c_in_W"):
                item = flags.get((key, flag), Yield())
                confusion_rows.append({"sample": sample, "cell": cell, **fields,
                                       "origin": f"flag:{flag}", "sumw": item.sumw,
                                       "sumw2": item.sumw2, "fraction": _fraction(item, total)})

    migration_rows = []
    truth_rows = []
    for key in sorted(set(all_totals["nominal"]) | set(all_totals["alternative"])):
        nominal_yield = all_totals["nominal"].get(key, Yield())
        alternative_yield = all_totals["alternative"].get(key, Yield())
        ratio = alternative_yield.sumw / nominal_yield.sumw if nominal_yield.sumw > 0 else ""
        fields = _cell_fields(key)
        cell = f"{key[0]} lead{key[1]:g}-{key[2]:g} sub{key[3]:g}-{key[4]:g}"
        row = {"cell": cell, **fields, "nominal_sumw": nominal_yield.sumw,
               "nominal_sumw2": nominal_yield.sumw2,
               "alternative_sumw": alternative_yield.sumw,
               "alternative_sumw2": alternative_yield.sumw2,
               "alternative_over_nominal": ratio}
        migration_rows.append(row)
        truth_rows.append(row.copy())

    _write(output_dir / "wprobe_pair_yields.csv", yield_rows)
    _write(output_dir / "wprobe_truth_nf_maps.csv", truth_rows)
    _write(output_dir / "wprobe_exact_match_fractions.csv", match_rows)
    _write(output_dir / "wprobe_origin_confusion.csv", confusion_rows)
    _write(output_dir / "wprobe_generator_migration.csv", migration_rows)
    _write(output_dir / "wprobe_effective_entries.csv", effective_rows)
    _make_plots(output_dir, yield_rows, match_rows, origin_rows, migration_rows)
    sv_state = build_sv_state_diagnostics(
        {"nominal": nominal, "alternative": alternative}, output_dir,
    )
    return {
        "legacy_cells": {sample: len(cells) for sample, cells in sample_cells.items()},
        "rank_origin": rank_report,
        "sv_state": sv_state,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nominal", type=Path, required=True)
    parser.add_argument("--alternative", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--factorisation-residuals", type=Path)
    args = parser.parse_args(argv)
    print(build(args.nominal, args.alternative, args.output_dir, args.factorisation_residuals))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
