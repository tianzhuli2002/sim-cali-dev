"""Continuous electron b-quality diagnostics from compact THnSparse parents."""

from __future__ import annotations

from array import array
import bisect
import csv
from dataclasses import dataclass
import math
from pathlib import Path
from typing import Callable, Iterable


TRUTH_REGION = "Electron_basic_final_HyPER_BQualityDiagnosticsTruth"
RECO_REGION = "Electron_basic_final_HyPER_BQualityDiagnosticsReco"
TRUTH_AXES = (
    "jet_bLep_HyPER_pt", "jet_bHad_HyPER_pt",
    "jet_bLep_HyPER_GN2_quantile", "jet_bHad_HyPER_GN2_quantile",
    "ttbar_b_quality_nJets", "jet_bHad_HyPER_GN2_discriminant",
    "min_W_HyPER_GN2_discriminant", "max_W_HyPER_GN2_discriminant",
    "jet_bLep_HyPER_Flavour", "jet_bHad_HyPER_Flavour",
    "jet_W1_HyPER_Flavour", "jet_W2_HyPER_Flavour",
)
RECO_AXES = TRUTH_AXES[:8]
MULT3_AXES = (
    "jet_bLep_HyPER_pt", "jet_bHad_HyPER_pt", "ttbar_b_quality_nJets",
    "jet_bHad_HyPER_GN2_discriminant", "min_W_HyPER_GN2_discriminant",
    "max_W_HyPER_GN2_discriminant", "ttbar_b_quality_mult3",
    "jet_bLep_HyPER_Flavour",
    "jet_bHad_HyPER_Flavour", "jet_W1_HyPER_Flavour",
    "jet_W2_HyPER_Flavour",
)


def _parent_name(axes: tuple[str, ...], region: str) -> str:
    return "hist_nd_" + "_vs_".join(axes) + "_" + region


@dataclass(frozen=True, slots=True)
class Cell:
    values: tuple[float, ...]
    sumw: float
    sumw2: float
    low_edges: tuple[float, ...] | None = None
    high_edges: tuple[float, ...] | None = None


@dataclass(slots=True)
class Yield:
    sumw: float = 0.0
    sumw2: float = 0.0

    def add(self, cell: Cell) -> None:
        self.sumw += cell.sumw
        self.sumw2 += cell.sumw2

    @property
    def error(self) -> float:
        return math.sqrt(self.sumw2)

    @property
    def n_eff(self) -> float | None:
        if self.sumw == 0 or self.sumw2 <= 0:
            return None
        return self.sumw**2 / self.sumw2


def flavour(value: float) -> str:
    code = round(value)
    return "b" if code == 5 else "c" if code == 4 else "l"


def _ratio(numerator: Yield, denominator: Yield, *, subset: bool = True) -> tuple[float | None, float | None]:
    if denominator.sumw == 0:
        return None, None
    value = numerator.sumw / denominator.sumw
    covariance = numerator.sumw2 if subset else 0.0
    variance = (numerator.sumw2 / denominator.sumw**2
                + numerator.sumw**2 * denominator.sumw2 / denominator.sumw**4
                - 2 * numerator.sumw * covariance / denominator.sumw**3)
    if variance < -1e-10:
        raise RuntimeError(f"Negative propagated weighted-ratio variance {variance}")
    return value, math.sqrt(max(variance, 0.0))


def _read_cells(
    path: Path,
    region: str,
    axes: tuple[str, ...],
    *,
    transforms: dict[int, Callable[[float], float]] | None = None,
    aggregate: bool = False,
    score_groups: dict | None = None,
    pt_edges: tuple[float, ...] | None = None,
    reject_flow_dimensions: set[int] | None = None,
) -> tuple[list[Cell], dict]:
    import ROOT

    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open b-quality diagnostic input: {path}")
    name = _parent_name(axes, region)
    key = f"NOSYS/{region}/{name}"
    parent = source.Get(key)
    if not parent or not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != len(axes):
        source.Close()
        raise RuntimeError(f"Missing {len(axes)}-dimensional THnSparseD {key} in {path}")
    axis_edges = {
        axis_name: tuple(
            float(parent.GetAxis(index).GetBinLowEdge(bin_index))
            for bin_index in range(1, parent.GetAxis(index).GetNbins() + 1)
        ) + (float(parent.GetAxis(index).GetBinUpEdge(parent.GetAxis(index).GetNbins())),)
        for index, axis_name in enumerate(axes)
    }
    axis_centres = tuple(
        tuple(
            float(parent.GetAxis(dimension).GetBinCenter(bin_index))
            for bin_index in range(parent.GetAxis(dimension).GetNbins() + 2)
        )
        for dimension in range(len(axes))
    )
    axis_nbins = tuple(
        int(parent.GetAxis(dimension).GetNbins())
        for dimension in range(len(axes))
    )
    score_low_edges = tuple(
        tuple(
            float(parent.GetAxis(dimension).GetBinLowEdge(bin_index))
            for bin_index in range(parent.GetAxis(dimension).GetNbins() + 2)
        )
        for dimension in range(5, len(axes))
    ) if len(axes) == len(RECO_AXES) else ()
    score_high_edges = tuple(
        tuple(
            float(parent.GetAxis(dimension).GetBinUpEdge(bin_index))
            for bin_index in range(parent.GetAxis(dimension).GetNbins() + 2)
        )
        for dimension in range(5, len(axes))
    ) if len(axes) == len(RECO_AXES) else ()
    coordinates = array("i", [0] * len(axes))
    cells: list[Cell] = []
    accumulated: dict[tuple, list[float]] = {}
    source_filled_cells = 0
    underflow = overflow = invalid = 0.0
    rejected_dimensions = (
        set(range(len(axes)))
        if reject_flow_dimensions is None else set(reject_flow_dimensions)
    )
    try:
        for linear in range(int(parent.GetNbins())):
            weight = float(parent.GetBinContent(linear, coordinates))
            error2 = float(parent.GetBinError2(linear))
            if not math.isfinite(weight) or not math.isfinite(error2) or error2 < 0:
                raise RuntimeError(f"Non-finite sparse bin {linear} in {path}:{key}")
            is_flow = False
            values = []
            cell_score_lows = []
            cell_score_highs = []
            for dimension, coordinate in enumerate(coordinates):
                if coordinate == 0:
                    underflow += weight
                    is_flow |= dimension in rejected_dimensions
                elif coordinate == axis_nbins[dimension] + 1:
                    overflow += weight
                    is_flow |= dimension in rejected_dimensions
                values.append(axis_centres[dimension][coordinate])
                if len(axes) == len(RECO_AXES) and dimension >= 5:
                    cell_score_lows.append(score_low_edges[dimension - 5][coordinate])
                    cell_score_highs.append(score_high_edges[dimension - 5][coordinate])
            if is_flow:
                invalid += weight
                continue
            source_filled_cells += 1
            if score_groups is not None:
                if pt_edges is None or len(axes) != len(RECO_AXES):
                    raise RuntimeError("Reco score accumulation requires RECO_AXES and pT edges")
                for pt, low, high in _pt_labels(values[0], pt_edges):
                    for jets in _jet_labels(values[4]):
                        for variable, index in (
                            ("bHad raw GN2", 5),
                            ("minimum-W raw GN2", 6),
                            ("maximum-W raw GN2", 7),
                        ):
                            key = (
                                pt, low, high, jets, variable,
                                cell_score_lows[index - 5],
                                cell_score_highs[index - 5], values[index],
                            )
                            combined_score = score_groups.setdefault(key, [0.0, 0.0])
                            combined_score[0] += weight
                            combined_score[1] += error2
            if transforms:
                values = [
                    transforms[dimension](value)
                    if dimension in transforms else value
                    for dimension, value in enumerate(values)
                ]
            low_tuple = tuple(cell_score_lows) if cell_score_lows else None
            high_tuple = tuple(cell_score_highs) if cell_score_highs else None
            if aggregate and score_groups is not None:
                low_tuple = high_tuple = None
            if aggregate:
                combined = accumulated.setdefault(
                    (tuple(values), low_tuple, high_tuple), [0.0, 0.0]
                )
                combined[0] += weight
                combined[1] += error2
            else:
                cells.append(Cell(tuple(values), weight, error2, low_tuple, high_tuple))
    finally:
        parent.Delete()
        source.Close()
    if aggregate:
        cells = [
            Cell(values, sums[0], sums[1], low_edges, high_edges)
            for (values, low_edges, high_edges), sums in accumulated.items()
        ]
    report = {
        "source_filled_cells": float(source_filled_cells),
        "retained_cells": float(len(cells)),
        "underflow_sumw": underflow,
        "overflow_sumw": overflow,
        "invalid_or_flow_sumw": invalid,
        "axis_edges": axis_edges,
    }
    return cells, report


def _read_axis_report(path: Path, region: str, axes: tuple[str, ...]) -> dict:
    """Read only parent axes so cross-sample compatibility fails before scans."""
    import ROOT

    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open b-quality diagnostic input: {path}")
    name = _parent_name(axes, region)
    key = f"NOSYS/{region}/{name}"
    parent = source.Get(key)
    try:
        if not parent or not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != len(axes):
            raise RuntimeError(f"Missing {len(axes)}-dimensional THnSparseD {key} in {path}")
        return {
            "axis_edges": {
                axis_name: tuple(
                    float(parent.GetAxis(index).GetBinLowEdge(bin_index))
                    for bin_index in range(1, parent.GetAxis(index).GetNbins() + 1)
                ) + (float(parent.GetAxis(index).GetBinUpEdge(parent.GetAxis(index).GetNbins())),)
                for index, axis_name in enumerate(axes)
            }
        }
    finally:
        if parent:
            parent.Delete()
        source.Close()


def _pt_labels(value: float, edges: tuple[float, ...]) -> tuple[tuple[str, float | None, float | None], ...]:
    result = [("inclusive", None, None)]
    for low, high in zip(edges, edges[1:]):
        if low <= value < high:
            result.append((f"{low:g}-{high:g}", low, high))
    return tuple(result)


def _jet_labels(value: float) -> tuple[str, ...]:
    count = round(value)
    return ("all", str(count)) if count in {4, 5} else ("all",)


def _pcbt_labels(value: float) -> tuple[str, ...]:
    labels = {1: "100", 2: "90", 3: "85", 4: "77", 5: "70", 6: "65"}
    category = labels.get(round(value))
    return ("inclusive", f"PCBT{category}") if category else ("inclusive",)


def _grouped_cells(cells, pt_edges):
    grouped = {}
    for cell in cells:
        for pt, low, high in _pt_labels(cell.values[0], pt_edges):
            for jets in _jet_labels(cell.values[4]):
                for pcbt in _pcbt_labels(cell.values[2]):
                    grouped.setdefault((pt, low, high, jets, pcbt), []).append(cell)
    return grouped


W_TRUTH_PAIRS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
CATEGORY_NAMES = (
    "bLep_b", "bLep_c", "bLep_l", "bHad_b", "bHad_c", "bHad_l",
    "joint_bb", "truth_b_in_W", *(f"W_{pair}" for pair in W_TRUTH_PAIRS),
)


@dataclass(frozen=True)
class TruthSummaryCache:
    grouped: dict[tuple, list[Cell]]
    totals: dict[tuple, Yield]
    current_wp65: dict[tuple, Yield]
    categories: dict[tuple, dict[str, Yield]]

    @classmethod
    def build(cls, cells: list[Cell], pt_edges: tuple[float, ...]):
        grouped = _grouped_cells(cells, pt_edges)
        pt_groups = [("inclusive", None, None)] + [
            (f"{low:g}-{high:g}", low, high)
            for low, high in zip(pt_edges, pt_edges[1:])
        ]
        for pt, low, high in pt_groups:
            for jets in ("all", "4", "5"):
                for pcbt in (
                    "inclusive", "PCBT100", "PCBT90", "PCBT85",
                    "PCBT77", "PCBT70", "PCBT65",
                ):
                    grouped.setdefault((pt, low, high, jets, pcbt), [])
        totals: dict[tuple, Yield] = {}
        current_wp65: dict[tuple, Yield] = {}
        categories: dict[tuple, dict[str, Yield]] = {}
        for key, selected in grouped.items():
            total = Yield()
            wp65 = Yield()
            category_yields = {name: Yield() for name in CATEGORY_NAMES}
            for cell in selected:
                total.add(cell)
                if round(cell.values[3]) == 6:
                    wp65.add(cell)
                for category in _cell_categories(cell):
                    category_yields[category].add(cell)
            totals[key] = total
            current_wp65[key] = wp65
            categories[key] = category_yields
        return cls(grouped, totals, current_wp65, categories)


@dataclass(frozen=True)
class RecoIndex:
    grouped: dict[tuple, list[Cell]]

    @classmethod
    def build(cls, cells: list[Cell], pt_edges: tuple[float, ...]):
        return cls(_grouped_cells(cells, pt_edges))


def _summarise_truth(
    *, cells: list[Cell], selection: Callable[[Cell], bool], sample: str,
    source_role: str, input_path: Path, selection_type: str,
    thresholds: dict[str, float | None], pt_edges: tuple[float, ...],
    cache: TruthSummaryCache | None = None,
) -> list[dict]:
    cache = cache or TruthSummaryCache.build(cells, pt_edges)
    rows = []
    for key, baseline_cells in sorted(cache.grouped.items(), key=lambda item: str(item[0])):
        selected = [cell for cell in baseline_cells if selection(cell)]
        pt, pt_low, pt_high, jets, pcbt = key
        total = Yield()
        categories = {name: Yield() for name in CATEGORY_NAMES}
        for cell in selected:
            total.add(cell)
            for category in _cell_categories(cell):
                categories[category].add(cell)
        baseline = cache.totals[key]
        current_wp65 = cache.current_wp65[key]
        base = {
            "input_root_path": str(input_path), "sample": sample,
            "source_role": source_role, "selection_type": selection_type,
            **thresholds, "pt_interval": pt, "pt_low": pt_low,
            "pt_high": pt_high, "nJets_category": jets,
            "probe_PCBT_category": pcbt, "numerator_sumw": total.sumw,
            "numerator_sumw2": total.sumw2, "denominator_sumw": baseline.sumw,
            "denominator_sumw2": baseline.sumw2, "weighted_yield": total.sumw,
            "weighted_uncertainty": total.error, "n_eff": total.n_eff,
        }
        base["retention_pre_wp65"], base["retention_pre_wp65_uncertainty"] = _ratio(
            total, baseline
        )
        base["retention_current_wp65"], base["retention_current_wp65_uncertainty"] = _ratio(
            total, current_wp65, subset=False
        )
        for category, value in categories.items():
            fraction, uncertainty = _ratio(value, total)
            base[f"{category}_fraction"] = fraction
            base[f"{category}_uncertainty"] = uncertainty
            retained, retained_uncertainty = _ratio(
                value, cache.categories[key][category]
            )
            base[f"{category}_retention"] = retained
            base[f"{category}_retention_uncertainty"] = retained_uncertainty
        if base["truth_b_in_W_retention"] is not None:
            base["truth_b_in_W_rejection"] = 1.0 - base["truth_b_in_W_retention"]
            base["truth_b_in_W_rejection_uncertainty"] = base[
                "truth_b_in_W_retention_uncertainty"
            ]
        base["expected_correct_b_probes_per_event"] = (
            (categories["bLep_b"].sumw + categories["bHad_b"].sumw) / total.sumw
            if total.sumw else None
        )
        base["single_b_information_proxy"] = (
            total.n_eff * base["bLep_b_fraction"]**2
            if total.n_eff is not None and base["bLep_b_fraction"] is not None
            else None
        )
        rows.append(base)
    return rows


def _category_matches(category: str, cell: Cell) -> bool:
    return category in _cell_categories(cell)


def _cell_categories(cell: Cell) -> tuple[str, ...]:
    """Return the five directly determined truth categories for one cell."""
    blep, bhad, w1, w2 = map(flavour, cell.values[8:12])
    categories = [f"bLep_{blep}", f"bHad_{bhad}", f"W_{w1}{w2}"]
    if blep == bhad == "b":
        categories.append("joint_bb")
    if "b" in (w1, w2):
        categories.append("truth_b_in_W")
    return tuple(categories)


def _write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty diagnostic table {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _efficiency_ratio_rows(rows: list[dict]) -> list[dict]:
    grouped: dict[tuple, dict[str, dict]] = {}
    identity = ("selection_type", "bhad_min", "min_w_max", "max_w_max",
                "mult3_min", "pt_interval", "nJets_category",
                "probe_PCBT_category")
    for row in rows:
        key = tuple(row.get(field) for field in identity)
        grouped.setdefault(key, {})[row["source_role"]] = row
    output = []
    for key, roles in grouped.items():
        if not {"nominal", "alternative"} <= set(roles):
            continue
        nominal = roles["nominal"]
        alternative = roles["alternative"]
        nominal_eff = nominal["retention_pre_wp65"]
        alternative_eff = alternative["retention_pre_wp65"]
        nominal_error = nominal["retention_pre_wp65_uncertainty"]
        alternative_error = alternative["retention_pre_wp65_uncertainty"]
        if nominal_eff in {None, 0} or alternative_eff is None:
            ratio = uncertainty = None
        else:
            ratio = alternative_eff / nominal_eff
            variance = (
                (alternative_error or 0.0) ** 2 / nominal_eff**2
                + alternative_eff**2 * (nominal_error or 0.0) ** 2
                / nominal_eff**4
            )
            uncertainty = math.sqrt(max(variance, 0.0))
        output.append({**{field: value for field, value in zip(identity, key)},
                       "nominal_input_root_path": nominal["input_root_path"],
                       "alternative_input_root_path": alternative["input_root_path"],
                       "nominal_efficiency": nominal_eff,
                       "alternative_efficiency": alternative_eff,
                       "alternative_over_nominal_efficiency": ratio,
                       "ratio_uncertainty": uncertainty})
    return output


def _score_rows(cells_by_source, paths_by_source, pt_edges):
    """Tabulate bin-width-aware reco-level score shapes for data/MC plots."""
    rows = []
    for source_role, cells in cells_by_source.items():
        grouped = {}
        for cell in cells:
            for pt, low, high in _pt_labels(cell.values[0], pt_edges):
                for jets in _jet_labels(cell.values[4]):
                    for variable, index in (
                        ("bHad raw GN2", 5),
                        ("minimum-W raw GN2", 6),
                        ("maximum-W raw GN2", 7),
                    ):
                        score_low = (
                            cell.low_edges[index - 5]
                            if cell.low_edges is not None else cell.values[index]
                        )
                        score_high = (
                            cell.high_edges[index - 5]
                            if cell.high_edges is not None else cell.values[index]
                        )
                        key = (
                            pt, low, high, jets, variable,
                            score_low, score_high, cell.values[index],
                        )
                        value = grouped.setdefault(key, Yield())
                        value.add(cell)
        for (pt, low, high, jets, variable, score_low, score_high, score), value in grouped.items():
            width = score_high - score_low
            density = value.sumw / width if width > 0 else value.sumw
            density_error = value.error / width if width > 0 else value.error
            rows.append({
                "input_root_path": str(paths_by_source[source_role]),
                "sample": source_role,
                "source_role": source_role,
                "selection_type": "pre_wp65_score_shape",
                "score_variable": variable,
                "score_bin_low": score_low,
                "score_bin_high": score_high,
                "score_bin_width": width,
                "score_bin_centre": score,
                "pt_interval": pt,
                "pt_low": low,
                "pt_high": high,
                "nJets_category": jets,
                "probe_PCBT_category": "inclusive",
                "truth_category": "reco",
                "numerator_sumw": value.sumw,
                "numerator_sumw2": value.sumw2,
                "denominator_sumw": None,
                "denominator_sumw2": None,
                "weighted_yield": value.sumw,
                "weighted_uncertainty": value.error,
                "weighted_density": density,
                "weighted_density_uncertainty": density_error,
                "n_eff": value.n_eff,
            })
    return rows


def _score_rows_from_groups(grouped, source_role: str, path: Path) -> list[dict]:
    rows = []
    for (pt, low, high, jets, variable, score_low, score_high, score), sums in grouped.items():
        value = Yield(*sums)
        width = score_high - score_low
        density = value.sumw / width if width > 0 else value.sumw
        density_error = value.error / width if width > 0 else value.error
        rows.append({
            "input_root_path": str(path), "sample": source_role,
            "source_role": source_role, "selection_type": "pre_wp65_score_shape",
            "score_variable": variable, "score_bin_low": score_low,
            "score_bin_high": score_high, "score_bin_width": width,
            "score_bin_centre": score, "pt_interval": pt, "pt_low": low,
            "pt_high": high, "nJets_category": jets,
            "probe_PCBT_category": "inclusive", "truth_category": "reco",
            "numerator_sumw": value.sumw, "numerator_sumw2": value.sumw2,
            "denominator_sumw": None, "denominator_sumw2": None,
            "weighted_yield": value.sumw, "weighted_uncertainty": value.error,
            "weighted_density": density,
            "weighted_density_uncertainty": density_error, "n_eff": value.n_eff,
        })
    return rows


def _overlap_rows(role, path, sample, cells, selections, scans, pt_edges):
    bhad_profile = next((item for item in selections.values()
                         if item.bhad_gt is not None), None)
    w_profile = next((item for item in selections.values()
                      if item.bhad_gt is None and item.w_min_lt is not None
                      and item.w_max_lt is not None), None)
    if w_profile is None:
        w_profile = next((item for item in selections.values()
                          if item.bhad_gt is None and item.w_max_lt is not None), None)
    if bhad_profile is None or w_profile is None or not scans["mult3"]:
        raise RuntimeError(
            "selection-overlap diagnostics require explicit raw bHad, raw W and mult3 cuts"
        )
    mult3_cut = max(scans["mult3"])
    components = {
        "bHad raw cut only": lambda c: c.values[3] > bhad_profile.bhad_gt,
        "W anti-tag only": lambda c: (
            (w_profile.w_min_lt is None or c.values[4] < w_profile.w_min_lt)
            and c.values[5] < w_profile.w_max_lt
        ),
        "mult3 only": lambda c: c.values[6] > mult3_cut,
    }
    selections = {
        **components,
        "bHad + W": lambda c: components["bHad raw cut only"](c)
        and components["W anti-tag only"](c),
        "bHad + mult3": lambda c: components["bHad raw cut only"](c)
        and components["mult3 only"](c),
        "W + mult3": lambda c: components["W anti-tag only"](c)
        and components["mult3 only"](c),
        "bHad + W + mult3": lambda c: all(function(c) for function in components.values()),
    }
    remapped = [Cell((c.values[0], c.values[1], 0, 0, c.values[2],
                      c.values[3], c.values[4], c.values[5], *c.values[7:11]),
                     c.sumw, c.sumw2) for c in cells]
    cache = TruthSummaryCache.build(remapped, pt_edges)
    rows = []
    for label, selection in selections.items():
        selected = [new for new, original in zip(remapped, cells) if selection(original)]
        rows.extend(_summarise_truth(
            cells=remapped, selection=lambda c, chosen=set(map(id, selected)): id(c) in chosen,
            sample=sample, source_role=role, input_path=path,
            selection_type=label,
            thresholds={"bhad_min": bhad_profile.bhad_gt,
                        "min_w_max": w_profile.w_min_lt,
                        "max_w_max": w_profile.w_max_lt,
                        "mult3_min": mult3_cut}, pt_edges=pt_edges, cache=cache,
        ))
    return rows


def _reco_yield_for_row(index: RecoIndex, row):
    key = (
        row["pt_interval"], row["pt_low"], row["pt_high"],
        row["nJets_category"], row["probe_PCBT_category"],
    )
    result = Yield()
    for cell in index.grouped.get(key, ()):
        kind = row["selection_type"]
        selected = True
        if kind in {"bhad_raw", "bhad_vs_maxw"}:
            selected &= cell.values[5] > row["bhad_min"]
        if kind in {"symmetric_w", "bhad_vs_maxw"}:
            selected &= cell.values[7] < row["max_w_max"]
        if kind == "asymmetric_w":
            selected &= cell.values[6] < row["min_w_max"]
            selected &= cell.values[7] < row["max_w_max"]
        if selected:
            result.add(cell)
    return result


def _attach_data_mc_ratios(all_rows, reco_cells, pt_edges):
    indices = {
        role: RecoIndex.build(cells, pt_edges)
        for role, cells in reco_cells.items()
    }
    backgrounds = [index for role, index in indices.items()
                   if role.startswith("background_")]
    cache: dict[tuple[str, tuple], Yield] = {}

    def selected(role: str, index: RecoIndex, row: dict) -> Yield:
        identity = (
            row["selection_type"], row.get("bhad_min"), row.get("min_w_max"),
            row.get("max_w_max"), row["pt_interval"], row["pt_low"],
            row["pt_high"], row["nJets_category"], row["probe_PCBT_category"],
        )
        key = (role, identity)
        if key not in cache:
            cache[key] = _reco_yield_for_row(index, row)
        value = cache[key]
        return Yield(value.sumw, value.sumw2)

    for rows in all_rows.values():
        for row in rows:
            if row["selection_type"] == "mult3":
                row["data_over_mc_retained_yield"] = None
                row["data_over_mc_uncertainty"] = None
                continue
            data_yield = selected("data", indices["data"], row)
            signal_role = f"ttbar_{row['source_role']}"
            mc_yield = selected(signal_role, indices[signal_role], row)
            for component_index, component in enumerate(backgrounds):
                addition = selected(f"background_{component_index}", component, row)
                mc_yield.sumw += addition.sumw
                mc_yield.sumw2 += addition.sumw2
            value, uncertainty = _ratio(data_yield, mc_yield, subset=False)
            row["data_over_mc_retained_yield"] = value
            row["data_over_mc_uncertainty"] = uncertainty


def _exact_thresholds(
    axis_edges: tuple[float, ...],
    bounds: tuple[float, float],
    *,
    label: str,
) -> tuple[float, ...]:
    low, high = bounds
    if not math.isfinite(low) or not math.isfinite(high) or high <= low:
        raise RuntimeError(f"Invalid {label} scan range {bounds}")
    values = tuple(edge for edge in axis_edges if low <= edge <= high)
    if not values:
        raise RuntimeError(
            f"No exact parent-axis edges are available in {label} scan range {bounds}"
        )
    return values


def _cut_equivalent_value(value: float, cuts: tuple[float, ...]) -> float:
    """Collapse fine score bins while preserving every configured strict cut."""
    ordered = tuple(sorted(set(float(cut) for cut in cuts)))
    index = bisect.bisect_right(ordered, value)
    if index == 0:
        return ordered[0] - 1.0
    if index == len(ordered):
        return ordered[-1] + 1.0
    return 0.5 * (ordered[index - 1] + ordered[index])


def _pt_group_value(value: float, edges: tuple[float, ...]) -> float:
    for low, high in zip(edges, edges[1:]):
        if low <= value < high:
            return 0.5 * (low + high)
    return edges[0] - 1.0 if value < edges[0] else edges[-1] + 1.0


def _jet_group_value(value: float) -> float:
    count = round(value)
    return float(count if count in {4, 5} else 0)


def _truth_group_value(value: float) -> float:
    return {"b": 5.0, "c": 4.0, "l": 0.0}[flavour(value)]


def _require_same_axis_edges(reports: dict[str, dict], axis_name: str) -> tuple[float, ...]:
    reference_role = next(iter(reports))
    reference = tuple(reports[reference_role]["axis_edges"][axis_name])
    for role, report in reports.items():
        candidate = tuple(report["axis_edges"][axis_name])
        if candidate != reference:
            raise RuntimeError(
                f"Inconsistent {axis_name} axis between {reference_role} and {role}"
            )
    return reference


def _truth_composition_rows(selection_rows: list[dict]) -> list[dict]:
    output = []
    categories = (
        ("bLep", "b", "bLep_b"),
        ("bLep", "c", "bLep_c"),
        ("bLep", "l", "bLep_l"),
        ("bHad", "b", "bHad_b"),
        ("bHad", "c", "bHad_c"),
        ("bHad", "l", "bHad_l"),
        ("event", "joint_bb", "joint_bb"),
        ("event", "truth_b_in_W", "truth_b_in_W"),
        *(("W_pair", pair, f"W_{pair}") for pair in W_TRUTH_PAIRS),
    )
    identity = (
        "input_root_path", "sample", "source_role", "selection_type",
        "pt_interval", "pt_low", "pt_high", "nJets_category",
        "probe_PCBT_category", "numerator_sumw", "numerator_sumw2",
        "denominator_sumw", "denominator_sumw2", "retention_pre_wp65",
        "retention_pre_wp65_uncertainty",
    )
    for row in selection_rows:
        common = {key: row.get(key) for key in identity}
        for truth_object, truth_category, prefix in categories:
            output.append({
                **common,
                "truth_object": truth_object,
                "truth_category": truth_category,
                "fraction": row.get(f"{prefix}_fraction"),
                "fraction_uncertainty": row.get(f"{prefix}_uncertainty"),
                "retention": row.get(f"{prefix}_retention"),
                "retention_uncertainty": row.get(f"{prefix}_retention_uncertainty"),
            })
    return output


def run(
    *,
    sources: dict[str, Path],
    sample_names: dict[str, str],
    pt_edges: tuple[float, ...],
    scans: dict,
    backgrounds: tuple[Path, ...],
    selections,
    output: Path,
) -> dict:
    """Calculate stable CSV products without rendering or reopening ROOT later."""
    table_dir = output / "tables"
    table_dir.mkdir(parents=True, exist_ok=True)
    all_rows: dict[str, list[dict]] = {
        "bhad_raw_scan": [],
        "symmetric_w_scan": [],
        "asymmetric_w_scan": [],
        "bhad_vs_maxw_scan": [],
        "mult3_scan": [],
    }
    flow_rows = []
    truth_reports = {
        role: _read_axis_report(sources[role], TRUTH_REGION, TRUTH_AXES)
        for role in ("nominal", "alternative")
    }
    reco_cells = {}
    reco_paths = {}
    score_rows = []
    background_accumulator: dict[tuple, list[float]] = {}

    bhad_edges = _require_same_axis_edges(
        truth_reports, "jet_bHad_HyPER_GN2_discriminant"
    )
    min_w_edges = _require_same_axis_edges(
        truth_reports, "min_W_HyPER_GN2_discriminant"
    )
    max_w_edges = _require_same_axis_edges(
        truth_reports, "max_W_HyPER_GN2_discriminant"
    )
    resolved_scans = {
        "bhad": _exact_thresholds(
            bhad_edges, tuple(scans["bhad_range"]), label="bHad"
        ),
        "min_w": _exact_thresholds(
            min_w_edges, tuple(scans["min_w_range"]), label="min-W"
        ),
        "max_w": _exact_thresholds(
            max_w_edges, tuple(scans["max_w_range"]), label="max-W"
        ),
        "mult3": tuple(float(value) for value in scans["mult3"]),
    }

    for selection in selections.values():
        for field, threshold, scan_name in (
            ("bhad_gt", selection.bhad_gt, "bhad"),
            ("w_min_lt", selection.w_min_lt, "min_w"),
            ("w_max_lt", selection.w_max_lt, "max_w"),
        ):
            if threshold is not None and threshold not in resolved_scans[scan_name]:
                raise RuntimeError(
                    f"Selection {selection.token} {field}={threshold:g} is outside "
                    f"the configured exact {scan_name} scan range"
                )

    selection_rows = []
    overlap_rows = []
    truth_transforms = {
        0: lambda value: _pt_group_value(value, pt_edges),
        1: lambda _value: 0.0,
        2: lambda value: float(round(value)),
        3: lambda value: float(round(value)),
        4: _jet_group_value,
        5: lambda value: _cut_equivalent_value(value, resolved_scans["bhad"]),
        6: lambda value: _cut_equivalent_value(value, resolved_scans["min_w"]),
        7: lambda value: _cut_equivalent_value(value, resolved_scans["max_w"]),
        **{index: _truth_group_value for index in range(8, 12)},
    }
    mult3_transforms = {
        0: lambda value: _pt_group_value(value, pt_edges),
        1: lambda _value: 0.0,
        2: _jet_group_value,
        3: lambda value: _cut_equivalent_value(value, resolved_scans["bhad"]),
        4: lambda value: _cut_equivalent_value(value, resolved_scans["min_w"]),
        5: lambda value: _cut_equivalent_value(value, resolved_scans["max_w"]),
        6: lambda value: _cut_equivalent_value(value, resolved_scans["mult3"]),
        **{index: _truth_group_value for index in range(7, 11)},
    }
    reco_transforms = {
        0: lambda value: _pt_group_value(value, pt_edges),
        1: lambda _value: 0.0,
        2: lambda value: float(round(value)),
        3: lambda value: float(round(value)),
        4: _jet_group_value,
        5: lambda value: _cut_equivalent_value(value, resolved_scans["bhad"]),
        6: lambda value: _cut_equivalent_value(value, resolved_scans["min_w"]),
        7: lambda value: _cut_equivalent_value(value, resolved_scans["max_w"]),
    }
    for role in ("nominal", "alternative"):
        cells, truth_report = _read_cells(
            sources[role], TRUTH_REGION, TRUTH_AXES,
            transforms=truth_transforms, aggregate=True,
        )
        mult3_cells, mult3_flow = _read_cells(
            sources[role], TRUTH_REGION, MULT3_AXES,
            transforms=mult3_transforms, aggregate=True,
        )
        cache = TruthSummaryCache.build(cells, pt_edges)
        flow_rows.extend((
            {
                "input_root_path": str(sources[role]),
                "source_role": role,
                "parent": parent,
                **{key: value for key, value in report.items() if key != "axis_edges"},
            }
            for parent, report in (("truth", truth_report), ("mult3", mult3_flow))
        ))
        reco_role = f"ttbar_{role}"
        reco_score_groups = {}
        reco_cells[reco_role], reco_flow = _read_cells(
            sources[role], RECO_REGION, RECO_AXES,
            transforms=reco_transforms, aggregate=True,
            score_groups=reco_score_groups, pt_edges=pt_edges,
        )
        score_rows.extend(
            _score_rows_from_groups(reco_score_groups, reco_role, sources[role])
        )
        reco_paths[reco_role] = sources[role]
        flow_rows.append({
            "input_root_path": str(sources[role]),
            "source_role": reco_role,
            "parent": "reco",
            **{key: value for key, value in reco_flow.items() if key != "axis_edges"},
        })
        for threshold in resolved_scans["bhad"]:
            all_rows["bhad_raw_scan"] += _summarise_truth(
                cells=cells,
                selection=lambda cell, cut=threshold: cell.values[5] > cut,
                sample=sample_names[role], source_role=role,
                input_path=sources[role], selection_type="bhad_raw",
                thresholds={"bhad_min": threshold, "min_w_max": None,
                            "max_w_max": None, "mult3_min": None},
                pt_edges=pt_edges, cache=cache,
            )
        for threshold in resolved_scans["max_w"]:
            all_rows["symmetric_w_scan"] += _summarise_truth(
                cells=cells,
                selection=lambda cell, cut=threshold: cell.values[7] < cut,
                sample=sample_names[role], source_role=role,
                input_path=sources[role], selection_type="symmetric_w",
                thresholds={"bhad_min": None, "min_w_max": None,
                            "max_w_max": threshold, "mult3_min": None},
                pt_edges=pt_edges, cache=cache,
            )
        for strict in resolved_scans["min_w"]:
            for relaxed in resolved_scans["max_w"]:
                if strict > relaxed:
                    continue
                all_rows["asymmetric_w_scan"] += _summarise_truth(
                    cells=cells,
                    selection=lambda cell, low=strict, high=relaxed: (
                        cell.values[6] < low and cell.values[7] < high
                    ),
                    sample=sample_names[role], source_role=role,
                    input_path=sources[role], selection_type="asymmetric_w",
                    thresholds={"bhad_min": None, "min_w_max": strict,
                                "max_w_max": relaxed, "mult3_min": None},
                    pt_edges=pt_edges, cache=cache,
                )
        for bhad in resolved_scans["bhad"]:
            for maximum in resolved_scans["max_w"]:
                all_rows["bhad_vs_maxw_scan"] += _summarise_truth(
                    cells=cells,
                    selection=lambda cell, low=bhad, high=maximum: (
                        cell.values[5] > low and cell.values[7] < high
                    ),
                    sample=sample_names[role], source_role=role,
                    input_path=sources[role], selection_type="bhad_vs_maxw",
                    thresholds={"bhad_min": bhad, "min_w_max": None,
                                "max_w_max": maximum, "mult3_min": None},
                    pt_edges=pt_edges, cache=cache,
                )

        remapped = [
            Cell(
                (cell.values[0], cell.values[1], 0, 0, cell.values[2],
                 cell.values[3], cell.values[4], cell.values[5], *cell.values[7:11]),
                cell.sumw, cell.sumw2,
            )
            for cell in mult3_cells
        ]
        mult3_cache = TruthSummaryCache.build(remapped, pt_edges)
        for threshold in resolved_scans["mult3"]:
            selected_ids = {
                id(cell)
                for cell, original in zip(remapped, mult3_cells)
                if original.values[6] > threshold
            }
            all_rows["mult3_scan"] += _summarise_truth(
                cells=remapped,
                selection=lambda cell, chosen=selected_ids: id(cell) in chosen,
                sample=sample_names[role], source_role=role,
                input_path=sources[role], selection_type="mult3",
                thresholds={"bhad_min": None, "min_w_max": None,
                            "max_w_max": None, "mult3_min": threshold},
                pt_edges=pt_edges, cache=mult3_cache,
            )

        del mult3_cache, remapped

        for selection in selections.values():
            selection_rows.extend(_summarise_truth(
                cells=cells,
                selection=lambda cell, item=selection: item.selects(
                    bhad=cell.values[5], min_w=cell.values[6], max_w=cell.values[7]
                ),
                sample=sample_names[role], source_role=role,
                input_path=sources[role],
                selection_type=f"selection:{selection.token}",
                thresholds={"bhad_min": selection.bhad_gt,
                            "min_w_max": selection.w_min_lt,
                            "max_w_max": selection.w_max_lt,
                            "mult3_min": selection.mult3_gt},
                pt_edges=pt_edges, cache=cache,
            ))
        del cache, cells
        overlap_rows.extend(_overlap_rows(
            role, sources[role], sample_names[role], mult3_cells,
            selections, resolved_scans, pt_edges,
        ))
        del mult3_cells

    data_score_groups = {}
    reco_cells["data"], data_flow = _read_cells(
        sources["data"], RECO_REGION, RECO_AXES,
        transforms=reco_transforms, aggregate=True,
        score_groups=data_score_groups, pt_edges=pt_edges,
    )
    score_rows.extend(
        _score_rows_from_groups(data_score_groups, "data", sources["data"])
    )
    reco_paths["data"] = sources["data"]
    flow_rows.append({
        "input_root_path": str(sources["data"]), "source_role": "data",
        "parent": "reco",
        **{key: value for key, value in data_flow.items() if key != "axis_edges"},
    })
    for path in backgrounds:
        role = f"background_{path.stem.rsplit('_run', 1)[0]}"
        component_score_groups = {}
        component_cells, report = _read_cells(
            path, RECO_REGION, RECO_AXES,
            transforms=reco_transforms, aggregate=True,
            score_groups=component_score_groups, pt_edges=pt_edges,
        )
        score_rows.extend(
            _score_rows_from_groups(component_score_groups, role, path)
        )
        for cell in component_cells:
            key = (cell.values, cell.low_edges, cell.high_edges)
            combined = background_accumulator.setdefault(key, [0.0, 0.0])
            combined[0] += cell.sumw
            combined[1] += cell.sumw2
        del component_cells
        flow_rows.append({
            "input_root_path": str(path), "source_role": role, "parent": "reco",
            **{key: value for key, value in report.items() if key != "axis_edges"},
        })

    combined_background_role = "background_combined"
    reco_cells[combined_background_role] = [
        Cell(values, sums[0], sums[1], low_edges, high_edges)
        for (values, low_edges, high_edges), sums in background_accumulator.items()
    ]
    reco_paths[combined_background_role] = Path("configured_ttbar_backgrounds")
    del background_accumulator

    _attach_data_mc_ratios(all_rows, reco_cells, pt_edges)
    combined_scans = [row for rows in all_rows.values() for row in rows]
    _write(table_dir / "selections.csv", selection_rows)
    _write(table_dir / "truth_composition.csv", _truth_composition_rows(selection_rows))
    _write(table_dir / "generator_efficiency.csv", _efficiency_ratio_rows(selection_rows))
    _write(table_dir / "score_scans.csv", combined_scans)
    _write(table_dir / "data_mc_scores.csv", score_rows)
    _write(table_dir / "sparse_flow_accounting.csv", flow_rows)
    _write(table_dir / "selection_overlap.csv", overlap_rows)

    return {
        "selection_rows": len(selection_rows),
        "scan_rows": len(combined_scans),
        "selection_overlap": len(overlap_rows),
        "data_mc_score_rows": len(score_rows),
        "resolved_scans": {key: list(values) for key, values in resolved_scans.items()},
        "output": str(output),
    }
