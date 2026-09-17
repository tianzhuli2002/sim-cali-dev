"""Diagnostics and exact cut projections for the compact bLep GN2 parents."""

from __future__ import annotations

from array import array
import argparse
import csv
import math
from pathlib import Path
from time import perf_counter

from diagnostics.gn2_scores import SCORE_REGISTRY
from diagnostics.schemas import (
    BLEP_GN2_MONITOR_RECO,
    BLEP_GN2_RAW_RECO,
    BLEP_GN2_RAW_TRUTH,
    BLEP_GN2_SCORE_RECO,
    BLEP_GN2_SCORE_TRUTH,
    CANDIDATE_CUTS,
    DiagnosticSchema,
)
from diagnostics.weighted import WeightedCount
from selection_catalogue import DIAGNOSTIC_SELECTIONS, diagnostic_selection


RAW_SCORES = frozenset(("pb", "pc", "plight"))
SUPPORTED_CUTS = frozenset((*RAW_SCORES, *BLEP_GN2_SCORE_RECO))
DEFAULT_BLEP_SCORES = tuple(CANDIDATE_CUTS)


def resolve_blep_scores(scores) -> tuple[str, ...]:
    """Validate and preserve the configured bLep score ordering."""
    resolved = tuple(str(score) for score in scores)
    if not resolved:
        raise ValueError("At least one bLep diagnostic score is required")
    if len(resolved) != len(set(resolved)):
        raise ValueError(f"Duplicate bLep diagnostic scores: {resolved}")

    unknown = tuple(score for score in resolved if score not in CANDIDATE_CUTS)
    if unknown:
        raise KeyError(
            "Scores are not available in the bLep compact diagnostic parents: "
            + ", ".join(unknown)
        )

    return resolved


WeightedYield = WeightedCount


def _schema(score: str, truth: bool) -> DiagnosticSchema:
    if score in RAW_SCORES:
        return BLEP_GN2_RAW_TRUTH if truth else BLEP_GN2_RAW_RECO
    registry = BLEP_GN2_SCORE_TRUTH if truth else BLEP_GN2_SCORE_RECO
    try:
        return registry[score]
    except KeyError as exc:
        raise KeyError(f"Unknown bLep score {score!r}") from exc


def _score_axis(score: str, truth: bool = False) -> int:
    schema = _schema(score, truth)
    return schema.axis_index(score if score in RAW_SCORES else "score")


def _status_axis(score: str, truth: bool = False) -> int:
    return _schema(score, truth).axis_index("status")


def _open_parent(path: Path, score: str, *, truth: bool):
    import ROOT
    schema = _schema(score, truth)
    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open bLep GN2 diagnostic input: {path}")
    key = schema.root_key()
    parent = source.Get(key)
    if not parent or not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != schema.ndim:
        source.Close()
        raise RuntimeError(f"Missing exact {schema.ndim}D schema-v{schema.version} bLep GN2 parent {key} in {path}")
    return source, parent, key, schema


def _centre(parent, dimension: int, coordinate: int) -> float:
    return float(parent.GetAxis(dimension).GetBinCenter(coordinate))


def _reset_axes(parent) -> None:
    """Reset all sparse axes before applying one small projection query."""
    for index in range(int(parent.GetNdimensions())):
        parent.GetAxis(index).SetRange(0, 0)


def _set_rank_range(parent, schema, selected) -> None:
    axis = parent.GetAxis(schema.axis_index("w_rank"))
    first = int(axis.FindFixBin(min(selected.ranks)))
    last = int(axis.FindFixBin(max(selected.ranks)))
    axis.SetRange(first, last)


def _set_status_range(parent, schema, status: int) -> None:
    axis = parent.GetAxis(schema.axis_index("status"))
    bin_number = int(axis.FindFixBin(float(status)))
    if bin_number < 1 or bin_number > int(axis.GetNbins()):
        raise RuntimeError(f"Status {status} is not representable in {schema.key}")
    axis.SetRange(bin_number, bin_number)


def _histogram_weight(histogram) -> WeightedYield:
    result = WeightedYield()
    for index in range(int(histogram.GetNbinsX()) + 2):
        weight = float(histogram.GetBinContent(index))
        variance = float(histogram.GetBinError(index)) ** 2
        result.add(weight, variance)
    return result


def _histogram_regular_bins(histogram) -> tuple[list[float], list[float], list[float]]:
    centres, contents, errors = [], [], []
    for index in range(1, int(histogram.GetNbinsX()) + 1):
        centres.append(float(histogram.GetBinCenter(index)))
        contents.append(float(histogram.GetBinContent(index)))
        errors.append(abs(float(histogram.GetBinError(index))))
    return centres, contents, errors


def _project_distribution(parent, axis_index: int):
    histogram = parent.Projection(int(axis_index))
    if not histogram:
        raise RuntimeError(f"THnSparse projection failed for axis {axis_index}")
    histogram.SetDirectory(0)
    return histogram


def _exact_score_cut_bin(axis, threshold: float) -> int:
    """Resolve an exact score-axis lower edge, allowing only FP representation noise."""
    threshold = float(threshold)
    nbins = int(axis.GetNbins())
    candidate = int(axis.FindFixBin(threshold))

    # ROOT uniform-axis edges can differ from their decimal configuration
    # values by a few floating-point ulps. Inspect only neighbouring bins:
    # this remains an exact-edge lookup, not a nearest-edge fallback.
    for bin_number in (candidate - 1, candidate, candidate + 1):
        if not 1 <= bin_number <= nbins:
            continue
        edge = float(axis.GetBinLowEdge(bin_number))
        if math.isclose(edge, threshold, rel_tol=0.0, abs_tol=1.0e-9):
            return bin_number

    nearby = []
    for bin_number in (candidate - 1, candidate, candidate + 1):
        if 1 <= bin_number <= nbins:
            nearby.append(float(axis.GetBinLowEdge(bin_number)))

    raise ValueError(
        f"Score cut {threshold:g} is not an exact live parent-axis edge "
        f"(nearby lower edges: {nearby})"
    )


def _score_projection_summary(path: Path, score: str, selection: str) -> dict:
    """Project one truth parent at a time into compact score summaries.

    This deliberately keeps no sparse-cell Python representation.  Each
    flavour/category is a short TH1 projection which is copied to scalar
    weighted totals (and, for plots, regular-bin arrays) before the parent is
    closed.
    """
    import ROOT

    source, parent, key, schema = _open_parent(path, score, truth=True)
    selected = diagnostic_selection(selection)
    score_axis_index = _score_axis(score, True)
    score_axis = parent.GetAxis(score_axis_index)
    status_axis = parent.GetAxis(_status_axis(score, True))
    valid_status = int(status_axis.FindFixBin(0.0))
    if not (1 <= valid_status <= int(status_axis.GetNbins())):
        raise RuntimeError(f"Valid probability status is not representable in {key}")
    lower, upper = SCORE_REGISTRY[score].plotting_limits
    # All maintained bLep candidate cuts are exact parent-axis edges.  Failing
    # loudly here avoids silently assigning a cut to a whole sparse bin.
    cut_bins = {
        float(threshold): _exact_score_cut_bin(score_axis, threshold)
        for threshold in CANDIDATE_CUTS[score]
    }
    flavour_axis = parent.GetAxis(schema.axis_index("truth_flavour"))
    flavour_codes = {
        label: int(flavour_axis.FindFixBin(float(code)))
        for code, label in ((0, "light"), (1, "c"), (2, "b"))
    }
    selected_flavours = ("light", "c", "b", "other")
    result = {
        "sparse_bins": int(parent.GetNbins()),
        "categories": {},
        "by_flavour": {},
        "distributions": {},
    }
    try:
        for threshold, cut_bin in cut_bins.items():
            categories = {}
            for category, first, last in (
                ("low", 1, cut_bin - 1),
                # ROOT places a value exactly at the closed physical endpoint
                # in overflow.  Keep it in the final valid category.
                ("high", cut_bin, int(score_axis.GetNbins()) + 1),
            ):
                _reset_axes(parent)
                _set_rank_range(parent, schema, selected)
                _set_status_range(parent, schema, 0)
                if first > last:
                    categories[category] = WeightedYield()
                    continue
                score_axis.SetRange(first, last)
                histogram = _project_distribution(parent, score_axis_index)
                categories[category] = _histogram_weight(histogram)
                histogram.Delete()

            invalid = WeightedYield()
            # Status codes 1--5 are explicit invalid categories in the parent
            # ABI.  Add them directly instead of forming a complement.
            for status in range(1, int(status_axis.GetNbins())):
                _reset_axes(parent)
                _set_rank_range(parent, schema, selected)
                _set_status_range(parent, schema, status)
                histogram = _project_distribution(parent, score_axis_index)
                item = _histogram_weight(histogram)
                invalid.add(item.sumw, item.sumw2)
                histogram.Delete()

            # A valid probability status does not by itself make a score
            # usable.  Explicitly retain valid-status values below the
            # physical score range in the invalid bookkeeping category.  The
            # projection path uses the same policy; do not form invalid as a
            # complement, since that would hide underflow/overflow mistakes.
            _reset_axes(parent)
            _set_rank_range(parent, schema, selected)
            _set_status_range(parent, schema, 0)
            score_axis.SetRange(-1, 0)
            histogram = _project_distribution(parent, score_axis_index)
            item = _histogram_weight(histogram)
            invalid.add(item.sumw, item.sumw2)
            histogram.Delete()
            categories["invalid"] = invalid
            result["categories"][threshold] = categories

        _reset_axes(parent)
        _set_rank_range(parent, schema, selected)
        _set_status_range(parent, schema, 0)
        for flavour in selected_flavours:
            if flavour == "other":
                continue
            _reset_axes(parent)
            _set_rank_range(parent, schema, selected)
            _set_status_range(parent, schema, 0)
            flavour_axis.SetRange(flavour_codes[flavour], flavour_codes[flavour])
            histogram = _project_distribution(parent, score_axis_index)
            result["by_flavour"][flavour] = _histogram_weight(histogram)
            result["distributions"][flavour] = _histogram_regular_bins(histogram)
            histogram.Delete()
    finally:
        parent.Delete()
        source.Close()
    return result


def _raw_distribution(path: Path, score: str, selection: str, *, truth: bool) -> tuple[list[float], list[float], list[float]]:
    """Return one projected raw-score distribution, then close its parent."""
    source, parent, key, schema = _open_parent(path, score, truth=truth)
    selected = diagnostic_selection(selection)
    axis_index = _score_axis(score, truth)
    try:
        _reset_axes(parent)
        _set_rank_range(parent, schema, selected)
        _set_status_range(parent, schema, 0)
        histogram = _project_distribution(parent, axis_index)
        result = _histogram_regular_bins(histogram)
        histogram.Delete()
        return result
    finally:
        parent.Delete()
        source.Close()


def _status_yields(path: Path, selection: str) -> dict[int, WeightedYield]:
    """Project the raw-parent status axis for one source and close it."""
    source, parent, _key, schema = _open_parent(path, "pc", truth=False)
    selected = diagnostic_selection(selection)
    status_axis_index = schema.axis_index("status")
    try:
        _reset_axes(parent)
        _set_rank_range(parent, schema, selected)
        histogram = _project_distribution(parent, status_axis_index)
        result = {}
        for index in range(1, int(histogram.GetNbinsX()) + 1):
            value = float(histogram.GetBinContent(index))
            variance = float(histogram.GetBinError(index)) ** 2
            result[int(round(histogram.GetBinCenter(index)))] = WeightedYield(value, variance)
        histogram.Delete()
        return result
    finally:
        parent.Delete()
        source.Close()


def iter_cells(path: Path, score: str = "pc", *, truth: bool, selection: str = "Base"):
    source, parent, key, schema = _open_parent(path, score, truth=truth)
    selected = diagnostic_selection(selection)
    rank_axis = schema.axis_index("w_rank")
    coordinates = array("i", [0] * parent.GetNdimensions())
    try:
        for linear in range(int(parent.GetNbins())):
            weight = float(parent.GetBinContent(linear, coordinates))
            variance = float(parent.GetBinError2(linear))
            if not math.isfinite(weight) or not math.isfinite(variance) or variance < 0:
                raise RuntimeError(f"Invalid sparse cell {linear} in {path}:{key}")
            values = tuple(_centre(parent, i, c) for i, c in enumerate(coordinates))
            if selected.accepts_rank(values[rank_axis]):
                yield values, weight, variance
    finally:
        parent.Delete()
        source.Close()


def _flavour(value: float) -> str:
    code = round(value)
    return "b" if code == 2 else "c" if code == 1 else "light" if code == 0 else "other"


def exact_cut_yields(path: Path, score: str, threshold: float, *, truth: bool = False,
                     selection: str = "Base") -> dict[str, WeightedYield]:
    """Return direct low/high/invalid sums; no histogram complement is formed."""
    if score not in SUPPORTED_CUTS:
        raise KeyError(f"Unknown bLep score {score}")
    result = {name: WeightedYield() for name in ("low", "high", "invalid", "all")}
    axis = _score_axis(score, truth)
    status = _status_axis(score, truth)
    for values, weight, variance in iter_cells(path, score, truth=truth, selection=selection):
        result["all"].add(weight, variance)
        lower = SCORE_REGISTRY[score].plotting_limits[0] if score in SCORE_REGISTRY else 0.0
        valid = round(values[status]) == 0 and values[axis] >= lower
        category = "invalid" if not valid else "low" if values[axis] < threshold else "high"
        result[category].add(weight, variance)
    for field in ("sumw", "sumw2"):
        partition = sum(getattr(result[name], field) for name in ("low", "high", "invalid"))
        parent = getattr(result["all"], field)
        if not math.isclose(partition, parent, rel_tol=1e-10, abs_tol=1e-8):
            raise RuntimeError(
                f"bLep score partition {field} does not close for {path}, {score}={threshold}: "
                f"parts={partition}, parent={parent}"
            )
    return result


def project_sv_mass(path: Path, score: str, threshold: float, output: Path,
                    *, selection: str = "Base") -> dict:
    """Write independent low/high SV-mass projections and prove Sumw/Sumw2 closure."""
    import ROOT
    source, parent, key, schema = _open_parent(path, score, truth=False)
    selected = diagnostic_selection(selection)
    score_axis = parent.GetAxis(_score_axis(score))
    status_axis = parent.GetAxis(_status_axis(score))
    rank_axis = parent.GetAxis(schema.axis_index("w_rank"))
    first_rank = int(rank_axis.FindFixBin(min(selected.ranks)))
    last_rank = int(rank_axis.FindFixBin(max(selected.ranks)))
    rank_axis.SetRange(first_rank, last_rank)
    valid_status_bin = int(status_axis.FindFixBin(0.0))
    cut_bin = _exact_score_cut_bin(score_axis, threshold)
    output.parent.mkdir(parents=True, exist_ok=True)
    destination = ROOT.TFile.Open(str(output), "RECREATE")
    if not destination or destination.IsZombie():
        source.Close()
        raise RuntimeError(f"Cannot create {output}")
    projections = {}
    try:
        status_axis.SetRange(valid_status_bin, valid_status_bin)
        for label, first, last in (
            ("low", 1, cut_bin - 1),
            # Include the physical score=1 overflow cell in the final child.
            ("high", cut_bin, score_axis.GetNbins() + 1),
        ):
            score_axis.SetRange(first, last)
            histogram = parent.Projection(0)
            histogram.SetDirectory(destination)
            histogram.SetName(f"blep_sv_mass_{selection}_{score}_{label}")
            histogram.Write()
            total = variance = 0.0
            for index in range(histogram.GetNbinsX() + 2):
                total += float(histogram.GetBinContent(index))
                variance += float(histogram.GetBinError(index)) ** 2
            projections[label] = {"sumw": total, "sumw2": variance}
            histogram.Delete()
        score_axis.SetRange(1, score_axis.GetNbins() + 1)
        parent_projection = parent.Projection(0)
        total = variance = 0.0
        for index in range(parent_projection.GetNbinsX() + 2):
            total += float(parent_projection.GetBinContent(index))
            variance += float(parent_projection.GetBinError(index)) ** 2
        projections["parent"] = {"sumw": total, "sumw2": variance}
        parent_projection.Delete()
        for field in ("sumw", "sumw2"):
            combined = projections["low"][field] + projections["high"][field]
            if not math.isclose(combined, projections["parent"][field], rel_tol=1e-10, abs_tol=1e-8):
                raise RuntimeError(f"SV projection {field} closure failed for {score}={threshold}")
        destination.Write()
    finally:
        destination.Close()
        parent.Delete()
        source.Close()
    return projections


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty diagnostic table {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _one_dimensional(path: Path, variable: str):
    import ROOT
    region = "Electron_basic_final_HyPER_B"
    key = f"NOSYS/{region}/{variable}_{region}"
    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open GN2 monitoring input {path}")
    histogram = source.Get(key)
    if not histogram or not histogram.InheritsFrom("TH1"):
        source.Close()
        raise RuntimeError(f"Missing GN2 monitoring histogram {key} in {path}")
    values = [float(histogram.GetBinCenter(i)) for i in range(1, histogram.GetNbinsX() + 1)]
    weights = [float(histogram.GetBinContent(i)) for i in range(1, histogram.GetNbinsX() + 1)]
    source.Close()
    return values, weights


def _monitor_values(path: Path, role: str, selection: str):
    import ROOT
    schema = BLEP_GN2_MONITOR_RECO
    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open GN2 monitoring input {path}")
    parent = source.Get(schema.root_key())
    if not parent or not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != schema.ndim:
        source.Close()
        raise RuntimeError(f"Missing exact GN2 monitoring parent {schema.root_key()} in {path}")
    selected = diagnostic_selection(selection)
    role_axis = schema.axis_index(role)
    try:
        _reset_axes(parent)
        _set_rank_range(parent, schema, selected)
        if role != "status":
            _set_status_range(parent, schema, 0)
        histogram = _project_distribution(parent, role_axis)
        result = _histogram_regular_bins(histogram)
        histogram.Delete()
        return result
    finally:
        parent.Delete()
        source.Close()


def _make_plots(output_dir: Path, score_plot_data, raw_plot_data,
                cut_rows, migration_rows, effective_rows, selection: str,
                scores: tuple[str, ...]) -> None:
    import matplotlib.pyplot as plt

    output_dir.mkdir(parents=True, exist_ok=True)
    for raw in ("pb", "pc", "pu", "ptau", "plight"):
        fig, ax = plt.subplots(figsize=(6.8, 4.8))
        for sample, distributions in raw_plot_data.items():
            values, weights, _ = distributions[raw]
            ax.step(values, weights, where="mid", label=sample)
        ax.set_xlabel(raw); ax.set_ylabel("weighted events"); ax.legend(); fig.tight_layout()
        fig.savefig(output_dir / f"blep_gn2_{raw}_data_mc.png", dpi=160); plt.close(fig)

    for score in scores:
        definition = SCORE_REGISTRY[score]
        fig, ax = plt.subplots(figsize=(7, 4.8))
        for flavour in ("b", "c", "light", "other"):
            distribution = score_plot_data["nominal"][score].get(flavour)
            if distribution is None:
                continue
            values, weights, _ = distribution
            ax.step(values, weights, where="mid", label=flavour)
        ax.set_xlabel(definition.display_name); ax.set_ylabel("weighted events"); ax.legend(); fig.tight_layout()
        ax.figure.savefig(output_dir / f"blep_{score}_flavour_composition.png", dpi=160)
        plt.close(fig)

    def grouped_plot(filename, rows, title, value):
        fig, ax = plt.subplots(figsize=(8.5, 4.8))
        for score in scores:
            selected = [row for row in rows if row["score"] == score]
            if selected:
                ax.plot([float(row["threshold"]) for row in selected],
                        [float(row[value]) if row[value] != "" else math.nan for row in selected],
                        marker="o", label=score)
        ax.set_xlabel("candidate cut"); ax.set_ylabel(value.replace("_", " "))
        ax.set_title(title); ax.legend(); fig.tight_layout(); fig.savefig(output_dir / filename, dpi=160)
        plt.close(fig)

    grouped_plot("blep_score_candidate_summary.png",
                 [row for row in cut_rows if row["sample"] == "nominal"],
                 "Accepted yield above candidate score cuts", "high_sumw")
    grouped_plot("blep_score_generator_migration.png", migration_rows,
                 "Alternative / nominal accepted yield", "alternative_over_nominal")

    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    labels = [f'{row["score"]}:{row["flavour"]}' for row in effective_rows if row["sample"] == "nominal"]
    values = [float(row["effective_entries"]) for row in effective_rows if row["sample"] == "nominal"]
    ax.bar(range(len(labels)), values); ax.set_xticks(range(len(labels)), labels, rotation=60, ha="right")
    ax.set_ylabel("effective entries"); fig.tight_layout()
    fig.savefig(output_dir / "blep_score_effective_entries.png", dpi=160); plt.close(fig)

    # Compact comparisons used when deciding whether to emphasise b rejection or
    # light rejection; no cut is selected automatically.
    for filename, flavours in (("blep_score_c_over_b.png", {"b", "c"}),
                               ("blep_score_c_over_b_plus_light.png", {"b", "c", "light"})):
        fig, ax = plt.subplots(figsize=(8, 4.8))
        for flavour in flavours:
            rows = [row for row in effective_rows if row["sample"] == "nominal" and row["flavour"] == flavour]
            ax.plot(range(len(rows)), [float(row["sumw"]) for row in rows], marker="o", label=flavour)
        ax.set_xticks(range(len(scores)), scores, rotation=25)
        ax.set_ylabel("weighted yield"); ax.legend(); fig.tight_layout(); fig.savefig(output_dir / filename, dpi=160)
        plt.close(fig)


def _build_selection(nominal: Path, alternative: Path, output_dir: Path,
                     selection: str, extra_samples: dict[str, Path],
                     scores: tuple[str, ...]) -> dict:
    started = perf_counter()
    samples = {"nominal": nominal, "alternative": alternative}
    cut_rows = []
    invalid_rows = []
    effective_rows = []
    composition_rows = []
    totals = {}
    plot_paths = {**samples, **extra_samples}
    score_plot_data = {sample: {} for sample in samples}
    raw_plot_data = {}
    for sample, path in samples.items():
        totals[sample] = {}
        for score in scores:
            summary = _score_projection_summary(path, score, selection)
            totals[sample][score] = summary["sparse_bins"]
            cuts = CANDIDATE_CUTS[score]
            for threshold in cuts:
                categories = summary["categories"][float(threshold)]
                cut_rows.append({
                    "sample": sample, "score": score, "threshold": threshold,
                    **{f"{part}_{field}": getattr(categories[part], field)
                       for part in ("low", "high", "invalid") for field in ("sumw", "sumw2")},
                })
            score_plot_data[sample][score] = summary["distributions"]
            for flavour, item in sorted(summary["by_flavour"].items()):
                composition_rows.append({
                    "sample": sample, "score": score, "flavour": flavour,
                    "sumw": item.sumw, "sumw2": item.sumw2,
                    "effective_entries": item.effective_entries,
                })
                effective_rows.append(composition_rows[-1].copy())
        # The raw parent is opened only for this sample and immediately reduced
        # to five compact binned distributions; no sparse-cell dictionary is
        # retained for the next sample.
        raw_plot_data[sample] = {
            raw: _raw_distribution(path, raw, selection, truth=False)
            for raw in ("pb", "pc", "plight")
        }
        for status, item in sorted(_status_yields(path, selection).items()):
            if status != 0:
                invalid_rows.append({
                    "sample": sample, "status": status,
                    "sumw": item.sumw, "sumw2": item.sumw2,
                })

    for sample, path in plot_paths.items():
        raw_plot_data.setdefault(sample, {})
        for raw in ("pb", "pc", "plight"):
            if raw not in raw_plot_data[sample]:
                raw_plot_data[sample][raw] = _raw_distribution(path, raw, selection, truth=False)
        raw_plot_data[sample]["pu"] = _monitor_values(path, "pu", selection)
        raw_plot_data[sample]["ptau"] = _monitor_values(path, "ptau", selection)

    migration_rows = []
    index = {(r["score"], r["threshold"]): r for r in cut_rows if r["sample"] == "nominal"}
    for row in (r for r in cut_rows if r["sample"] == "alternative"):
        nominal_row = index[(row["score"], row["threshold"])]
        denominator = nominal_row["high_sumw"]
        migration_rows.append({
            "score": row["score"], "threshold": row["threshold"],
            "nominal_high_sumw": denominator, "alternative_high_sumw": row["high_sumw"],
            "alternative_over_nominal": row["high_sumw"] / denominator if denominator != 0 else "",
        })

    _write_csv(output_dir / "blep_score_composition.csv", composition_rows)
    _write_csv(output_dir / "blep_score_cut_scan.csv", cut_rows)
    _write_csv(output_dir / "blep_score_generator_migration.csv", migration_rows)
    _write_csv(output_dir / "blep_score_effective_entries.csv", effective_rows)
    _write_csv(output_dir / "blep_score_invalid_counts.csv", invalid_rows)
    _make_plots(
        output_dir, score_plot_data, raw_plot_data, cut_rows, migration_rows,
        effective_rows, selection, scores,
    )
    return {"filled_cells": totals, "wall_seconds": perf_counter() - started}


def build_diagnostics(nominal: Path, alternative: Path, output_dir: Path,
                      selections: tuple[str, ...] = tuple(DIAGNOSTIC_SELECTIONS),
                      data: Path | None = None,
                      backgrounds: tuple[Path, ...] = (),
                      scores: tuple[str, ...] = DEFAULT_BLEP_SCORES) -> dict:
    scores = resolve_blep_scores(scores)
    extra_samples = {}
    if data is not None:
        extra_samples["data"] = data
    extra_samples.update({f"background_{index + 1}": path for index, path in enumerate(backgrounds)})
    reports = {}
    for selection in selections:
        descriptor = diagnostic_selection(selection)
        reports[selection] = _build_selection(
            nominal, alternative, output_dir / descriptor.output_token, selection,
            extra_samples, scores,
        )

    closure_rows = []
    for sample, path in (("nominal", nominal), ("alternative", alternative)):
        yields = {}
        for selection in ("Base", "WAnti90", "WAnti90Complement"):
            total = WeightedYield()
            for _, weight, variance in iter_cells(
                path, "pc", truth=False, selection=selection
            ):
                total.add(weight, variance)
            yields[selection] = total
        row = {"sample": sample}
        for field in ("sumw", "sumw2"):
            base = getattr(yields["Base"], field)
            parts = (
                getattr(yields["WAnti90"], field)
                + getattr(yields["WAnti90Complement"], field)
            )
            if not math.isclose(base, parts, rel_tol=1e-10, abs_tol=1e-8):
                raise RuntimeError(
                    f"GN2 Base rank partition {field} failed for {path}: "
                    f"Base={base}, WAnti90+complement={parts}"
                )
            row[f"base_{field}"] = base
            row[f"wanti90_{field}"] = getattr(yields["WAnti90"], field)
            row[f"complement_{field}"] = getattr(yields["WAnti90Complement"], field)
            row[f"residual_{field}"] = base - parts
        closure_rows.append(row)
    _write_csv(output_dir / "blep_selection_closure.csv", closure_rows)
    return reports


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nominal", type=Path, required=True)
    parser.add_argument("--alternative", type=Path, required=True)
    parser.add_argument("--data", type=Path)
    parser.add_argument("--background", type=Path, action="append", default=[])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--selection", action="append", choices=tuple(DIAGNOSTIC_SELECTIONS))
    parser.add_argument("--score", action="append", choices=DEFAULT_BLEP_SCORES)
    args = parser.parse_args(argv)
    print(build_diagnostics(
        args.nominal, args.alternative, args.output_dir,
        tuple(args.selection) if args.selection else tuple(DIAGNOSTIC_SELECTIONS),
        data=args.data, backgrounds=tuple(args.background),
        scores=tuple(args.score) if args.score else DEFAULT_BLEP_SCORES,
    ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
