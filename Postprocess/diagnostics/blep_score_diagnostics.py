"""Diagnostics and exact cut projections for the compact bLep GN2 parents."""

from __future__ import annotations

from array import array
import argparse
import csv
from dataclasses import dataclass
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
from selection_catalogue import DIAGNOSTIC_SELECTIONS, diagnostic_selection


RAW_SCORES = frozenset(("pb", "pc", "plight"))
SUPPORTED_CUTS = frozenset((*RAW_SCORES, *BLEP_GN2_SCORE_RECO))


@dataclass(slots=True)
class WeightedYield:
    sumw: float = 0.0
    sumw2: float = 0.0

    def add(self, weight: float, variance: float) -> None:
        if not math.isfinite(weight) or not math.isfinite(variance) or variance < 0:
            raise RuntimeError(f"Invalid sparse weight/Sumw2: {weight}, {variance}")
        self.sumw += weight
        self.sumw2 += variance

    @property
    def effective_entries(self) -> float:
        return self.sumw * self.sumw / self.sumw2 if self.sumw2 > 0 else 0.0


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
    cut_bin = int(score_axis.FindFixBin(threshold))
    if float(score_axis.GetBinLowEdge(cut_bin)) != threshold:
        source.Close()
        raise ValueError(f"Cut {threshold} is not an exact {score} axis boundary in {key}")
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
            ("high", cut_bin, score_axis.GetNbins()),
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
        score_axis.SetRange(1, score_axis.GetNbins())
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
    coordinates = array("i", [0] * schema.ndim)
    selected = diagnostic_selection(selection)
    role_axis = schema.axis_index(role)
    rank_axis = schema.axis_index("w_rank")
    status_axis = schema.axis_index("status")
    values, weights = [], []
    try:
        for linear in range(int(parent.GetNbins())):
            weight = float(parent.GetBinContent(linear, coordinates))
            rank = _centre(parent, rank_axis, coordinates[rank_axis])
            status = round(_centre(parent, status_axis, coordinates[status_axis]))
            if selected.accepts_rank(rank) and (role == "status" or status == 0):
                values.append(_centre(parent, role_axis, coordinates[role_axis]))
                weights.append(weight)
    finally:
        parent.Delete()
        source.Close()
    return values, weights


def _make_plots(output_dir: Path, sample_cells, raw_sample_cells, sample_paths,
                cut_rows, migration_rows, effective_rows, selection: str) -> None:
    import matplotlib.pyplot as plt

    output_dir.mkdir(parents=True, exist_ok=True)
    raw_schema = BLEP_GN2_RAW_TRUTH
    raw_axes = {
        "pb": raw_schema.axis_index("pb"), "pc": raw_schema.axis_index("pc"),
        "pu": None, "ptau": None, "plight": raw_schema.axis_index("plight"),
    }
    # pu and ptau are read from the centrally registered 1D products; the compact
    # sparse stores their exact sum only to control output size.
    for raw, axis in raw_axes.items():
        fig, ax = plt.subplots(figsize=(6.8, 4.8))
        for sample, cells in raw_sample_cells.items():
            if axis is None:
                values, weights = _monitor_values(sample_paths[sample], raw, selection)
            else:
                status = raw_schema.axis_index("status")
                values = [cell[0][axis] for cell in cells if round(cell[0][status]) == 0]
                weights = [cell[1] for cell in cells if round(cell[0][status]) == 0]
            ax.hist(values, bins=40, range=(0, 1), weights=weights, histtype="step", label=sample)
        ax.set_xlabel(raw); ax.set_ylabel("weighted events"); ax.legend(); fig.tight_layout()
        fig.savefig(output_dir / f"blep_gn2_{raw}_data_mc.png", dpi=160); plt.close(fig)

    for score, definition in SCORE_REGISTRY.items():
        axis = _score_axis(score, True)
        fig, ax = plt.subplots(figsize=(7, 4.8))
        nominal = sample_cells["nominal"][score]
        status = _status_axis(score, True)
        for flavour in ("b", "c", "light", "other"):
            cells = [cell for cell in nominal if _flavour(cell[0][-1]) == flavour and round(cell[0][status]) == 0]
            ax.hist([cell[0][axis] for cell in cells], bins=40,
                    range=definition.plotting_limits, weights=[cell[1] for cell in cells],
                    histtype="step", label=flavour)
        ax.set_xlabel(definition.display_name); ax.set_ylabel("weighted events"); ax.legend(); fig.tight_layout()
        ax.figure.savefig(output_dir / f"blep_{score}_flavour_composition.png", dpi=160)
        plt.close(fig)

    def grouped_plot(filename, rows, title, value):
        fig, ax = plt.subplots(figsize=(8.5, 4.8))
        for score in SCORE_REGISTRY:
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
        ax.set_xticks(range(len(SCORE_REGISTRY)), SCORE_REGISTRY, rotation=25)
        ax.set_ylabel("weighted yield"); ax.legend(); fig.tight_layout(); fig.savefig(output_dir / filename, dpi=160)
        plt.close(fig)


def _build_selection(nominal: Path, alternative: Path, output_dir: Path,
                     selection: str, extra_samples: dict[str, Path]) -> dict:
    started = perf_counter()
    samples = {"nominal": nominal, "alternative": alternative}
    cut_rows = []
    invalid_rows = []
    effective_rows = []
    composition_rows = []
    totals = {}
    sample_cells = {
        sample: {
            score: list(iter_cells(path, score, truth=True, selection=selection))
            for score in SCORE_REGISTRY
        }
        for sample, path in samples.items()
    }
    plot_paths = {**samples, **extra_samples}
    raw_sample_cells = {
        sample: list(iter_cells(path, "pc", truth=False, selection=selection))
        for sample, path in plot_paths.items()
    }
    for sample, path in samples.items():
        totals[sample] = {score: len(cells) for score, cells in sample_cells[sample].items()}
        for score, cuts in CANDIDATE_CUTS.items():
            cells = sample_cells[sample][score]
            for threshold in cuts:
                yields = exact_cut_yields(
                    path, score, threshold, truth=True, selection=selection
                )
                cut_rows.append({
                    "sample": sample, "score": score, "threshold": threshold,
                    **{f"{part}_{field}": getattr(yields[part], field)
                       for part in ("low", "high", "invalid") for field in ("sumw", "sumw2")},
                })
            by_flavour = {}
            for values, weight, variance in cells:
                flavour = _flavour(values[-1])
                item = by_flavour.setdefault(flavour, WeightedYield())
                item.add(weight, variance)
            for flavour, item in sorted(by_flavour.items()):
                composition_rows.append({
                    "sample": sample, "score": score, "flavour": flavour,
                    "sumw": item.sumw, "sumw2": item.sumw2,
                    "effective_entries": item.effective_entries,
                })
                effective_rows.append(composition_rows[-1].copy())
        by_status = {}
        cells = sample_cells[sample]["pc"]
        for values, weight, variance in cells:
            status_axis = BLEP_GN2_RAW_TRUTH.axis_index("status")
            item = by_status.setdefault(round(values[status_axis]), WeightedYield())
            item.add(weight, variance)
        for status, item in sorted(by_status.items()):
            invalid_rows.append({"sample": sample, "status": status, "sumw": item.sumw, "sumw2": item.sumw2})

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
        output_dir, sample_cells, raw_sample_cells, plot_paths, cut_rows, migration_rows,
        effective_rows, selection,
    )
    return {"filled_cells": totals, "wall_seconds": perf_counter() - started}


def build_diagnostics(nominal: Path, alternative: Path, output_dir: Path,
                      selections: tuple[str, ...] = tuple(DIAGNOSTIC_SELECTIONS),
                      data: Path | None = None,
                      backgrounds: tuple[Path, ...] = ()) -> dict:
    extra_samples = {}
    if data is not None:
        extra_samples["data"] = data
    extra_samples.update({f"background_{index + 1}": path for index, path in enumerate(backgrounds)})
    reports = {}
    for selection in selections:
        descriptor = diagnostic_selection(selection)
        reports[selection] = _build_selection(
            nominal, alternative, output_dir / descriptor.output_token, selection,
            extra_samples,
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
    args = parser.parse_args(argv)
    print(build_diagnostics(
        args.nominal, args.alternative, args.output_dir,
        tuple(args.selection) if args.selection else tuple(DIAGNOSTIC_SELECTIONS),
        data=args.data, backgrounds=tuple(args.background),
    ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
