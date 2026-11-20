"""Choose common non-negative Zll SV-mass bins from configured ROOT inputs."""

from __future__ import annotations

from array import array
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
import uuid

from mapped_templates import parent_path


BINNING_OBJECT = "zll_sv_binning"


def _axis_edges(histogram) -> tuple[float, ...]:
    axis = histogram.GetXaxis()
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, int(histogram.GetNbinsX()) + 2)
    )


def _hist_paths(directory, prefix=""):
    for key in directory.GetListOfKeys() or ():
        name = str(key.GetName())
        path = f"{prefix}{name}"
        obj = directory.Get(name)
        if obj.InheritsFrom("TDirectory"):
            yield from _hist_paths(obj, path + "/")
        elif path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt"):
            yield path, obj


def _valid_histogram(histogram, context: str) -> tuple[float, ...]:
    if (
        not histogram
        or not histogram.InheritsFrom("TH1")
        or histogram.GetDimension() != 1
    ):
        raise TypeError(f"Expected one-dimensional SV histogram: {context}")
    if histogram.GetSumw2N() <= 0 and (
        histogram.GetEntries() != 0
        or any(
            float(histogram.GetBinContent(index)) != 0.0
            for index in range(int(histogram.GetNbinsX()) + 2)
        )
    ):
        raise ValueError(f"Nonempty SV histogram has no Sumw2: {context}")
    values = []
    for index in range(int(histogram.GetNbinsX()) + 2):
        value = float(histogram.GetBinContent(index))
        error = float(histogram.GetBinError(index))
        if not math.isfinite(value) or not math.isfinite(error) or error < 0:
            raise ValueError(
                f"Non-finite SV bin: {context}, bin={index}, "
                f"sumw={value}, error={error}"
            )
        if index in (0, int(histogram.GetNbinsX()) + 1) and value < 0:
            raise ValueError(
                f"Negative SV underflow/overflow cannot be merged into the "
                f"configured mass range: {context}, bin={index}, sumw={value}"
            )
        values.append(value)
    return tuple(values)


def _onto_edges(
    source_edges: tuple[float, ...], values: tuple[float, ...],
    target_edges: tuple[float, ...], context: str,
) -> tuple[float, ...]:
    if source_edges[0] != target_edges[0] or source_edges[-1] != target_edges[-1]:
        raise ValueError(f"SV mass ranges differ within one parent: {context}")
    positions = {edge: index for index, edge in enumerate(source_edges)}
    if any(edge not in positions for edge in target_edges):
        raise ValueError(f"Common SV edge is unavailable in a source histogram: {context}")
    output = []
    for low, high in zip(target_edges, target_edges[1:]):
        first, last = positions[low], positions[high]
        output.append(math.fsum(values[first:last]))
    return tuple(output)


def maximal_nonnegative_partition(
    edges: tuple[float, ...],
    distributions: tuple[tuple[str, tuple[float, ...]], ...],
    *,
    context: str,
) -> tuple[float, ...]:
    """Keep the largest number of contiguous bins valid for every input."""
    bins = len(edges) - 1
    if bins < 1 or any(len(values) != bins for _, values in distributions):
        raise ValueError(f"Inconsistent SV arrays for {context}")

    best = [-1] * (bins + 1)
    previous = [-1] * (bins + 1)
    best[0] = 0
    for end in range(1, bins + 1):
        for start in range(end):
            if best[start] < 0:
                continue
            valid = all(
                math.fsum(values[start:end]) >= 0.0
                for _, values in distributions
            )
            candidate = best[start] + 1
            if valid and (
                candidate > best[end]
                or (candidate == best[end] and start > previous[end])
            ):
                best[end] = candidate
                previous[end] = start
    if best[bins] < 0:
        totals = sorted(
            (math.fsum(values), label)
            for label, values in distributions
        )
        raise ValueError(
            f"No non-negative contiguous SV binning exists for {context}; "
            f"lowest parent total={totals[0] if totals else 'no inputs'}"
        )

    boundaries = [bins]
    cursor = bins
    while cursor:
        cursor = previous[cursor]
        if cursor < 0:
            raise RuntimeError(f"Broken SV binning solution for {context}")
        boundaries.append(cursor)
    boundaries.reverse()
    return tuple(edges[index] for index in boundaries)


def plan_zll_binning(files) -> tuple[dict[str, tuple[float, ...]], dict]:
    """Plan one maximally fine valid binning per unsplit flavour×pT×PCBT parent."""
    import ROOT

    files = tuple(Path(path) for path in files)
    records: dict[str, list[tuple[str, tuple[float, ...], tuple[float, ...]]]] = {}
    negative_bins = 0
    for path in files:
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise OSError(f"Cannot open Zll SV binning input: {path}")
        try:
            if not root_file.GetDirectory("pTSplits"):
                raise ValueError(f"Missing pTSplits directory: {path}")
            for object_path, histogram in _hist_paths(
                root_file.GetDirectory("pTSplits"), "pTSplits/"
            ):
                context = f"{path}:{object_path}"
                edges = _axis_edges(histogram)
                values_with_flow = _valid_histogram(histogram, context)
                values = values_with_flow[1:-1]
                negative_bins += sum(value < 0 for value in values)
                key = parent_path(object_path)
                records.setdefault(key, []).append((context, edges, values))
        finally:
            root_file.Close()

    if not records:
        raise ValueError("No fitted Zll SV histograms found for shape binning")

    result: dict[str, tuple[float, ...]] = {}
    summary = {}
    failures = []
    for key, entries in sorted(records.items()):
        ranges = {(edges[0], edges[-1]) for _, edges, _ in entries}
        if len(ranges) != 1:
            raise ValueError(f"Incompatible SV mass ranges for parent {key}: {ranges}")
        common = set(entries[0][1])
        for _, edges, _ in entries[1:]:
            common.intersection_update(edges)
        common_edges = tuple(sorted(common))
        if len(common_edges) < 2:
            raise ValueError(f"No shared SV mass edges for parent {key}")
        distributions = tuple(
            (
                context,
                _onto_edges(edges, values, common_edges, context),
            )
            for context, edges, values in entries
        )
        try:
            output_edges = maximal_nonnegative_partition(
                common_edges, distributions, context=key
            )
        except ValueError as exc:
            failures.append(str(exc))
            continue
        result[key] = output_edges
        summary[key] = {
            "input_bins": len(common_edges) - 1,
            "output_bins": len(output_edges) - 1,
            "edges_mev": list(output_edges),
            "histograms_checked": len(entries),
        }
    if failures:
        raise ValueError(
            f"No valid non-negative Zll SV binning for {len(failures)} "
            "parent(s):\n" + "\n".join(failures[:20])
        )
    return result, {
        "algorithm": "maximum_number_of_contiguous_nonnegative_bins",
        "negative_input_bins": negative_bins,
        "parent_count": len(result),
        "parents": summary,
        "source_files": sorted(Path(path).name for path in files),
    }


def _sumw_sumw2(histogram) -> tuple[float, float]:
    count = int(histogram.GetNbinsX())
    return (
        math.fsum(float(histogram.GetBinContent(index)) for index in range(count + 2)),
        math.fsum(float(histogram.GetBinError(index)) ** 2 for index in range(count + 2)),
    )


def apply_zll_binning_file(path, edges_by_parent, *, metadata=None) -> dict:
    """Rebin every fitted SV object with its shared parent plan and check closure."""
    import ROOT

    path = Path(path)
    root_file = ROOT.TFile.Open(str(path), "UPDATE")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot update Zll SV input: {path}")
    changed = 0
    histogram_count = 0
    try:
        directory = root_file.GetDirectory("pTSplits")
        if not directory:
            raise ValueError(f"Missing pTSplits directory: {path}")
        objects = list(_hist_paths(directory, "pTSplits/"))
        if not objects:
            raise ValueError(f"No fitted Zll SV histograms found: {path}")
        histogram_count = len(objects)
        for object_path, histogram in objects:
            context = f"{path}:{object_path}"
            key = parent_path(object_path)
            if key not in edges_by_parent:
                raise ValueError(f"Missing shared binning for {context}; parent={key}")
            values = _valid_histogram(histogram, context)
            input_edges = _axis_edges(histogram)
            output_edges = tuple(float(edge) for edge in edges_by_parent[key])
            if (
                output_edges[0] != input_edges[0]
                or output_edges[-1] != input_edges[-1]
                or any(edge not in input_edges for edge in output_edges)
            ):
                raise ValueError(
                    f"Binning is incompatible with {context}: "
                    f"input={input_edges}, requested={output_edges}"
                )
            before = _sumw_sumw2(histogram)
            if input_edges != output_edges:
                temporary_name = f"__svbin_{uuid.uuid4().hex}"
                rebinned = histogram.Rebin(
                    len(output_edges) - 1,
                    temporary_name,
                    array("d", output_edges),
                )
                if not rebinned or rebinned.GetDimension() != 1:
                    raise RuntimeError(f"ROOT failed to rebin {context}")
                rebinned.SetDirectory(0)
                rebinned.SetName(object_path.rsplit("/", 1)[-1])
                target_directory = root_file.GetDirectory(
                    object_path.rsplit("/", 1)[0]
                )
                target_directory.cd()
                if rebinned.Write(
                    rebinned.GetName(), ROOT.TObject.kOverwrite
                ) <= 0:
                    raise OSError(f"Cannot write rebinned histogram: {context}")
                after = _sumw_sumw2(rebinned)
                if any(
                    not math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-10)
                    for a, b in zip(before, after)
                ):
                    raise RuntimeError(
                        f"SV rebin does not preserve SumW/SumW2: {context}, "
                        f"before={before}, after={after}"
                    )
                if _axis_edges(rebinned) != output_edges:
                    raise RuntimeError(f"SV rebin edges do not close: {context}")
                checked = _valid_histogram(rebinned, context)
                rebinned.Delete()
                changed += 1
            else:
                checked = values
            if any(value < 0 for value in checked):
                bad = next(index for index, value in enumerate(checked) if value < 0)
                raise ValueError(
                    f"Negative expected SV bin remains after merging: "
                    f"{context}, bin={bad}, sumw={checked[bad]}"
                )

        if metadata is not None:
            payload = {
                "version": 1,
                "edges_by_parent": {
                    key: list(edges) for key, edges in sorted(edges_by_parent.items())
                },
                **metadata,
            }
            root_file.cd()
            ROOT.TObjString(
                json.dumps(payload, sort_keys=True, separators=(",", ":"))
            ).Write(BINNING_OBJECT, ROOT.TObject.kOverwrite)
        root_file.Flush()
    finally:
        root_file.Close()

    check = ROOT.TFile.Open(str(path), "READ")
    if not check or check.IsZombie():
        raise OSError(f"Cannot reopen staged Zll SV input: {path}")
    try:
        for object_path, histogram in _hist_paths(
            check.GetDirectory("pTSplits"), "pTSplits/"
        ):
            key = parent_path(object_path)
            context = f"{path}:{object_path}"
            if _axis_edges(histogram) != tuple(edges_by_parent[key]):
                raise RuntimeError(f"Persisted SV rebin edges do not close: {context}")
            values = _valid_histogram(histogram, context)
            if any(value < 0 for value in values):
                raise ValueError(f"Negative persisted SV bin: {context}")
    finally:
        check.Close()
    return {
        "file": str(path),
        "histograms": histogram_count,
        "rebinned": changed,
    }


def read_zll_binning(path) -> dict | None:
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open Zll binning metadata: {path}")
    try:
        metadata = root_file.Get(BINNING_OBJECT)
        if not metadata:
            return None
        if metadata.ClassName() != "TObjString":
            raise TypeError(f"Invalid {BINNING_OBJECT} object in {path}")
        value = json.loads(str(metadata.GetString().Data()))
        if value.get("version") != 1 or not isinstance(
            value.get("edges_by_parent"), dict
        ):
            raise ValueError(f"Unsupported Zll binning metadata in {path}")
        return value
    finally:
        root_file.Close()


def require_shared_zll_binning(files) -> dict:
    """Require the exact complete Zll split inventory to share one binning plan."""
    files = tuple(Path(path) for path in files)
    if not files:
        raise ValueError("No configured Zll files for shared SV-binning validation")
    expected_sources = sorted(path.name for path in files)
    reference = None
    for path in files:
        if not path.is_file():
            raise FileNotFoundError(f"Configured Zll split file is missing: {path}")
        metadata = read_zll_binning(path)
        if metadata is None:
            raise ValueError(
                f"Shared Zll SV binning is missing from {path}; run make-inputs zll "
                "over the complete configured inventory without --only"
            )
        if metadata.get("source_files") != expected_sources:
            raise ValueError(
                f"Shared Zll SV binning in {path} was planned for "
                f"{metadata.get('source_files')}, expected {expected_sources}"
            )
        if reference is None:
            reference = metadata
        elif metadata != reference:
            raise ValueError(
                f"Zll SV-binning metadata differ across configured files: {path}"
            )
    return reference


def rebin_zll_files(files) -> dict:
    """Stage, validate and atomically replace the configured Zll split files."""
    files = tuple(Path(path) for path in files)
    if not files or any(not path.is_file() for path in files):
        missing = [str(path) for path in files if not path.is_file()]
        raise FileNotFoundError(f"Zll split files missing before shape binning: {missing}")
    if len({path.parent.resolve() for path in files}) != 1:
        raise ValueError("Configured Zll split files must share one output directory")
    metadata = [read_zll_binning(path) for path in files]
    if any(item is None for item in metadata) and any(item is not None for item in metadata):
        raise RuntimeError(
            "Zll split directory has a partial SV-binning publication; "
            "rebuild all inputs with --force before continuing"
        )

    edges_by_parent, report = plan_zll_binning(files)
    if metadata and metadata[0] is not None:
        stored = metadata[0]
        if any(item != stored for item in metadata[1:]):
            raise RuntimeError(
                "Zll split files have inconsistent SV-binning metadata; "
                "rebuild all inputs with --force"
            )
        if stored.get("source_files") != sorted(path.name for path in files):
            raise RuntimeError(
                "Configured Zll input inventory differs from stored SV binning; "
                "rebuild all inputs with --force"
            )
        stored_edges = {
            key: tuple(float(edge) for edge in edges)
            for key, edges in stored["edges_by_parent"].items()
        }
        if edges_by_parent != stored_edges:
            raise RuntimeError(
                "Current Zll split contents disagree with stored SV binning; "
                "rebuild all inputs with --force"
            )
        report["status"] = "already_validated"
        return report

    report["status"] = "validated_and_published"
    staging = Path(
        tempfile.mkdtemp(prefix=".zll-sv-binning-", dir=files[0].parent)
    )
    try:
        staged = []
        file_reports = []
        for source in files:
            target = staging / source.name
            shutil.copy2(source, target)
            result = apply_zll_binning_file(
                target,
                edges_by_parent,
                metadata=report,
            )
            staged.append((target, source))
            file_reports.append(result)
        for target, source in staged:
            os.replace(target, source)
        report["files"] = file_reports
        return report
    finally:
        shutil.rmtree(staging, ignore_errors=True)


def _root_objects(root_file, prefix=""):
    objects = {}
    for key in root_file.GetListOfKeys() or ():
        name = str(key.GetName())
        if not prefix and name == BINNING_OBJECT:
            continue
        obj = root_file.Get(name)
        path = f"{prefix}{name}"
        if obj.InheritsFrom("TDirectory"):
            objects.update(_root_objects(obj, path + "/"))
        else:
            objects[path] = obj
    return objects


def validate_rebinned_zll_output(
    source_path,
    output_path,
    schemes,
    is_data,
    score_projections,
    raw_zll_splits,
    *,
    joint_hier3=None,
    nominal_only=False,
) -> dict:
    """Reproject a compact parent, apply the stored plan and compare every object."""
    import ROOT

    from compact_projection import project_compact_parents

    metadata = read_zll_binning(output_path)
    if metadata is None:
        raise ValueError(f"Missing {BINNING_OBJECT} metadata: {output_path}")
    edges_by_parent = {
        key: tuple(float(edge) for edge in edges)
        for key, edges in metadata["edges_by_parent"].items()
    }
    with tempfile.TemporaryDirectory(prefix=".zll-sv-validation-") as folder:
        expected_path = Path(folder) / "expected.root"
        project_compact_parents(
            Path(source_path),
            expected_path,
            "zll",
            schemes,
            is_data,
            score_projections=score_projections,
            raw_zll_splits=raw_zll_splits,
            nominal_only=nominal_only,
        )
        joint_hier3 = joint_hier3 or {}
        filename = Path(source_path).name
        if filename in joint_hier3.get("parent_files", ()):
            from zll_hier3_projection import project_hier3_parent

            project_hier3_parent(source_path, expected_path)
        elif filename in joint_hier3.get("files", {}):
            from zll_hier3_projection import project_hier3

            project_hier3(
                Path(joint_hier3["source_dir"])
                / joint_hier3["files"][filename],
                expected_path,
            )
        apply_zll_binning_file(
            expected_path, edges_by_parent, metadata=None
        )

        expected = ROOT.TFile.Open(str(expected_path), "READ")
        actual = ROOT.TFile.Open(str(output_path), "READ")
        if not expected or expected.IsZombie() or not actual or actual.IsZombie():
            raise OSError(
                f"Cannot compare rebinned Zll files: {expected_path}, {output_path}"
            )
        try:
            expected_objects = _root_objects(expected)
            actual_objects = _root_objects(actual)
            if set(expected_objects) != set(actual_objects):
                raise RuntimeError(
                    f"Rebinned Zll object inventory differs: "
                    f"missing={sorted(set(expected_objects) - set(actual_objects))[:5]}, "
                    f"extra={sorted(set(actual_objects) - set(expected_objects))[:5]}"
                )
            for path, reference in expected_objects.items():
                result = actual_objects[path]
                if reference.ClassName() != result.ClassName():
                    raise TypeError(
                        f"Rebinned Zll ROOT class differs: {path}, "
                        f"expected={reference.ClassName()}, found={result.ClassName()}"
                    )
                if not reference.InheritsFrom("TH1"):
                    continue
                if reference.GetDimension() != result.GetDimension():
                    raise TypeError(f"Rebinned Zll dimension differs: {path}")
                if _axis_edges(reference) != _axis_edges(result):
                    raise RuntimeError(f"Rebinned Zll edges differ: {path}")
                for index in range(int(reference.GetNbinsX()) + 2):
                    left = (
                        float(reference.GetBinContent(index)),
                        float(reference.GetBinError(index)),
                    )
                    right = (
                        float(result.GetBinContent(index)),
                        float(result.GetBinError(index)),
                    )
                    if any(
                        not math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)
                        for a, b in zip(left, right)
                    ):
                        raise RuntimeError(
                            f"Rebinned Zll content/error mismatch: {output_path}:{path}, "
                            f"bin={index}, expected={left}, actual={right}"
                        )
            return {
                "closure_checks": len(expected_objects),
                "sv_binning_parents": len(edges_by_parent),
                "sv_binning_status": "source_reprojection_and_rebin_closure_passed",
            }
        finally:
            expected.Close()
            actual.Close()
