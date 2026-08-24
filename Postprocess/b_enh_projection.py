"""Projection of canonical single-b selections into a temporary split file."""

from __future__ import annotations

import math
from pathlib import Path

from b_enh_selections import (
    BEnhSelection,
    DIRECT_WMAX_PARTITION_WPS,
    built_wmax_categories,
    require_axis_edges,
)
from selection_catalogue import wmax_partition_categories


_MLB_BINS = ((0.0, 60.0, "0to60"), (60.0, 100.0, "60to100"),
             (100.0, 150.0, "100to150"), (150.0, None, "150toinf"))


def _selected_axis_bins(axis, low: float, high: float) -> tuple[int, int]:
    first = int(axis.FindFixBin(low))
    last = int(axis.FindFixBin(math.nextafter(high, -math.inf)))
    if first < 1 or last > axis.GetNbins() or first > last:
        raise RuntimeError(f"Requested interval [{low}, {high}) is unavailable")
    if axis.GetBinLowEdge(first) != low or axis.GetBinUpEdge(last) != high:
        raise RuntimeError(
            f"Requested exact interval [{low}, {high}) is not represented by axis edges"
        )
    return first, last


def _validate_projection(histogram, context: str) -> tuple[float, float]:
    total = error2 = 0.0
    for index in range(histogram.GetNbinsX() + 2):
        content = float(histogram.GetBinContent(index))
        error = float(histogram.GetBinError(index))
        if not math.isfinite(content) or not math.isfinite(error):
            raise RuntimeError(f"Non-finite content or uncertainty in {context}, bin {index}")
        total += content
        error2 += error * error
    return total, error2


SINGLE_PREFIX = (
    "hist_nd_jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_"
    "probe_HyPER_m_lb_vs_profile_bHad_HyPER_GN2_discriminant_vs_"
    "profile_min_W_HyPER_GN2_discriminant_vs_"
    "profile_max_W_HyPER_GN2_discriminant_"
)
RANK_PREFIX = (
    "hist_nd_jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_"
    "max_W_HyPER_GN2_WP_rank_vs_probe_HyPER_m_lb_"
)
WP_RANK = {"WP90": 0, "WP85": 1, "WP77": 2}


def _axis_edges(axis) -> tuple[float, ...]:
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, axis.GetNbins() + 1)
    ) + (float(axis.GetBinUpEdge(axis.GetNbins())),)


def _set_selection_ranges(parent, selection: BEnhSelection) -> None:
    bhad_axis, min_axis, max_axis = (parent.GetAxis(index) for index in (3, 4, 5))
    for axis in (bhad_axis, min_axis, max_axis):
        require_axis_edges(selection, _axis_edges(axis))
    if selection.bhad_gt is not None:
        first = int(bhad_axis.FindFixBin(selection.bhad_gt))
        if bhad_axis.GetBinLowEdge(first) != selection.bhad_gt:
            raise RuntimeError(f"Exact bHad threshold {selection.bhad_gt:g} is unavailable")
        bhad_axis.SetRange(first, bhad_axis.GetNbins())
    if selection.w_min_lt is not None:
        last = int(min_axis.FindFixBin(math.nextafter(selection.w_min_lt, -math.inf)))
        if min_axis.GetBinUpEdge(last) != selection.w_min_lt:
            raise RuntimeError(f"Exact minimum-W threshold {selection.w_min_lt:g} is unavailable")
        min_axis.SetRange(1, last)
    if selection.w_max_lt is not None:
        last = int(max_axis.FindFixBin(math.nextafter(selection.w_max_lt, -math.inf)))
        if max_axis.GetBinUpEdge(last) != selection.w_max_lt:
            raise RuntimeError(f"Exact maximum-W threshold {selection.w_max_lt:g} is unavailable")
        max_axis.SetRange(1, last)


def _reset(parent) -> None:
    for dimension in range(parent.GetNdimensions()):
        parent.GetAxis(dimension).SetRange(0, 0)


def _set_wmax_category_range(parent, category) -> None:
    axis = parent.GetAxis(5)
    edges = _axis_edges(axis)
    for boundary in (category.low, category.high):
        if boundary is not None and boundary not in edges:
            raise RuntimeError(
                f"Exact WMax category boundary {boundary:g} is unavailable for {category.token}"
            )
    # Base projections include score flow bins.  Assign underflow to the open
    # first interval and overflow to the open last interval exactly once so
    # the exhaustive category union retains the complete Base population.
    first = 0 if category.low is None else int(axis.FindFixBin(category.low))
    last = axis.GetNbins() + 1 if category.high is None else int(
        axis.FindFixBin(math.nextafter(category.high, -math.inf))
    )
    if first > last:
        raise RuntimeError(f"Empty WMax category interval for {category.token}")
    if category.low is not None and axis.GetBinLowEdge(first) != category.low:
        raise RuntimeError(f"Incorrect lower WMax category boundary for {category.token}")
    if category.high is not None and axis.GetBinUpEdge(last) != category.high:
        raise RuntimeError(f"Incorrect upper WMax category boundary for {category.token}")
    axis.SetRange(first, last)


def _single_regions(nominal) -> tuple[str, ...]:
    regions = []
    for key in nominal.GetListOfKeys() or []:
        region = str(key.GetName())
        directory = nominal.GetDirectory(region)
        if (
            region.startswith("Electron_basic_final_HyPER_B")
            and directory
            and directory.GetKey(SINGLE_PREFIX + region)
        ):
            regions.append(region)
    if not regions:
        raise RuntimeError("No compact single-b selection parents were found")
    return tuple(sorted(regions))


def _selection_region(region: str, selection: BEnhSelection) -> str:
    stem = "Electron_basic_final_HyPER_B"
    if not region.startswith(stem):
        raise ValueError(region)
    return region.replace(stem, f"{stem}_{selection.token}", 1)


def _write_projection(destination, region: str, name: str, histogram,
                      written: set[str]) -> None:
    key = f"pTSplits/{region}/{name}"
    if key in written or destination.Get(key):
        raise RuntimeError(f"Duplicate derived-selection output key: {key}")
    written.add(key)
    histogram.SetDirectory(0)
    histogram.SetName(name)
    histogram.SetTitle(name)
    if histogram.GetSumw2N() <= 0:
        total, error2 = _validate_projection(histogram, key)
        if histogram.GetEntries() != 0 or total != 0 or error2 != 0:
            raise RuntimeError(
                f"Non-empty derived selection has no Sumw2 storage: {key}"
            )
        # ROOT may omit Sumw2 when a sparse projection is exactly empty.
        # Allocating the all-zero array preserves the exact empty uncertainty.
        histogram.Sumw2()
    # Validate every output here.  Independent source closure is deliberately
    # performed once at file level by the split validator, while the compact
    # rank and fine-score WAnti parents are compared independently in the
    # rank/raw equivalence audit.  Rescanning every THnSparse cell for every
    # individual projection is prohibitively expensive for production MC.
    _validate_projection(histogram, key)
    split = destination.GetDirectory("pTSplits") or destination.mkdir("pTSplits")
    directory = split.GetDirectory(region) or split.mkdir(region)
    directory.cd()
    histogram.Write(name)


def append_b_enh_selections(
    source_path: Path,
    split_path: Path,
    selections: dict[str, BEnhSelection],
    pt_edges: tuple[float, ...],
    wmax_partitions: tuple[tuple[str, ...], ...],
) -> dict:
    """Append selections to an unpublished split file.

    The caller owns validation and the single final ``os.replace`` publication.
    Current FastFrames parents exist only under NOSYS, so this function makes
    no unsupported baseline-systematic substitution.
    """
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    nominal = source.GetDirectory("NOSYS") if source and not source.IsZombie() else None
    if not nominal:
        if source:
            source.Close()
        raise RuntimeError(f"Missing NOSYS directory in {source_path}")
    destination = ROOT.TFile.Open(str(split_path), "UPDATE")
    if not destination or destination.IsZombie():
        source.Close()
        raise RuntimeError(f"Cannot update temporary split file {split_path}")
    written: set[str] = set()
    count = 0
    try:
        for region in _single_regions(nominal):
            region_directory = nominal.GetDirectory(region)
            parent = region_directory.GetKey(SINGLE_PREFIX + region).ReadObj()
            if not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != 6:
                raise RuntimeError(f"Expected 6D compact single-b parent for {region}")
            raw_selections = {
                token: selection for token, selection in selections.items()
                if selection.wp_rank is None
            }
            for selection in raw_selections.values():
                _set_selection_ranges(parent, selection)
                output_region = _selection_region(region, selection)
                for low, high in zip(pt_edges, pt_edges[1:]):
                    parent.GetAxis(1).SetRange(
                        *_selected_axis_bins(parent.GetAxis(1), low, high)
                    )
                    name = f"jet_bLep_SV_mass_pt{low:g}to{high:g}_{output_region}"
                    projection = parent.Projection(0)
                    try:
                        _write_projection(
                            destination, output_region, name, projection, written,
                        )
                        count += 1
                    finally:
                        projection.Delete()
                # Mirror the ordinary m_lb splitter inventory exactly: it is
                # booked for the inclusive base and the pass-PCBT100 parents.
                if region == "Electron_basic_final_HyPER_B" or "passPCBTWP100" in region:
                    for mlb_low, mlb_high, label in _MLB_BINS:
                        first = parent.GetAxis(2).FindFixBin(mlb_low)
                        last = (
                            parent.GetAxis(2).GetNbins() + 1
                            if mlb_high is None
                            else parent.GetAxis(2).FindFixBin(
                                math.nextafter(mlb_high, -math.inf)
                            )
                        )
                        parent.GetAxis(2).SetRange(first, last)
                        for low, high in zip(pt_edges, pt_edges[1:]):
                            parent.GetAxis(1).SetRange(
                                *_selected_axis_bins(parent.GetAxis(1), low, high)
                            )
                            name = (
                                f"jet_bLep_SV_mass_pt{low:g}to{high:g}_mLB_{label}_"
                                f"{output_region}"
                            )
                            projection = parent.Projection(0)
                            try:
                                _write_projection(
                                    destination, output_region, name, projection,
                                    written,
                                )
                                count += 1
                            finally:
                                projection.Delete()
                _reset(parent)

            # Fit WMax categories are direct disjoint projections of the
            # six-dimensional raw-score parent.  Never derive a complement
            # through TH1 subtraction: that loses exact disjoint Sumw2.
            for category in built_wmax_categories(wmax_partitions).values():
                _set_wmax_category_range(parent, category)
                output_region = _selection_region(region, category)
                for low, high in zip(pt_edges, pt_edges[1:]):
                    parent.GetAxis(1).SetRange(
                        *_selected_axis_bins(parent.GetAxis(1), low, high)
                    )
                    name = f"jet_bLep_SV_mass_pt{low:g}to{high:g}_{output_region}"
                    projection = parent.Projection(0)
                    try:
                        _write_projection(destination, output_region, name, projection, written)
                        count += 1
                    finally:
                        projection.Delete()
                if region == "Electron_basic_final_HyPER_B" or "passPCBTWP100" in region:
                    for mlb_low, mlb_high, label in _MLB_BINS:
                        first = parent.GetAxis(2).FindFixBin(mlb_low)
                        last = parent.GetAxis(2).GetNbins() + 1 if mlb_high is None else parent.GetAxis(2).FindFixBin(math.nextafter(mlb_high, -math.inf))
                        parent.GetAxis(2).SetRange(first, last)
                        for low, high in zip(pt_edges, pt_edges[1:]):
                            parent.GetAxis(1).SetRange(*_selected_axis_bins(parent.GetAxis(1), low, high))
                            name = f"jet_bLep_SV_mass_pt{low:g}to{high:g}_mLB_{label}_{output_region}"
                            projection = parent.Projection(0)
                            try:
                                _write_projection(destination, output_region, name, projection, written)
                                count += 1
                            finally:
                                projection.Delete()
                _reset(parent)
            parent.Delete()

            rank_key = region_directory.GetKey(RANK_PREFIX + region)
            if not rank_key:
                raise RuntimeError(
                    f"Missing fixed-rank selection parent NOSYS/{region}/"
                    f"{RANK_PREFIX}{region}"
                )
            rank_parent = rank_key.ReadObj()
            if not rank_parent.InheritsFrom("THnBase") or rank_parent.GetNdimensions() != 4:
                raise RuntimeError(f"Expected 4D fixed-rank parent for {region}")
            rank_edges = _axis_edges(rank_parent.GetAxis(2))
            if rank_edges != (-1.5, -0.5, 0.5, 1.5, 2.5, 3.5):
                raise RuntimeError(
                    f"Unexpected max-W rank axis for {region}: {rank_edges}"
                )
            for selection in selections.values():
                if selection.wp_rank is None:
                    continue
                highest = WP_RANK[selection.wp_rank]
                # Bin 1 is the invalid sentinel rank -1.  Valid rank zero starts
                # at bin 2 and fixed selections include ranks through `highest`.
                rank_parent.GetAxis(2).SetRange(2, 2 + highest)
                output_region = _selection_region(region, selection)
                for low, high in zip(pt_edges, pt_edges[1:]):
                    rank_parent.GetAxis(1).SetRange(
                        *_selected_axis_bins(rank_parent.GetAxis(1), low, high)
                    )
                    name = f"jet_bLep_SV_mass_pt{low:g}to{high:g}_{output_region}"
                    projection = rank_parent.Projection(0)
                    try:
                        _write_projection(
                            destination, output_region, name, projection, written,
                        )
                        count += 1
                    finally:
                        projection.Delete()
                if region == "Electron_basic_final_HyPER_B" or "passPCBTWP100" in region:
                    for mlb_low, mlb_high, label in _MLB_BINS:
                        first = rank_parent.GetAxis(3).FindFixBin(mlb_low)
                        last = (
                            rank_parent.GetAxis(3).GetNbins() + 1
                            if mlb_high is None
                            else rank_parent.GetAxis(3).FindFixBin(
                                math.nextafter(mlb_high, -math.inf)
                            )
                        )
                        rank_parent.GetAxis(3).SetRange(first, last)
                        for low, high in zip(pt_edges, pt_edges[1:]):
                            rank_parent.GetAxis(1).SetRange(
                                *_selected_axis_bins(rank_parent.GetAxis(1), low, high)
                            )
                            name = (
                                f"jet_bLep_SV_mass_pt{low:g}to{high:g}_mLB_{label}_"
                                f"{output_region}"
                            )
                            projection = rank_parent.Projection(0)
                            try:
                                _write_projection(
                                    destination, output_region, name, projection,
                                    written,
                                )
                                count += 1
                            finally:
                                projection.Delete()
                _reset(rank_parent)
            rank_parent.Delete()
        if not written:
            raise RuntimeError(f"Selection projection produced zero objects for {source_path}")
        destination.Write()
    finally:
        destination.Close()
        source.Close()
    return {"selections": list(selections), "templates": count}


def _directory_histograms(ROOT, directory, *, context: str) -> set[str]:
    names: set[str] = set()
    for key in directory.GetListOfKeys() or []:
        name = str(key.GetName())
        if int(key.GetCycle()) != 1:
            raise RuntimeError(f"Duplicate ROOT cycle in {context}/{name}: {key.GetCycle()}")
        root_class = ROOT.gROOT.GetClass(str(key.GetClassName()))
        if not root_class or not root_class.InheritsFrom("TH1"):
            raise RuntimeError(
                f"Unexpected non-histogram object in {context}: {name} "
                f"({key.GetClassName()})"
            )
        histogram = key.ReadObj()
        try:
            if histogram.GetDimension() != 1:
                raise RuntimeError(f"Expected one-dimensional histogram: {context}/{name}")
            if histogram.GetSumw2N() <= 0:
                raise RuntimeError(f"Missing Sumw2 storage: {context}/{name}")
            _validate_projection(histogram, f"{context}/{name}")
        finally:
            histogram.Delete()
        names.add(name)
    return names


def _is_selected_region(
    region: str,
    selections: dict[str, BEnhSelection],
    wmax_partitions: tuple[tuple[str, ...], ...],
) -> bool:
    return any(
        region.startswith(f"Electron_basic_final_HyPER_B_{token}")
        for token in selections
    ) or any(
        region.startswith(f"Electron_basic_final_HyPER_B_{token}")
        for token in built_wmax_categories(wmax_partitions)
    )


def validate_b_enh_output(
    output_path: Path,
    selections: dict[str, BEnhSelection],
    wmax_partitions: tuple[tuple[str, ...], ...],
) -> dict[str, int]:
    """Require the exact selected-region inventory derived from baseline regions."""
    import ROOT

    root_file = ROOT.TFile.Open(str(output_path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Unreadable derived-selection output: {output_path}")
    try:
        split = root_file.GetDirectory("pTSplits")
        if not split:
            raise RuntimeError(f"Missing pTSplits directory in {output_path}")
        directory_keys = list(split.GetListOfKeys() or [])
        for key in directory_keys:
            if int(key.GetCycle()) != 1:
                raise RuntimeError(
                    f"Duplicate ROOT directory cycle in {output_path}: "
                    f"pTSplits/{key.GetName()}; cycle={key.GetCycle()}"
                )
        region_names = {
            str(key.GetName())
            for key in directory_keys
            if str(key.GetClassName()) in {"TDirectory", "TDirectoryFile"}
        }
        if any(region.startswith("DOUBLE_B_") for region in region_names):
            raise RuntimeError(f"Obsolete DOUBLE_B region found in {output_path}")

        base_regions = sorted(
            region for region in region_names
            if region.startswith("Electron_basic_final_HyPER_B")
            and not _is_selected_region(region, selections, wmax_partitions)
        )
        if not base_regions:
            raise RuntimeError(f"No baseline b-enhanced regions found in {output_path}")

        expected_by_region: dict[str, set[str]] = {}
        for base_region in base_regions:
            base_directory = split.GetDirectory(base_region)
            if not base_directory:
                raise RuntimeError(f"Missing baseline directory pTSplits/{base_region}")
            baseline_names = set()
            for key in base_directory.GetListOfKeys() or []:
                name = str(key.GetName())
                root_class = ROOT.gROOT.GetClass(str(key.GetClassName()))
                if (
                    not name.startswith("jet_bLep_SV_mass_pt")
                    or not name.endswith(f"_{base_region}")
                    or not root_class
                    or not root_class.InheritsFrom("TH1")
                ):
                    continue
                middle = name[
                    len("jet_bLep_SV_mass_pt") : -len(f"_{base_region}")
                ]
                # Derived WAnti parents retain the primary pT projection and
                # the maintained mLB subdivision.  Independent raw-GN2
                # secondary splits remain baseline-only by construction.
                if "_" not in middle or "_mLB_" in middle:
                    baseline_names.add(name)
            if not baseline_names:
                raise RuntimeError(
                    f"No baseline jet_bLep SV-mass pT histograms in "
                    f"pTSplits/{base_region}"
                )
            for token, selection in selections.items():
                selected_region = _selection_region(base_region, selection)
                expected_by_region[selected_region] = {
                    name.replace(base_region, selected_region, 1)
                    for name in baseline_names
                }
            for category in built_wmax_categories(wmax_partitions).values():
                selected_region = _selection_region(base_region, category)
                expected_by_region[selected_region] = {
                    name.replace(base_region, selected_region, 1)
                    for name in baseline_names
                }

        actual_selected = {
            region for region in region_names
            if _is_selected_region(region, selections, wmax_partitions)
        }
        missing_regions = sorted(set(expected_by_region) - actual_selected)
        extra_regions = sorted(actual_selected - set(expected_by_region))
        if missing_regions or extra_regions:
            raise RuntimeError(
                f"Derived-selection region inventory mismatch in {output_path}: "
                f"missing={missing_regions}, extra={extra_regions}"
            )

        counts = {token: 0 for token in selections}
        for region, expected_names in sorted(expected_by_region.items()):
            directory = split.GetDirectory(region)
            if not directory:
                raise RuntimeError(f"Missing selected directory pTSplits/{region}")
            actual_names = _directory_histograms(
                ROOT, directory, context=f"{output_path}:pTSplits/{region}"
            )
            missing = sorted(expected_names - actual_names)
            extra = sorted(actual_names - expected_names)
            if missing or extra:
                raise RuntimeError(
                    f"Selected histogram inventory mismatch for {region}: "
                    f"missing={missing}, extra={extra}"
                )
            token = next((
                token for token in selections
                if region.startswith(f"Electron_basic_final_HyPER_B_{token}")
            ), None)
            if token is not None:
                counts[token] += len(actual_names)

        if any(value == 0 for value in counts.values()):
            raise RuntimeError(f"Empty derived-selection inventory in {output_path}: {counts}")
        _validate_wmax_partition_closure(root_file, selections, wmax_partitions)
        return counts
    finally:
        root_file.Close()


def _hist_sumw_sumw2(hist) -> tuple[float, float]:
    sumw = sumw2 = 0.0
    for index in range(hist.GetNbinsX() + 2):
        value = float(hist.GetBinContent(index))
        error = float(hist.GetBinError(index))
        if not math.isfinite(value) or not math.isfinite(error):
            raise RuntimeError(f"Non-finite category closure content in bin {index}")
        sumw += value
        sumw2 += error * error
    return sumw, sumw2


def _validate_wmax_partition_closure(root_file, selections, wmax_partitions) -> None:
    """Prove direct WMax projections partition every base template in Sumw/Sumw2."""
    partitions = [wmax_partition_categories(item) for item in wmax_partitions]
    split = root_file.GetDirectory("pTSplits")
    if not split:
        raise RuntimeError("Missing pTSplits during WMax closure validation")
    source_regions = [
        str(key.GetName()) for key in split.GetListOfKeys() or []
        if str(key.GetName()).startswith("Electron_basic_final_HyPER_B")
        and not _is_selected_region(
            str(key.GetName()), selections, wmax_partitions
        )
    ]
    for base_region in source_regions:
        directory = split.GetDirectory(base_region)
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            if not name.startswith("jet_bLep_SV_mass_pt") or not name.endswith(f"_{base_region}"):
                continue
            middle = name[
                len("jet_bLep_SV_mass_pt") : -len(f"_{base_region}")
            ]
            if "_" in middle and "_mLB_" not in middle:
                continue
            baseline = key.ReadObj()
            try:
                base_sumw, base_sumw2 = _hist_sumw_sumw2(baseline)
            finally:
                baseline.Delete()
            for partition in partitions:
                category_sumw = category_sumw2 = 0.0
                for category in partition:
                    region = _selection_region(base_region, category)
                    hist = split.Get(f"{region}/{name.replace(base_region, region, 1)}")
                    if not hist:
                        raise RuntimeError(
                            f"Missing WMax category histogram for {category.token}: "
                            f"pTSplits/{region}/{name.replace(base_region, region, 1)}"
                        )
                    try:
                        sumw, sumw2 = _hist_sumw_sumw2(hist)
                    finally:
                        hist.Delete()
                    category_sumw += sumw
                    category_sumw2 += sumw2
                scale = max(1.0, abs(base_sumw), abs(base_sumw2))
                if not (
                    math.isclose(category_sumw, base_sumw, rel_tol=1.0e-10, abs_tol=scale * 1.0e-11)
                    and math.isclose(category_sumw2, base_sumw2, rel_tol=1.0e-10, abs_tol=scale * 1.0e-11)
                ):
                    raise RuntimeError(
                        "WMax direct-projection closure failed: "
                        f"base={base_region}/{name}, partition={[item.token for item in partition]}, "
                        f"sumw={category_sumw} vs {base_sumw}, "
                        f"sumw2={category_sumw2} vs {base_sumw2}"
                    )
