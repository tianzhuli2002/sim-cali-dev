"""Topology-independent compact-parent ROOT projection mechanics."""

from __future__ import annotations

import math


def _histogram_name(region: str, variables: tuple[str, ...]) -> str:
    return "hist_nd_" + "_vs_".join(variables) + "_" + region

def _read_parent(root_file, region: str, variables: tuple[str, ...]):
    directory = root_file.GetDirectory(f"NOSYS/{region}")
    path = f"NOSYS/{region}/{_histogram_name(region, variables)}"
    key = directory.GetKey(_histogram_name(region, variables)) if directory else None
    if not key:
        raise RuntimeError(f"Missing exact compact parent {path}")
    parent = key.ReadObj()
    if not parent or not parent.InheritsFrom("THnBase"):
        raise RuntimeError(f"Compact parent is not THnBase: {path}")
    if int(parent.GetNdimensions()) != len(variables):
        raise RuntimeError(
            f"Wrong compact-parent dimension for {path}: "
            f"{parent.GetNdimensions()} != {len(variables)}"
        )
    return parent

# FastFrames region prefix of the W-pair parents of each lepton channel ([projections.ttbar] wprobe_leptons).
WPROBE_REGION = {"muon": "MuonCalibration", "electron": "ElectronWprobe"}


def _read_wprobe_parent(root_file, parent: str, variables: tuple[str, ...], leptons: tuple[str, ...]):
    """The W-pair parent (Parent, TruthParent, RawGN2Parent, RawGN2TruthParent) summed over the lepton channels."""
    total = _read_parent(root_file, WPROBE_REGION[leptons[0]] + parent, variables)
    for lepton in leptons[1:]:
        other = _read_parent(root_file, WPROBE_REGION[lepton] + parent, variables)
        total.Add(other)
        other.Delete()
    return total

def _matching_edge_bin(axis, value: float, *, upper: bool) -> int:
    """Resolve an exact configured axis edge, allowing only FP representation noise."""
    value = float(value)
    nbins = int(axis.GetNbins())

    probe = (
        math.nextafter(value, -math.inf)
        if upper
        else value
    )
    candidate = int(axis.FindFixBin(probe))

    # ROOT axis edges can differ from the decimal configuration value by a few
    # floating-point ulps.  Inspect only the neighbouring bins so this remains
    # an exact-edge lookup rather than a nearest-bin fallback.
    for bin_number in (candidate - 1, candidate, candidate + 1):
        if not 1 <= bin_number <= nbins:
            continue
        edge = (
            float(axis.GetBinUpEdge(bin_number))
            if upper
            else float(axis.GetBinLowEdge(bin_number))
        )
        if math.isclose(edge, value, rel_tol=0.0, abs_tol=1e-9):
            return bin_number

    kind = "upper" if upper else "lower"
    raise RuntimeError(f"Exact {kind} edge {value:g} is unavailable")

def _range(axis, low: float, high: float | None, *, include_overflow=False):
    first = _matching_edge_bin(axis, low, upper=False)

    if high is None:
        last = int(axis.GetNbins()) + 1
    else:
        last = _matching_edge_bin(axis, high, upper=True)
        if include_overflow:
            last = int(axis.GetNbins()) + 1

    axis.SetRange(first, last)

def _value_bin(axis, value: int | float) -> int:
    """Resolve one categorical value to an in-range parent-axis bin."""
    numeric = float(value)
    selected = int(axis.FindFixBin(numeric))

    if selected < 1 or selected > int(axis.GetNbins()):
        raise RuntimeError(
            f"Categorical value {value} is outside the parent axis"
        )

    low = float(axis.GetBinLowEdge(selected))
    high = float(axis.GetBinUpEdge(selected))
    if not low <= numeric < high:
        raise RuntimeError(
            f"Categorical value {value} is not exactly represented"
        )

    return selected

def _value(axis, value: int | float) -> None:
    selected = _value_bin(axis, value)
    axis.SetRange(selected, selected)

def _score_state(axis, state: str):
    boundary_bin = _matching_edge_bin(axis, 6.0, upper=False)
    if state == "GN2lt6":
        axis.SetRange(0, boundary_bin - 1)
    elif state == "GN2ge6":
        axis.SetRange(boundary_bin, axis.GetNbins() + 1)
    else:
        raise ValueError(state)

def _reset(parent):
    for index in range(parent.GetNdimensions()):
        parent.GetAxis(index).SetRange(0, 0)

def _write_histogram(destination, root_path: str, region: str, name: str, histogram) -> None:
    try:
        histogram.SetDirectory(0)
        histogram.SetName(name)
        histogram.SetTitle(name)
        if histogram.GetSumw2N() <= 0:
            histogram.Sumw2()
        for cell in range(histogram.GetNcells()):
            if not math.isfinite(histogram.GetBinContent(cell)) or not math.isfinite(
                histogram.GetBinError(cell)
            ):
                raise RuntimeError(f"Non-finite projected cell: {region}/{name}/{cell}")
        root = destination.GetDirectory(root_path)
        if not root:
            root = destination
            for component in root_path.split("/"):
                root = root.GetDirectory(component) or root.mkdir(component)
        directory = root.GetDirectory(region) or root.mkdir(region)
        if directory.GetKey(name):
            raise RuntimeError(
                f"Duplicate projected histogram {root_path}/{region}/{name}"
            )
        directory.cd()
        if histogram.Write(name) <= 0:
            raise RuntimeError(
                f"Failed to write {root_path}/{region}/{name}"
            )
    finally:
        histogram.Delete()

def _write(destination, region: str, name: str, parent) -> None:
    _write_histogram(
        destination,
        "pTSplits",
        region,
        name,
        parent.Projection(0),
    )

def _projection_nd(parent, dimensions, label: str):
    """Project a small dense view and verify that ROOT kept the requested axes."""
    from array import array

    dimensions = tuple(int(dimension) for dimension in dimensions)
    # ProjectionND returns another THnSparse/THnBase, not a TH1.
    # Request weighted-error propagation explicitly with "E".
    reduced = parent.ProjectionND(len(dimensions), array("i", dimensions), "E")
    if not reduced or int(reduced.GetNdimensions()) != len(dimensions):
        raise RuntimeError(
            f"{label} reduction returned {0 if not reduced else reduced.GetNdimensions()} "
            f"dimensions, expected {len(dimensions)}"
        )
    for output_axis, parent_axis in enumerate(dimensions):
        _verify_dense_axis(
            reduced.GetAxis(output_axis), parent.GetAxis(parent_axis),
            f"{label} axis {output_axis} (parent {parent_axis})",
        )

    # THnBase exposes GetSumw2(), not TH1::GetSumw2N().
    # A negative value means weighted-error storage is disabled; zero is valid
    # for an empty projected selection.
    if float(reduced.GetSumw2()) < 0.0:
        raise RuntimeError(f"{label} reduction lost Sumw2 storage")

    return reduced

def _axis_edges(axis) -> tuple[float, ...]:
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, axis.GetNbins() + 1)
    ) + (float(axis.GetBinUpEdge(axis.GetNbins())),)

def _verify_dense_axis(dense_axis, parent_axis, label: str) -> None:
    if int(dense_axis.GetNbins()) != int(parent_axis.GetNbins()):
        raise RuntimeError(
            f"Zll reduced {label} axis has {dense_axis.GetNbins()} bins, "
            f"expected {parent_axis.GetNbins()}"
        )
    if _axis_edges(dense_axis) != _axis_edges(parent_axis):
        raise RuntimeError(f"Zll reduced {label} axis edges differ from the parent")

def _snapshot(histogram) -> tuple[tuple[float, ...], tuple[float, ...]]:
    return (
        tuple(float(histogram.GetBinContent(cell)) for cell in range(histogram.GetNcells())),
        tuple(float(histogram.GetBinError(cell)) ** 2 for cell in range(histogram.GetNcells())),
    )


def _assert_exact_zero_snapshot(snapshot, context: str) -> None:
    """Fail unless every projected SumW and SumW2 cell is exactly zero."""
    contents, errors2 = snapshot
    if len(contents) != len(errors2):
        raise RuntimeError(
            f"{context}: invalid category snapshot has {len(contents)} SumW cells "
            f"and {len(errors2)} SumW2 cells"
        )
    for cell, (value, error2) in enumerate(zip(contents, errors2)):
        if value != 0.0 or error2 != 0.0:
            raise RuntimeError(
                f"{context}: invalid category has non-zero support in cell {cell}: "
                f"SumW={value!r}, SumW2={error2!r}"
            )


def _assert_exact_zero(histogram, context: str) -> None:
    """Fail unless every projected SumW and SumW2 cell is exactly zero."""
    _assert_exact_zero_snapshot(_snapshot(histogram), context)

def _sum_snapshots(items):
    if not items:
        raise RuntimeError("Cannot validate an empty histogram partition")
    contents = [0.0] * len(items[0][0])
    errors2 = [0.0] * len(items[0][1])
    for item_contents, item_errors2 in items:
        if len(item_contents) != len(contents):
            raise RuntimeError("Histogram partition has incompatible binning")
        for index, value in enumerate(item_contents):
            contents[index] += value
        for index, value in enumerate(item_errors2):
            errors2[index] += value
    return tuple(contents), tuple(errors2)

def _assert_equal(left, right, context: str, tolerance: float = 1.0e-9):
    for label, lhs, rhs in (("Sumw", left[0], right[0]), ("Sumw2", left[1], right[1])):
        if len(lhs) != len(rhs):
            raise RuntimeError(f"{context}: {label} bin-count mismatch")
        for index, (a, b) in enumerate(zip(lhs, rhs)):
            scale = max(1.0, abs(a), abs(b))
            if abs(a - b) > tolerance * scale:
                raise RuntimeError(
                    f"{context}: {label} mismatch in cell {index}: {a} != {b}"
                )

def _output_snapshot(output, region: str, name: str):
    path = f"pTSplits/{region}/{name}"
    histogram = output.Get(path)
    if not histogram or not histogram.InheritsFrom("TH1") or histogram.GetDimension() != 1:
        raise RuntimeError(f"Missing exact one-dimensional fit histogram {path}")
    if histogram.GetSumw2N() <= 0:
        raise RuntimeError(f"Missing Sumw2 storage in {path}")
    result = _snapshot(histogram)
    histogram.Delete()
    return result

def validate_saved_projection(output, region, name, expected):
    """Check exact observable edges and weighted contents, including flows."""
    import math
    path = f"pTSplits/{region}/{name}"
    saved = output.Get(path)
    if not saved or not saved.InheritsFrom("TH1") or saved.GetDimension() != 1:
        raise RuntimeError(f"Missing exact one-dimensional fit histogram {path}")
    try:
        if saved.GetSumw2N() <= 0:
            raise RuntimeError(f"Missing Sumw2 storage in {path}")
        edges = lambda h: tuple(h.GetXaxis().GetBinLowEdge(i) for i in range(1, h.GetNbinsX()+2))
        if edges(saved) != edges(expected):
            raise RuntimeError(f"Observable bin edges differ in {path}")
        reference, observed = _snapshot(expected), _snapshot(saved)
        if any(not math.isfinite(value) for point in (reference, observed)
               for vector in point for value in vector):
            raise RuntimeError(f"Nonfinite contents or Sumw2 in {path}")
        _assert_equal(reference, observed, path)
    finally:
        saved.Delete()


def _projected_snapshot(parent):
    histogram = parent.Projection(0)
    try:
        return _snapshot(histogram)
    finally:
        histogram.Delete()

def _validate_flavours(output, inclusive_region: str, inclusive_name: str,
                       flavours: tuple[str, ...]) -> None:
    inclusive = _output_snapshot(output, inclusive_region, inclusive_name)
    parts = []
    for flavour in flavours:
        region = f"{inclusive_region}_{flavour}"
        parts.append(_output_snapshot(output, region, f"{inclusive_name}_{flavour}"))
    _assert_equal(inclusive, _sum_snapshots(parts), f"flavour closure for {inclusive_name}")
