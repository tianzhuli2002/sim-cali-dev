"""Copy the exact joint-score HIER3 projections into standard Zll split files."""

from __future__ import annotations

import math
from array import array
from pathlib import Path

from projection_core import (
    _assert_equal,
    _assert_exact_zero,
    _matching_edge_bin,
    _read_parent,
    _reset,
    _snapshot,
    _sum_snapshots,
    _value,
    _value_bin,
    _range,
)
from zll_projection import (
    JOINT_ZLL_AXIS,
    JOINT_ZLL_RECO_AXIS,
    JOINT_ZLL_RECO_PARENT,
    JOINT_ZLL_RECO_VARIABLES,
    JOINT_ZLL_TRUTH_PARENT,
    JOINT_ZLL_TRUTH_VARIABLES,
)


PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
CATEGORIES = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
FLAVOURS = ("", "_b", "_c", "_l")
MASS_EDGES = (-1000.0, 0.0, 3000.0, 6000.0)
DIRECTORY = "pTSplits/ZllCalibrationJoint65"


def _expected_names() -> tuple[str, ...]:
    return tuple(
        f"jet1_SV_mass_pt{low}to{high}_{category}{flavour}"
        for low, high in PT_BINS
        for category in CATEGORIES
        for flavour in FLAVOURS
    )


def _require_histogram(root_file, path: str, *, context: str):
    histogram = root_file.Get(path)
    if not histogram:
        raise RuntimeError(f"Missing HIER3 histogram: {context}, path={path}")
    return _check_histogram(histogram, path, context=context)


def _check_histogram(histogram, path: str, *, context: str):
    if histogram.ClassName() != "TH1D" or histogram.GetDimension() != 1:
        raise TypeError(
            f"Expected TH1D HIER3 mass histogram: {context}, path={path}, "
            f"class={histogram.ClassName()}, dimension={histogram.GetDimension()}"
        )
    if histogram.GetNbinsX() != len(MASS_EDGES) - 1:
        raise RuntimeError(
            f"Wrong HIER3 mass-bin count: {context}, path={path}, "
            f"bins={histogram.GetNbinsX()}"
        )
    edges = tuple(
        float(histogram.GetXaxis().GetBinLowEdge(index))
        for index in range(1, histogram.GetNbinsX() + 2)
    )
    if edges != MASS_EDGES:
        raise RuntimeError(
            f"Wrong HIER3 mass edges: {context}, path={path}, "
            f"expected={MASS_EDGES}, found={edges}"
        )
    for index in range(histogram.GetNbinsX() + 2):
        content = float(histogram.GetBinContent(index))
        error = float(histogram.GetBinError(index))
        if not math.isfinite(content) or not math.isfinite(error) or error < 0:
            raise RuntimeError(
                f"Non-finite HIER3 mass bin: {context}, path={path}, bin={index}, "
                f"sumw={content}, error={error}"
            )
    return histogram


def _joint_mass_projection(parent, name: str):
    """Project SV mass and rebin only at exact HIER3 mass edges."""
    projected = parent.Projection(JOINT_ZLL_AXIS["sv"], "E")
    if not projected or projected.GetDimension() != 1:
        raise RuntimeError(f"Invalid HIER3 mass projection: {name}")
    projected.SetDirectory(0)
    if projected.GetSumw2N() <= 0:
        if float(projected.GetEntries()) != 0.0:
            projected.Delete()
            raise RuntimeError(f"HIER3 projection lost weighted errors: {name}")
        # ROOT omits the Sumw2 array on an empty projection.  The source
        # parent's weighted-error storage is checked before this helper runs;
        # adding the empty array records the valid zero-error payload.
        projected.Sumw2()
    rebinned = projected.Rebin(
        len(MASS_EDGES) - 1,
        name,
        array("d", MASS_EDGES),
    )
    if not rebinned:
        projected.Delete()
        raise RuntimeError(f"Failed to rebin HIER3 mass projection: {name}")
    rebinned.SetDirectory(0)
    projected.Delete()
    _check_histogram(rebinned, name, context="joint compact parent")
    return rebinned


def _configure_joint_category(parent, low: float, high: float, flavour_code,
                               category: str, raw_edge: int, score_edge: int) -> None:
    _reset(parent)
    _range(parent.GetAxis(JOINT_ZLL_AXIS["pt"]), low, high)
    _value(parent.GetAxis(JOINT_ZLL_AXIS["rank"]), 6)
    _value(parent.GetAxis(JOINT_ZLL_AXIS["status"]), 0)
    if flavour_code is not None:
        _value(parent.GetAxis(JOINT_ZLL_AXIS["flavour"]), flavour_code)

    raw = parent.GetAxis(JOINT_ZLL_AXIS["raw_b"])
    score = parent.GetAxis(JOINT_ZLL_AXIS["score"])
    if category == "RAW_HIGH":
        raw.SetRange(raw_edge, raw.GetNbins() + 1)
    elif category == "RAW_LOW_C_HIGH":
        raw.SetRange(0, raw_edge - 1)
        score.SetRange(score_edge, score.GetNbins() + 1)
    elif category == "RAW_LOW_C_LOW":
        raw.SetRange(0, raw_edge - 1)
        score.SetRange(0, score_edge - 1)
    elif category != "all":
        raise ValueError(f"Unknown HIER3 category {category!r}")


def _configure_reco_joint_category(parent, low: float, high: float,
                                   category: str, raw_edge: int,
                                   score_edge: int) -> None:
    """Select one HIER3 cell from the reco-only, no-truth-flavour parent."""
    _reset(parent)
    _range(parent.GetAxis(JOINT_ZLL_RECO_AXIS["pt"]), low, high)
    _value(parent.GetAxis(JOINT_ZLL_RECO_AXIS["rank"]), 6)
    _value(parent.GetAxis(JOINT_ZLL_RECO_AXIS["status"]), 0)
    raw = parent.GetAxis(JOINT_ZLL_RECO_AXIS["raw_b"])
    score = parent.GetAxis(JOINT_ZLL_RECO_AXIS["score"])
    if category == "RAW_HIGH":
        raw.SetRange(raw_edge, raw.GetNbins() + 1)
    elif category == "RAW_LOW_C_HIGH":
        raw.SetRange(0, raw_edge - 1)
        score.SetRange(score_edge, score.GetNbins() + 1)
    elif category == "RAW_LOW_C_LOW":
        raw.SetRange(0, raw_edge - 1)
        score.SetRange(0, score_edge - 1)
    elif category != "all":
        raise ValueError(f"Unknown HIER3 category {category!r}")


def _expected_data_names() -> tuple[str, ...]:
    return tuple(
        f"jet1_SV_mass_pt{low}to{high}_{category}"
        for low, high in PT_BINS
        for category in CATEGORIES
    )


def project_hier3_data_parent(source_path: str | Path,
                              output_path: str | Path) -> dict[str, int | str]:
    """Project the twelve inclusive HIER3 data histograms with exact closure."""
    import ROOT

    source_path = Path(source_path)
    output_path = Path(output_path)
    source = ROOT.TFile.Open(str(source_path), "READ")
    if not source or source.IsZombie():
        raise OSError(f"Cannot open HIER3 data compact-parent source: {source_path}")
    output = ROOT.TFile.Open(str(output_path), "UPDATE")
    if not output or output.IsZombie():
        source.Close()
        raise OSError(f"Cannot open standard Zll data split output for HIER3: {output_path}")

    parent = None
    projected = {}
    try:
        parent = _read_parent(source, JOINT_ZLL_RECO_PARENT, JOINT_ZLL_RECO_VARIABLES)
        if float(parent.GetSumw2()) < 0.0:
            raise RuntimeError(
                f"HIER3 data joint parent has no weighted-error storage: "
                f"{source_path}/{JOINT_ZLL_RECO_PARENT}"
            )
        raw_edge = _matching_edge_bin(
            parent.GetAxis(JOINT_ZLL_RECO_AXIS["raw_b"]), 3.5, upper=False
        )
        score_edge = _matching_edge_bin(
            parent.GetAxis(JOINT_ZLL_RECO_AXIS["score"]), 0.9, upper=False
        )

        output_dir = output.GetDirectory(DIRECTORY)
        if not output_dir:
            split_dir = output.GetDirectory("pTSplits")
            if not split_dir:
                raise RuntimeError(f"Missing standard pTSplits directory: {output_path}")
            output_dir = split_dir.mkdir("ZllCalibrationJoint65")
        if not output_dir:
            raise RuntimeError(f"Cannot create HIER3 output directory in {output_path}")

        names = _expected_data_names()
        existing = sorted(name for name in names if output_dir.GetKey(name))
        if existing:
            raise RuntimeError(
                f"Refusing to overwrite HIER3 data templates: file={output_path}, paths={existing}"
            )

        for low, high in PT_BINS:
            _reset(parent)
            _range(parent.GetAxis(JOINT_ZLL_RECO_AXIS["pt"]), low, high)
            _value(parent.GetAxis(JOINT_ZLL_RECO_AXIS["rank"]), 6)
            status = parent.GetAxis(JOINT_ZLL_RECO_AXIS["status"])
            status.SetRange(_value_bin(status, 1), _value_bin(status, 5))
            invalid = parent.Projection(JOINT_ZLL_RECO_AXIS["sv"], "E")
            if not invalid:
                raise RuntimeError(f"Cannot inspect HIER3 data invalid status: pT={low:g}-{high:g}")
            try:
                _assert_exact_zero(
                    invalid,
                    f"Zll reco HIER3 pT={low:g}-{high:g} invalid probability status",
                )
            finally:
                invalid.Delete()

            category_hists = []
            for category in CATEGORIES:
                name = f"jet1_SV_mass_pt{low}to{high}_{category}"
                _configure_reco_joint_category(
                    parent, low, high, category, raw_edge, score_edge
                )
                histogram = _joint_mass_projection(parent, name)
                projected[name] = histogram
                category_hists.append(histogram)

            _configure_reco_joint_category(parent, low, high, "all", raw_edge, score_edge)
            expected = _joint_mass_projection(parent, f"closure_data_{low}_{high}")
            try:
                _assert_equal(
                    _sum_snapshots([_snapshot(hist) for hist in category_hists]),
                    _snapshot(expected),
                    f"HIER3 data three-category closure pT=[{low},{high})",
                )
            finally:
                expected.Delete()

        output_dir.cd()
        for low, high in PT_BINS:
            for category in CATEGORIES:
                name = f"jet1_SV_mass_pt{low}to{high}_{category}"
                histogram = projected[name]
                histogram.SetDirectory(output_dir)
                if histogram.Write(name, ROOT.TObject.kOverwrite) <= 0:
                    raise OSError(f"Failed to write HIER3 data histogram: {output_path}/{DIRECTORY}/{name}")
                histogram.SetDirectory(0)
        output.Write()
        output.Flush()
        actual = {
            str(key.GetName()) for key in output_dir.GetListOfKeys()
        }
        if actual != set(names):
            raise RuntimeError(
                f"Wrong HIER3 data output inventory: file={output_path}, "
                f"missing={sorted(set(names) - actual)}, extra={sorted(actual - set(names))}"
            )
        for name in names:
            written = _require_histogram(
                output, f"{DIRECTORY}/{name}", context=f"file={output_path}"
            )
            if written.GetSumw2N() <= 0:
                raise RuntimeError(f"HIER3 data output has no Sumw2 storage: {output_path}/{name}")
        return {"source": str(source_path), "parent": JOINT_ZLL_RECO_PARENT,
                "histograms": len(names), "categories": len(CATEGORIES)}
    finally:
        for histogram in projected.values():
            histogram.Delete()
        if parent:
            parent.Delete()
        output.Close()
        source.Close()


def validate_hier3_data_parent(source_path: str | Path,
                               output_path: str | Path) -> dict[str, int | str]:
    """Reproject data categories and validate every saved content and error."""
    import ROOT

    source_path = Path(source_path)
    output_path = Path(output_path)
    source = ROOT.TFile.Open(str(source_path), "READ")
    if not source or source.IsZombie():
        raise OSError(f"Cannot open HIER3 data validation source: {source_path}")
    output = ROOT.TFile.Open(str(output_path), "READ")
    if not output or output.IsZombie():
        source.Close()
        raise OSError(f"Cannot open HIER3 data validation output: {output_path}")
    parent = None
    temporary = []
    try:
        parent = _read_parent(source, JOINT_ZLL_RECO_PARENT, JOINT_ZLL_RECO_VARIABLES)
        raw_edge = _matching_edge_bin(parent.GetAxis(JOINT_ZLL_RECO_AXIS["raw_b"]), 3.5, upper=False)
        score_edge = _matching_edge_bin(parent.GetAxis(JOINT_ZLL_RECO_AXIS["score"]), 0.9, upper=False)
        names = _expected_data_names()
        output_dir = output.GetDirectory(DIRECTORY)
        if not output_dir:
            raise RuntimeError(f"Missing HIER3 data output directory: {output_path}/{DIRECTORY}")
        actual = {str(key.GetName()) for key in output_dir.GetListOfKeys()}
        if set(names) - actual:
            raise RuntimeError(
                f"HIER3 data output inventory is incomplete: file={output_path}, "
                f"missing={sorted(set(names) - actual)}"
            )
        for low, high in PT_BINS:
            categories = []
            for category in CATEGORIES:
                name = f"jet1_SV_mass_pt{low}to{high}_{category}"
                _configure_reco_joint_category(parent, low, high, category, raw_edge, score_edge)
                expected = _joint_mass_projection(parent, f"validate_{name}")
                temporary.append(expected)
                saved = _require_histogram(
                    output, f"{DIRECTORY}/{name}", context=f"file={output_path}"
                )
                if saved.GetSumw2N() <= 0:
                    raise RuntimeError(
                        f"HIER3 data output has no Sumw2 storage: {output_path}/{name}"
                    )
                _assert_equal(
                    _snapshot(expected), _snapshot(saved),
                    f"HIER3 data source/output closure {name}",
                )
                categories.append(_snapshot(expected))
            _configure_reco_joint_category(parent, low, high, "all", raw_edge, score_edge)
            inclusive = _joint_mass_projection(parent, f"validate_inclusive_{low}_{high}")
            temporary.append(inclusive)
            _assert_equal(
                _sum_snapshots(categories), _snapshot(inclusive),
                f"HIER3 data three-category closure pT=[{low},{high})",
            )
        return {"source": str(source_path), "output": str(output_path),
                "histograms": len(names), "categories": len(CATEGORIES)}
    finally:
        for histogram in temporary:
            histogram.Delete()
        if parent:
            parent.Delete()
        output.Close()
        source.Close()


def project_hier3_parent(source_path: str | Path, output_path: str | Path) -> dict[str, int | str]:
    """Build fit-ready HIER3 templates from the nominal-GN2 joint parent."""
    import ROOT

    source_path = Path(source_path)
    output_path = Path(output_path)
    source = ROOT.TFile.Open(str(source_path), "READ")
    if not source or source.IsZombie():
        raise OSError(f"Cannot open HIER3 compact-parent source: {source_path}")
    output = ROOT.TFile.Open(str(output_path), "UPDATE")
    if not output or output.IsZombie():
        source.Close()
        raise OSError(f"Cannot open standard Zll split output for HIER3: {output_path}")

    parent = None
    try:
        parent = _read_parent(
            source,
            JOINT_ZLL_TRUTH_PARENT,
            JOINT_ZLL_TRUTH_VARIABLES,
        )
        if float(parent.GetSumw2()) < 0.0:
            raise RuntimeError(
                f"HIER3 joint parent has no weighted-error storage: "
                f"{source_path}/{JOINT_ZLL_TRUTH_PARENT}"
            )
        raw_edge = _matching_edge_bin(
            parent.GetAxis(JOINT_ZLL_AXIS["raw_b"]), 3.5, upper=False
        )
        score_edge = _matching_edge_bin(
            parent.GetAxis(JOINT_ZLL_AXIS["score"]), 0.9, upper=False
        )

        output_dir = output.GetDirectory(DIRECTORY)
        if not output_dir:
            parent_dir = output.GetDirectory("pTSplits")
            if not parent_dir:
                raise RuntimeError(f"Missing standard pTSplits directory: {output_path}")
            output_dir = parent_dir.mkdir("ZllCalibrationJoint65")
        if not output_dir:
            raise RuntimeError(f"Cannot create HIER3 output directory in {output_path}")

        names = _expected_names()
        existing = sorted(name for name in names if output_dir.GetKey(name))
        if existing:
            raise RuntimeError(
                f"Refusing to overwrite HIER3 templates: file={output_path}, "
                f"paths={existing}"
            )

        flavours = (("", None), ("_b", 2), ("_c", 1), ("_l", 0))
        projected: list[tuple[str, object]] = []
        projected_by_name: dict[str, object] = {}
        try:
            for low, high in PT_BINS:
                # PCBT65 is defined from valid nominal-GN2 probabilities.  Do
                # not silently discard malformed probabilities in that state.
                _reset(parent)
                _range(parent.GetAxis(JOINT_ZLL_AXIS["pt"]), low, high)
                _value(parent.GetAxis(JOINT_ZLL_AXIS["rank"]), 6)
                status = parent.GetAxis(JOINT_ZLL_AXIS["status"])
                status.SetRange(_value_bin(status, 1), _value_bin(status, 5))
                flavour_axis = parent.GetAxis(JOINT_ZLL_AXIS["flavour"])
                flavour_axis.SetRange(_value_bin(flavour_axis, 0), _value_bin(flavour_axis, 2))
                invalid = parent.Projection(JOINT_ZLL_AXIS["sv"], "E")
                if not invalid:
                    raise RuntimeError(
                        f"Cannot inspect HIER3 invalid status: pT={low:g}-{high:g}"
                    )
                try:
                    _assert_exact_zero(
                        invalid,
                        f"Zll nominal GN2 HIER3 pT={low:g}-{high:g} invalid probability status",
                    )
                finally:
                    invalid.Delete()

                for flavour_suffix, flavour_code in flavours:
                    category_hists = []
                    for category in CATEGORIES:
                        name = (
                            f"jet1_SV_mass_pt{low}to{high}_{category}{flavour_suffix}"
                        )
                        _configure_joint_category(
                            parent, low, high, flavour_code, category,
                            raw_edge, score_edge,
                        )
                        histogram = _joint_mass_projection(parent, name)
                        projected.append((name, histogram))
                        projected_by_name[name] = histogram
                        category_hists.append(histogram)

                    _configure_joint_category(
                        parent, low, high, flavour_code, "all", raw_edge, score_edge
                    )
                    expected = _joint_mass_projection(
                        parent, f"closure_{low}_{high}_{flavour_suffix or 'all'}"
                    )
                    try:
                        parts = [_snapshot(histogram) for histogram in category_hists]
                        actual = (
                            tuple(
                                sum(part[0][i] for part in parts)
                                for i in range(len(parts[0][0]))
                            ),
                            tuple(
                                sum(part[1][i] for part in parts)
                                for i in range(len(parts[0][1]))
                            ),
                        )
                        _assert_equal(
                            _snapshot(expected),
                            actual,
                            f"HIER3 category closure pT={low:g}-{high:g}, "
                            f"flavour={flavour_suffix or 'all'}",
                        )
                    finally:
                        expected.Delete()

            for low, high in PT_BINS:
                for category in CATEGORIES:
                    inclusive_name = f"jet1_SV_mass_pt{low}to{high}_{category}"
                    flavour_names = tuple(
                        f"{inclusive_name}_{flavour}" for flavour in ("b", "c", "l")
                    )
                    _assert_equal(
                        _snapshot(projected_by_name[inclusive_name]),
                        _sum_snapshots([
                            _snapshot(projected_by_name[name])
                            for name in flavour_names
                        ]),
                        f"HIER3 flavour closure pT={low:g}-{high:g}, category={category}",
                    )

            for name, histogram in projected:
                output_dir.cd()
                if histogram.Write(name, ROOT.TObject.kOverwrite) <= 0:
                    raise OSError(
                        f"Failed to write HIER3 histogram: {output_path}, {name}"
                    )
            output.Write()
            output.Flush()

            if len(projected) != len(names) or {name for name, _ in projected} != set(names):
                raise RuntimeError(
                    f"HIER3 projection inventory mismatch: source={source_path}, "
                    f"expected={len(names)}, got={len(projected)}"
                )
            for name, expected in projected:
                written = _require_histogram(
                    output,
                    f"{DIRECTORY}/{name}",
                    context=f"file={output_path}",
                )
                if _snapshot(expected) != _snapshot(written):
                    raise RuntimeError(
                        f"HIER3 write does not close: file={output_path}, "
                        f"path={DIRECTORY}/{name}"
                    )
            return {
                "source": str(source_path),
                "histograms": len(names),
                "categories": len(CATEGORIES),
                "parent": JOINT_ZLL_TRUTH_PARENT,
            }
        finally:
            for _, histogram in projected:
                histogram.Delete()
    finally:
        if parent:
            parent.Delete()
        output.Close()
        source.Close()


def project_hier3(source_path: str | Path, output_path: str | Path) -> dict[str, int | str]:
    """Copy only the disjoint HIER3 projections and verify the written payload."""
    import ROOT

    source_path = Path(source_path)
    output_path = Path(output_path)
    source = ROOT.TFile.Open(str(source_path), "READ")
    if not source or source.IsZombie():
        raise OSError(f"Cannot open HIER3 projection source: {source_path}")
    output = ROOT.TFile.Open(str(output_path), "UPDATE")
    if not output or output.IsZombie():
        source.Close()
        raise OSError(f"Cannot open standard Zll split output for HIER3: {output_path}")

    try:
        source_dir = source.GetDirectory(DIRECTORY)
        if not source_dir:
            raise RuntimeError(
                f"Missing HIER3 source directory: file={source_path}, directory={DIRECTORY}"
            )
        output_dir = output.GetDirectory(DIRECTORY)
        if not output_dir:
            parent = output.GetDirectory("pTSplits")
            if not parent:
                raise RuntimeError(f"Missing standard pTSplits directory: {output_path}")
            output_dir = parent.mkdir("ZllCalibrationJoint65")
        if not output_dir:
            raise RuntimeError(f"Cannot create HIER3 output directory in {output_path}")

        names = _expected_names()
        actual_hier3 = tuple(sorted(
            set(names) & {str(key.GetName()) for key in source_dir.GetListOfKeys()}
        ))
        if set(actual_hier3) != set(names):
            missing = sorted(set(names) - set(actual_hier3))
            extra = sorted(set(actual_hier3) - set(names))
            raise RuntimeError(
                f"HIER3 source inventory mismatch: file={source_path}, "
                f"missing={missing}, extra={extra}"
            )

        for name in names:
            if output_dir.Get(name):
                raise RuntimeError(
                    f"Refusing to overwrite HIER3 template: file={output_path}, "
                    f"path={DIRECTORY}/{name}"
                )
            source_hist = _require_histogram(
                source, f"{DIRECTORY}/{name}", context=f"file={source_path}"
            )
            clone = source_hist.Clone(name)
            if not clone:
                raise RuntimeError(f"Failed to clone HIER3 histogram: {source_path}, {name}")
            clone.SetDirectory(output_dir)
            output_dir.cd()
            if clone.Write(name, ROOT.TObject.kOverwrite) <= 0:
                raise OSError(f"Failed to write HIER3 histogram: {output_path}, {name}")
            clone.SetDirectory(0)

        output.Write()
        output.Flush()
        for name in names:
            source_hist = _require_histogram(
                source, f"{DIRECTORY}/{name}", context=f"file={source_path}"
            )
            written_hist = _require_histogram(
                output, f"{DIRECTORY}/{name}", context=f"file={output_path}"
            )
            for index in range(source_hist.GetNbinsX() + 2):
                source_content = float(source_hist.GetBinContent(index))
                written_content = float(written_hist.GetBinContent(index))
                source_error = float(source_hist.GetBinError(index))
                written_error = float(written_hist.GetBinError(index))
                if (source_content, source_error) != (written_content, written_error):
                    raise RuntimeError(
                        f"HIER3 copy does not close: source={source_path}, output={output_path}, "
                        f"path={DIRECTORY}/{name}, bin={index}, "
                        f"source=({source_content},{source_error}), "
                        f"output=({written_content},{written_error})"
                    )
        return {"source": str(source_path), "histograms": len(names), "categories": len(CATEGORIES)}
    finally:
        output.Close()
        source.Close()


def validate_hier3(source_path: str | Path, output_path: str | Path) -> dict[str, int | str]:
    """Check that a standard split file contains the exact projected payload."""
    import ROOT

    source_path = Path(source_path)
    output_path = Path(output_path)
    source = ROOT.TFile.Open(str(source_path), "READ")
    if not source or source.IsZombie():
        raise OSError(f"Cannot open HIER3 projection source: {source_path}")
    output = ROOT.TFile.Open(str(output_path), "READ")
    if not output or output.IsZombie():
        source.Close()
        raise OSError(f"Cannot open standard Zll split output for HIER3: {output_path}")
    try:
        for name in _expected_names():
            source_hist = _require_histogram(
                source, f"{DIRECTORY}/{name}", context=f"file={source_path}"
            )
            output_hist = _require_histogram(
                output, f"{DIRECTORY}/{name}", context=f"file={output_path}"
            )
            for index in range(source_hist.GetNbinsX() + 2):
                source_values = (
                    float(source_hist.GetBinContent(index)),
                    float(source_hist.GetBinError(index)),
                )
                output_values = (
                    float(output_hist.GetBinContent(index)),
                    float(output_hist.GetBinError(index)),
                )
                if source_values != output_values:
                    raise RuntimeError(
                        f"HIER3 copy does not close: source={source_path}, output={output_path}, "
                        f"path={DIRECTORY}/{name}, bin={index}, "
                        f"source={source_values}, output={output_values}"
                    )
        return {"source": str(source_path), "histograms": len(_expected_names()), "categories": len(CATEGORIES)}
    finally:
        output.Close()
        source.Close()

