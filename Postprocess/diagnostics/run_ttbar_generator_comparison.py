#!/usr/bin/env python3
"""Build the canonical Run-3 ttbar generator/CvsLight presentation package.

The command intentionally has no command-line options. Inputs, selections,
display binning, generator labels and the output location are kept together so
that the presentation package can be regenerated reproducibly with one command
from the repository root.
"""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
import tempfile
from contextlib import ExitStack
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable


REPO_ROOT = Path(__file__).resolve().parents[2]
ROOTDIR = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_9/all")
OUTPUT_ROOT = REPO_ROOT / "Fit/20-9-Presentation/diagnostics/generator_and_cvslight"

try:
    from generator_comparison import (
        RootSource,
        fraction_with_uncertainty,
        histogram_arrays,
        normalise_shape,
        ratio_with_uncertainty,
        rebin_histogram,
    )
    from cvslight_and_sf_transfer import contained_efficiency, effective_count
    import cvslight_truth_sf
except ImportError:  # package import from the repository root
    from .generator_comparison import (
        RootSource,
        fraction_with_uncertainty,
        histogram_arrays,
        normalise_shape,
        ratio_with_uncertainty,
        rebin_histogram,
    )
    from .cvslight_and_sf_transfer import contained_efficiency, effective_count
    from . import cvslight_truth_sf


DATA = ("Data", ROOTDIR / "data_run3.root")
GENERATORS = (
    ("Powheg+Pythia", ROOTDIR / "ttbar_nonallhad_run3.root"),
    ("Powheg+Herwig", ROOTDIR / "ttbar_nonallhad_Herwig_run3.root"),
    ("Sherpa", ROOTDIR / "ttbar_nonallhad_Sherpa_run3.root"),
)
BACKGROUNDS = (
    ("W+jets", ROOTDIR / "W_jets_Sherpa_run3.root"),
    ("Z+jets", ROOTDIR / "Z_jets_Sherpa_run3.root"),
    ("Single-top", ROOTDIR / "single_top_run3.root"),
    ("Diboson", ROOTDIR / "diboson_run3.root"),
)
ALL_SOURCES = (DATA, *GENERATORS, *BACKGROUNDS)
SOURCE_KIND = {
    DATA[0]: "data",
    **{label: "generator" for label, _path in GENERATORS},
    **{label: "background" for label, _path in BACKGROUNDS},
}

ELECTRON = "ElectronCalibrationControlDiagnosticsReco"
BQUALITY = "Electron_basic_final_HyPER_BQualityDiagnosticsReco"
BGN2 = "Electron_basic_final_HyPER_BGN2ProbabilitiesReco"
MUON = "MuonCalibrationControlDiagnostics"
WRAW = "MuonCalibrationRawGN2Parent"


def hist(region: str, variable: str) -> str:
    return f"NOSYS/{region}/{variable}_{region}"


def _edges(start: float, stop: float, step: float) -> tuple[float, ...]:
    count = int(round((stop - start) / step))
    return tuple(round(start + index * step, 10) for index in range(count + 1))


@dataclass(frozen=True)
class PlotSpec:
    group: str
    stem: str
    histogram_path: str
    title: str
    xlabel: str
    target_edges: tuple[float, ...]
    observable_type: str = "continuous"
    selection: str = "Run-3 merged ttbar single-lepton calibration control selection"
    tick_labels: tuple[str, ...] | None = None
    visible_range: tuple[float, float] | None = None
    vertical_lines: tuple[tuple[float, str], ...] = ()
    representation: str = "physical observable"


PLOTS = (
    PlotSpec("electron", "electron_pt", hist(ELECTRON, "el1_pt"), "Electron pT", "electron pT [GeV]", _edges(0, 500, 20)),
    PlotSpec("electron", "met", hist(ELECTRON, "met"), "Electron-channel missing transverse momentum", "missing transverse momentum [GeV]", _edges(0, 500, 20), visible_range=(0, 500)),
    PlotSpec("electron", "transverse_mass", hist(ELECTRON, "transverse_mass"), "Electron-channel transverse mass", "transverse mass [GeV]", _edges(0, 500, 20)),
    PlotSpec("electron", "n_jets", hist(BQUALITY, "ttbar_b_quality_nJets"), "Electron-channel jet multiplicity", "selected jet multiplicity", (3.5, 4.5, 5.5, 20.5), "discrete", tick_labels=("4", "5", "≥6")),
    PlotSpec("blep", "pt", hist(ELECTRON, "bLep_pt"), "Leptonic-b jet pT", "bLep pT [GeV]", (20, 40, 60, 140, 400)),
    PlotSpec("blep", "eta", hist(ELECTRON, "bLep_eta"), "Leptonic-b jet pseudorapidity", "bLep η", _edges(-3, 3, 0.2)),
    PlotSpec("blep", "sv_mass", hist(ELECTRON, "bLep_sv_mass"), "Leptonic-b secondary-vertex mass", "bLep SV mass [MeV]", (-1000, 0, 250, 500, 750, 1000, 1500, 2000, 3000, 4000, 6000)),
    PlotSpec("blep", "mlb", hist(BGN2, "jet_bLep_HyPER_mLB_compact"), "Lepton–bLep invariant mass", "mℓb [GeV]", (0, 60, 100, 150, 500)),
    PlotSpec("blep", "gn2_cvsb", hist(BGN2, "jet_bLep_HyPER_GN2_cvsb"), "Leptonic-b GN2 CvsB", "GN2 CvsB", _edges(0, 1, 0.05), visible_range=(0, 1)),
    PlotSpec("blep", "cvslight", hist(BGN2, "jet_bLep_HyPER_GN2_c_vs_light"), "Leptonic-b GN2 CvsLight", "GN2 CvsLight = pC/(pC + plight)", _edges(0, 1, 0.05), visible_range=(0, 1), vertical_lines=((0.90, "CvsLight = 0.90"),)),
    PlotSpec("bhad", "pt", hist(ELECTRON, "bHad_pt"), "Hadronic-b jet pT", "bHad pT [GeV]", _edges(20, 500, 20)),
    PlotSpec("bhad", "eta", hist(ELECTRON, "bHad_eta"), "Hadronic-b jet pseudorapidity", "bHad η", _edges(-3, 3, 0.2)),
    PlotSpec("bhad", "gn2", hist(ELECTRON, "bHad_gn2"), "Hadronic-b GN2 discriminant", "bHad GN2 discriminant", _edges(-10, 15, 1)),
    PlotSpec("wjets", "min_gn2", hist(ELECTRON, "min_w_gn2"), "Minimum W-jet GN2 discriminant", "min(W1, W2) GN2", _edges(-10, 15, 1)),
    PlotSpec("wjets", "max_gn2", hist(ELECTRON, "max_w_gn2"), "Maximum W-jet GN2 discriminant", "max(W1, W2) GN2", _edges(-10, 15, 1)),
    PlotSpec("wjets", "w1_raw_gn2", hist(ELECTRON, "w1_raw_gn2"), "W1 raw GN2 discriminant", "W1 raw GN2", _edges(-10, 15, 1)),
    PlotSpec("wjets", "w2_raw_gn2", hist(ELECTRON, "w2_raw_gn2"), "W2 raw GN2 discriminant", "W2 raw GN2", _edges(-10, 15, 1)),
    PlotSpec("muon", "muon_pt", hist(MUON, "mu1_pt"), "Muon pT", "muon pT [GeV]", _edges(0, 500, 20)),
    PlotSpec("muon", "met", hist(MUON, "met"), "Muon-channel missing transverse momentum", "missing transverse momentum [GeV]", _edges(0, 500, 20), visible_range=(0, 500)),
    PlotSpec("muon", "transverse_mass", hist(MUON, "transverse_mass"), "Muon-channel transverse mass", "transverse mass [GeV]", _edges(0, 500, 20)),
    PlotSpec("muon_wjets", "sv_mass", hist(MUON, "encoded_sv_mass"), "Muon W-probe encoded SV-mass observable", "encoded W SV-mass observable", (-30000, -10000, -5000, 0, 500, 1000, 1500, 2000, 3000, 5000, 10000, 30000), representation="encoded/transformed observable; not a mass in MeV"),
    PlotSpec("muon_wjets", "w1_pt", hist(WRAW, "jet_W1_HyPER_pt"), "W1 probe jet pT", "W1 pT [GeV]", _edges(20, 500, 20)),
    PlotSpec("muon_wjets", "w2_pt", hist(WRAW, "jet_W2_HyPER_pt"), "W2 probe jet pT", "W2 pT [GeV]", _edges(20, 500, 20)),
    PlotSpec("muon_wjets", "w1_gn2", hist(WRAW, "probe_W1_HyPER_GN2"), "W1 probe GN2 discriminant", "W1 GN2", _edges(-15, 15, 1)),
    PlotSpec("muon_wjets", "w2_gn2", hist(WRAW, "probe_W2_HyPER_GN2"), "W2 probe GN2 discriminant", "W2 GN2", _edges(-15, 15, 1)),
)

BLEP_RECO_KEY = (
    "NOSYS/Electron_basic_final_HyPER_BGN2ProbabilitiesReco/"
    "hist_nd_jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_compact_"
    "vs_jet_bLep_HyPER_GN2_quantile_vs_jet_bLep_HyPER_mLB_compact_"
    "vs_max_W_HyPER_GN2_WP_rank_vs_jet_bLep_HyPER_GN2_c_vs_light_"
    "vs_jet_bLep_HyPER_GN2_probability_status_Electron_basic_final_HyPER_BGN2ProbabilitiesReco"
)


@dataclass(frozen=True)
class Binned:
    edges: tuple[float, ...]
    values: tuple[float, ...]
    errors: tuple[float, ...]
    source_edges: tuple[float, ...] = ()


GENERATOR_COLOURS = {
    "Data": "#202124",
    "Powheg+Pythia": "#2468A2",
    "Powheg+Herwig": "#D97706",
    "Sherpa": "#2F855A",
}
GENERATOR_MARKERS = {
    "Data": "o",
    "Powheg+Pythia": "s",
    "Powheg+Herwig": "^",
    "Sherpa": "D",
}


KEY_OBSERVABLES = (
    {
        "group": "blep", "stem": "mlb", "probe": "bLep", "fit_or_control": "fit template",
        "closure_question": "Directly matches the bLep untagged m_lb fit observable; compare shape changes before attributing a fit-SF bias.",
        "limitation": "The current live ttbar template-comparison audit is unavailable because the D1c parent lacks the SV-mass fit axis.",
    },
    {
        "group": "blep", "stem": "sv_mass", "probe": "bLep", "fit_or_control": "fit-adjacent diagnostic",
        "closure_question": "Tests secondary-vertex mass modelling in the selected bLep population.",
        "limitation": "The reconstructed control histogram is not itself a matched fit-template comparison.",
    },
    {
        "group": "blep", "stem": "pt", "probe": "bLep", "fit_or_control": "fit binning/control",
        "closure_question": "Checks the bLep pT populations used by the flavour normalisations and explains the native four-bin source.",
        "limitation": "The 16_9 source is intrinsically four-bin; no finer same-population bLep pT source was found.",
    },
    {
        "group": "wjets", "stem": "w1_raw_gn2", "probe": "W1", "fit_or_control": "fit split/control",
        "closure_question": "Tests the W-probe GN2 discriminant used by the raw-GN2 split in the optimal closure model.",
        "limitation": "The plot is a reconstructed control distribution; it does not replace the unavailable matched template comparison.",
    },
    {
        "group": "wjets", "stem": "max_gn2", "probe": "W1/W2 pair", "fit_or_control": "control",
        "closure_question": "Checks the event-level W-pair tagging discriminator that can alter W-probe composition.",
        "limitation": "This is the maximum of the two reconstructed W-jet discriminants, not the event-level D1c score.",
    },
    {
        "group": "electron", "stem": "electron_pt", "probe": "selected electron", "fit_or_control": "control",
        "closure_question": "Checks lepton-selection and event-weight differences that can migrate the selected ttbar population.",
        "limitation": "It is not a fitted nuisance or direct calibration observable.",
    },
    {
        "group": "electron", "stem": "n_jets", "probe": "selected jets", "fit_or_control": "control",
        "closure_question": "Checks selected-event topology and background composition.",
        "limitation": "The native source stores only three merged categories (4, 5, >=6 jets).",
    },
    {
        "group": "muon_wjets", "stem": "w1_pt", "probe": "W1", "fit_or_control": "control",
        "closure_question": "Checks W-probe pT migration in the muon calibration control population.",
        "limitation": "This is a muon-channel control parent, not the electron-channel ttbar fit template.",
    },
)


CLOSURE_STUDIES = (
    {
        "study": "Sherpa closure",
        "configuration": REPO_ROOT / "Fit/20-9-Presentation/settings/alt_mc/ttbar_optimal_sherpa.ini",
        "postprocess_root": "/data/leet/FFTutorial/sim_cali_postprocess_5_9",
        "nominal_generator": "Sherpa",
        "alternative_generator": "Powheg+Pythia",
        "nominal_sample": "ttbar_nonallhad_Sherpa",
        "alternative_sample": "ttbar_nonallhad",
        "fit_result_directory": REPO_ROOT / "Fit/20-9-Presentation/fits/alt_mc/ttbar/optimal_sherpa/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_alt_mc_sherpa",
        "selection": "WAnti90; ttbar_sl; bLep/W-probe split settings from the configuration",
        "pT_bins": "bLep bottom [20,140,400]; charm/light [20,40,60,140,400]; W charm [20,40,140,400]",
    },
    {
        "study": "Powheg closure",
        "configuration": REPO_ROOT / "Fit/20-9-Presentation/settings/alt_mc/ttbar_optimal.ini",
        "postprocess_root": "/data/leet/FFTutorial/sim_cali_postprocess_5_9",
        "nominal_generator": "Powheg+Pythia",
        "alternative_generator": "Powheg+Herwig",
        "nominal_sample": "ttbar_nonallhad",
        "alternative_sample": "ttbar_nonallhad_Herwig",
        "fit_result_directory": REPO_ROOT / "Fit/20-9-Presentation/fits/alt_mc/ttbar/optimal/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_alt_mc",
        "selection": "WAnti90; ttbar_sl; bLep/W-probe split settings from the configuration",
        "pT_bins": "bLep bottom [20,140,400]; charm/light [20,40,60,140,400]; W charm [20,40,140,400]",
    },
)


def _edge_text(edges: Iterable[float]) -> str:
    return ",".join(f"{float(edge):.12g}" for edge in edges)


def _finite(value: Any) -> bool:
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def _csv_value(value: Any) -> Any:
    if value is None:
        return ""
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, float) and not math.isfinite(value):
        return ""
    return value


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty diagnostic table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _csv_value(row.get(key)) for key in fields})


def _git_info() -> dict[str, Any]:
    def run(*args: str) -> str:
        return subprocess.check_output(("git", *args), cwd=REPO_ROOT, text=True).strip()

    status = run("status", "--short")
    return {
        "commit": run("rev-parse", "HEAD"),
        "branch": run("branch", "--show-current"),
        "working_tree_modified": bool(status),
        "working_tree_status": status.splitlines(),
    }


def _open_sources(stack: ExitStack) -> dict[str, RootSource]:
    missing = [str(path) for _label, path in ALL_SOURCES if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing required Run-3 ROOT files:\n" + "\n".join(missing))
    opened = {}
    for label, path in ALL_SOURCES:
        source = stack.enter_context(RootSource(label, path))
        if source.file.TestBit(source.file.kRecovered):
            raise RuntimeError(f"ROOT file was recovered and is not trusted: {path}")
        opened[label] = source
    return opened


def _quality_row(label: str, path: str, histogram: Any, spec: PlotSpec) -> dict[str, Any]:
    arrays = histogram_arrays(histogram)
    values = [float(histogram.GetBinContent(index)) for index in range(histogram.GetNbinsX() + 2)]
    errors = [float(histogram.GetBinError(index)) for index in range(histogram.GetNbinsX() + 2)]
    if not all(_finite(value) and _finite(error) for value, error in zip(values, errors)):
        raise RuntimeError(f"Non-finite contents/errors: {label}/{path}")
    regular_sumw = sum(values[1:-1])
    regular_sumw2 = sum(error * error for error in errors[1:-1])
    underflow = values[0]
    overflow = values[-1]
    nonzero = sum(value != 0.0 for value in values[1:-1])
    effective = regular_sumw * regular_sumw / regular_sumw2 if regular_sumw2 > 0.0 else None
    display_edges, display_values, display_errors = rebin_histogram(
        arrays[0], arrays[1], arrays[2], spec.target_edges,
        label=f"{label}/{path}/quality",
    )
    display_nonzero = sum(value != 0.0 for value in display_values)
    total_abs = abs(underflow) + abs(regular_sumw) + abs(overflow)
    scale = max(1.0, abs(underflow), abs(overflow), abs(regular_sumw))
    if abs(regular_sumw) <= 1.0e-12 * scale and abs(overflow) > 1.0e-12 * scale:
        status = "unavailable_regular_empty_all_recorded_in_overflow"
    elif abs(regular_sumw) <= 1.0e-12 * scale:
        status = "unavailable_regular_empty"
    elif nonzero == 0:
        status = "unavailable_regular_empty"
    else:
        status = "usable"
    return {
        "source": label,
        "source_kind": SOURCE_KIND[label],
        "file": str(next(path for source_label, path in ALL_SOURCES if source_label == label)),
        "group": spec.group,
        "variable": spec.stem,
        "histogram_path": path,
        "source_class": histogram.ClassName(),
        "source_dimension": histogram.GetDimension(),
        "axis_title": histogram.GetXaxis().GetTitle(),
        "axis_min": histogram.GetXaxis().GetXmin(),
        "axis_max": histogram.GetXaxis().GetXmax(),
        "native_bin_count": histogram.GetNbinsX(),
        "source_edges": _edge_text(arrays[0]),
        "display_edges": _edge_text(display_edges),
        "display_bin_count": len(display_edges) - 1,
        "display_nonzero_bins": display_nonzero,
        "representation": spec.representation,
        "regular_sumw": regular_sumw,
        "regular_sumw2": regular_sumw2,
        "underflow": underflow,
        "overflow": overflow,
        "underflow_fraction_of_recorded": underflow / total_abs if total_abs else None,
        "overflow_fraction_of_recorded": overflow / total_abs if total_abs else None,
        "nonzero_regular_bins": nonzero,
        "effective_entries": effective,
        "status": status,
    }


def _validate_and_read(
    sources: dict[str, RootSource],
    spec: PlotSpec,
    quality_rows: list[dict[str, Any]],
    closure_rows: list[dict[str, Any]],
) -> dict[str, Binned] | None:
    source_edges: tuple[float, ...] | None = None
    rebinned: dict[str, Binned] = {}
    statuses = []
    for label, _path in ALL_SOURCES:
        histogram = sources[label].histogram(spec.histogram_path)
        quality = _quality_row(label, spec.histogram_path, histogram, spec)
        quality_rows.append(quality)
        statuses.append((label, quality["status"]))
        current_edges, values, errors = histogram_arrays(histogram)
        current_edges = tuple(current_edges)
        if source_edges is None:
            source_edges = current_edges
        elif len(source_edges) != len(current_edges) or any(
            not math.isclose(left, right, rel_tol=0.0, abs_tol=1.0e-9 * max(1.0, abs(left), abs(right)))
            for left, right in zip(source_edges, current_edges)
        ):
            raise RuntimeError(
                f"Incompatible ROOT axes for {spec.group}/{spec.stem}: "
                f"{label} has {current_edges}, expected {source_edges}"
            )
        final_edges, final_values, final_errors = rebin_histogram(
            current_edges,
            values,
            errors,
            spec.target_edges,
            label=f"{label}/{spec.histogram_path}",
        )
        quality.update({
            "display_regular_sumw": sum(final_values),
            "display_regular_sumw2": sum(error * error for error in final_errors),
            "display_nonzero_bins": sum(value != 0.0 for value in final_values),
        })
        rebinned[label] = Binned(final_edges, final_values, final_errors, source_edges=current_edges)
        closure_rows.append({
            "check": "exact_rebin",
            "group": spec.group,
            "variable": spec.stem,
            "source": label,
            "histogram_path": spec.histogram_path,
            "source_edges": _edge_text(current_edges),
            "display_edges": _edge_text(final_edges),
            "sumw_input": sum(values),
            "sumw_output": sum(final_values),
            "sumw2_input": sum(error * error for error in errors),
            "sumw2_output": sum(error * error for error in final_errors),
            "sumw_residual": sum(final_values) - sum(values),
            "sumw2_residual": sum(error * error for error in final_errors) - sum(error * error for error in errors),
            "status": "pass",
        })
    unusable = [f"{label}: {status}" for label, status in statuses if status != "usable"]
    if unusable:
        return None
    return rebinned


def _sum_binned(items: Iterable[Binned]) -> Binned:
    items = tuple(items)
    if not items:
        raise ValueError("Cannot sum an empty collection of binned histograms")
    edges = items[0].edges
    if any(item.edges != edges for item in items[1:]):
        raise RuntimeError("Attempted to sum incompatible display axes")
    source_edges = items[0].source_edges
    if any(item.source_edges != source_edges for item in items[1:]):
        raise RuntimeError("Attempted to sum incompatible native axes")
    values = tuple(sum(item.values[index] for item in items) for index in range(len(edges) - 1))
    errors = tuple(
        math.sqrt(sum(item.errors[index] ** 2 for item in items))
        for index in range(len(edges) - 1)
    )
    return Binned(edges, values, errors, source_edges=source_edges)


def _add_binned(left: Binned, right: Binned) -> Binned:
    if left.edges != right.edges:
        raise RuntimeError("Attempted to add incompatible display axes")
    if left.source_edges != right.source_edges:
        raise RuntimeError("Attempted to add incompatible native axes")
    return Binned(
        left.edges,
        tuple(a + b for a, b in zip(left.values, right.values)),
        tuple(math.sqrt(a * a + b * b) for a, b in zip(left.errors, right.errors)),
        source_edges=left.source_edges,
    )


def _ratio_series(numerator: Binned, denominator: Binned) -> tuple[tuple[float, ...], tuple[float, ...]]:
    values = []
    errors = []
    for n, en, d, ed in zip(numerator.values, numerator.errors, denominator.values, denominator.errors):
        if d == 0.0 or not all(_finite(value) for value in (n, en, d, ed)):
            values.append(math.nan)
            errors.append(math.nan)
        else:
            value, error = ratio_with_uncertainty(n, en, d, ed)
            values.append(value)
            errors.append(error)
    return tuple(values), tuple(errors)


def _step_xy(edges: tuple[float, ...], values: Iterable[float]) -> tuple[list[float], list[float]]:
    import numpy as np

    values = tuple(values)
    return list(np.repeat(edges, 2)[1:-1]), list(np.repeat(values, 2))


def _style_axis(axis: Any) -> None:
    try:
        from diagnostics.plot_style import style_axis
    except ImportError:
        axis.grid(True, axis="y", alpha=0.25)
    else:
        style_axis(axis)


def _ratio_limits(
    values: Iterable[float],
    errors: Iterable[float] = (),
    *,
    reference: float = 1.0,
) -> tuple[float, float]:
    """Choose a readable range without clipping finite ratio points.

    The minimum span is deliberately only a display choice.  All finite
    values and their displayed statistical errors are included before the
    padding is applied, so a discrepant bin cannot be hidden by a fixed
    universal range.
    """
    values = tuple(values)
    errors = tuple(errors)
    finite = []
    for index, value in enumerate(values):
        if not _finite(value):
            continue
        error = errors[index] if index < len(errors) and _finite(errors[index]) else 0.0
        finite.extend((float(value) - abs(float(error)), float(value) + abs(float(error))))
    if not finite:
        return (reference - 0.15, reference + 0.15)
    low = min(min(finite), reference)
    high = max(max(finite), reference)
    span = max(0.30 if reference == 1.0 else 30.0, high - low)
    padding = max(0.025 if reference == 1.0 else 2.5, 0.16 * span)
    low -= padding
    high += padding
    return (low, high) if high > low else (reference - 0.15, reference + 0.15)


def _ratio_x_positions(edges: Iterable[float], observable_type: str, count: int) -> tuple[tuple[float, ...], ...]:
    """Return display-only ratio positions; numerical bin centres stay unchanged."""
    edges = tuple(float(edge) for edge in edges)
    centres = tuple((left + right) / 2.0 for left, right in zip(edges, edges[1:]))
    if observable_type == "discrete" or count <= 1:
        return tuple(centres for _ in range(count))
    widths = tuple(right - left for left, right in zip(edges, edges[1:]))
    fractions = {
        2: (-0.14, 0.14),
        3: (-0.18, 0.0, 0.18),
    }.get(count, tuple(0.0 for _ in range(count)))
    positions = []
    for fraction in fractions:
        shifted = []
        for centre, width, left, right in zip(centres, widths, edges, edges[1:]):
            shift = fraction * width
            # Keep an offset point within its own physical bin, including at
            # the first and last display bins.
            shifted.append(min(right - 0.08 * width, max(left + 0.08 * width, centre + shift)))
        positions.append(tuple(shifted))
    return tuple(positions)


def _display_ratio(values: Iterable[float], errors: Iterable[float], *, reference: float) -> tuple[tuple[float, ...], tuple[float, ...]]:
    if reference == 1.0:
        return tuple(values), tuple(errors)
    return (
        tuple(100.0 * (float(value) - 1.0) if _finite(value) else math.nan for value in values),
        tuple(100.0 * float(error) if _finite(error) else math.nan for error in errors),
    )


def _save_plot(fig: Any, path: Path) -> list[Path]:
    path.parent.mkdir(parents=True, exist_ok=True)
    outputs = []
    for suffix in (".png", ".pdf"):
        target = path.with_suffix(suffix)
        fig.savefig(target, dpi=220, bbox_inches="tight")
        outputs.append(target)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return outputs


def _plot_comparison(
    path: Path,
    spec: PlotSpec,
    series: list[tuple[str, Binned, str]],
    ratios: list[tuple[str, tuple[float, ...], tuple[float, ...], str]],
    *,
    ylabel: str,
    ratio_ylabel: str,
    title: str,
    ratio_reference: float = 1.0,
    show_common_background_note: bool = False,
) -> list[Path]:
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.ticker import MaxNLocator

    centres = np.asarray([(left + right) / 2.0 for left, right in zip(spec.target_edges, spec.target_edges[1:])])
    fig, (upper, lower) = plt.subplots(
        2, 1, figsize=(8.6, 7.4), sharex=True,
        gridspec_kw={"height_ratios": (3.0, 1.55), "hspace": 0.05},
    )
    for label, binned, role in series:
        colour = GENERATOR_COLOURS.get(label, "#555555")
        if role == "data":
            upper.errorbar(
                centres, binned.values, yerr=binned.errors, fmt="o", color=colour,
                markersize=5.0, markeredgewidth=0.9, linewidth=1.0,
                elinewidth=1.0, capsize=2.5, label=label, zorder=5,
            )
        else:
            upper.stairs(binned.values, binned.edges, color=colour, linewidth=1.6, label=label)
    for value, line_label in spec.vertical_lines:
        upper.axvline(value, color="#202124", linestyle="--", linewidth=1.0, label=line_label)
        lower.axvline(value, color="#202124", linestyle="--", linewidth=0.9)
    upper.set_title(title)
    upper.set_ylabel(ylabel)
    upper.legend(loc="best", frameon=False, fontsize=8.8, ncol=2)
    if show_common_background_note:
        upper.text(
            0.01, 0.97,
            "common W+jets, Z+jets, single-top and diboson added once",
            transform=upper.transAxes, ha="left", va="top", fontsize=7.8,
            color="#4B5563",
        )
    _style_axis(upper)
    ratio_positions = _ratio_x_positions(spec.target_edges, spec.observable_type, len(ratios))
    ratio_values_for_limits = []
    ratio_errors_for_limits = []
    for index, (label, values, errors, colour) in enumerate(ratios):
        ratio_values_for_limits.extend(values)
        ratio_errors_for_limits.extend(errors)
        marker = next(
            (GENERATOR_MARKERS[key] for key in GENERATOR_MARKERS if key in label),
            "o",
        )
        lower.errorbar(
            ratio_positions[index], values, yerr=errors, fmt=marker, color=colour,
            markersize=5.0, markeredgewidth=0.8, linewidth=1.0, elinewidth=1.0,
            capsize=2.5, label=label, zorder=4 + index,
        )
    lower.axhline(ratio_reference, color="black", linewidth=1.0, zorder=1)
    lower.set_ylabel(ratio_ylabel)
    lower.set_xlabel(spec.xlabel)
    lower.set_ylim(_ratio_limits(ratio_values_for_limits, ratio_errors_for_limits, reference=ratio_reference))
    lower.legend(loc="best", frameon=False, fontsize=8.5, ncol=2)
    _style_axis(lower)
    if spec.tick_labels:
        lower.set_xticks(centres)
        lower.set_xticklabels(spec.tick_labels)
    else:
        lower.xaxis.set_major_locator(MaxNLocator(nbins=8))
    if spec.visible_range:
        upper.set_xlim(*spec.visible_range)
    else:
        upper.set_xlim(spec.target_edges[0], spec.target_edges[-1])
    return _save_plot(fig, path)


def _plot_composition(path: Path, spec: PlotSpec, data: Binned, components: list[tuple[str, Binned]], total: Binned) -> list[Path]:
    import matplotlib.pyplot as plt
    import numpy as np

    colours = {
        "Powheg+Pythia": "#2468A2", "W+jets": "#D9822B", "Z+jets": "#4C956C",
        "Single-top": "#7A5AA6", "Diboson": "#9CA3AF",
    }
    centres = np.asarray([(left + right) / 2.0 for left, right in zip(spec.target_edges, spec.target_edges[1:])])
    widths = np.diff(np.asarray(spec.target_edges))
    fig, (upper, lower) = plt.subplots(
        2, 1, figsize=(8.4, 7.0), sharex=True,
        gridspec_kw={"height_ratios": (3.2, 1.2), "hspace": 0.05},
    )
    bottom = np.zeros(len(centres))
    for label, binned in components:
        values = np.asarray(binned.values)
        upper.bar(
            centres, values, width=widths, bottom=bottom, align="center",
            color=colours[label], alpha=0.83, linewidth=0.25, edgecolor="white", label=label,
        )
        bottom += values
    upper.stairs(total.values, total.edges, color="black", linewidth=1.5, label="Total nominal prediction")
    upper.errorbar(
        centres, data.values, yerr=data.errors, fmt=GENERATOR_MARKERS["Data"],
        color=GENERATOR_COLOURS["Data"], markersize=5.0, markeredgewidth=0.9,
        linewidth=1.0, elinewidth=1.0, capsize=2.5, label="Data", zorder=5,
    )
    for value, line_label in spec.vertical_lines:
        upper.axvline(value, color="#202124", linestyle="--", linewidth=1.0, label=line_label)
        lower.axvline(value, color="#202124", linestyle="--", linewidth=0.9)
    upper.set_title("bLep CvsLight: nominal background composition")
    upper.set_ylabel("Sumw per displayed bin")
    upper.legend(loc="best", frameon=False, fontsize=8.3, ncol=2)
    _style_axis(upper)
    ratio_values, ratio_errors = _ratio_series(data, total)
    lower.errorbar(
        centres, ratio_values, yerr=ratio_errors, fmt=GENERATOR_MARKERS["Data"],
        color=GENERATOR_COLOURS["Data"], markersize=5.0, markeredgewidth=0.8,
        linewidth=1.0, elinewidth=1.0, capsize=2.5, label="Data / total MC",
    )
    lower.axhline(1.0, color="black", linewidth=0.9)
    lower.set_ylabel("Data / total MC")
    lower.set_xlabel(spec.xlabel)
    lower.set_ylim(_ratio_limits(ratio_values, ratio_errors))
    lower.legend(frameon=False, fontsize=8.3)
    _style_axis(lower)
    if spec.visible_range:
        upper.set_xlim(*spec.visible_range)
    else:
        upper.set_xlim(spec.target_edges[0], spec.target_edges[-1])
    return _save_plot(fig, path)


def _raw_table_row(spec: PlotSpec, index: int, binned: Binned) -> dict[str, Any]:
    source_edges = binned.source_edges or binned.edges
    return {
        "group": spec.group,
        "variable": spec.stem,
        "histogram_path": spec.histogram_path,
        "bin": index + 1,
        "source_axis_edges": _edge_text(source_edges),
        "source_edge_low": binned.edges[index],
        "source_edge_high": binned.edges[index + 1],
        "display_edge_low": binned.edges[index],
        "display_edge_high": binned.edges[index + 1],
        "display_edges": _edge_text(binned.edges),
        "representation": spec.representation,
        "observable_type": spec.observable_type,
        "selection": spec.selection,
    }


def _write_data_mc(spec: PlotSpec, arrays: dict[str, Binned], output: Path, closure_rows: list[dict[str, Any]]) -> list[Path]:
    background = _sum_binned(arrays[label] for label, _path in BACKGROUNDS)
    predictions = {label: _add_binned(arrays[label], background) for label, _path in GENERATORS}
    data = arrays[DATA[0]]
    for label, prediction in predictions.items():
        for index in range(len(prediction.values)):
            closure_rows.append({
                "check": "complete_prediction_components",
                "group": spec.group,
                "variable": spec.stem,
                "hypothesis": label,
                "bin": index + 1,
                "signal_sumw": arrays[label].values[index],
                "background_sumw": background.values[index],
                "prediction_sumw": prediction.values[index],
                "sumw_residual": prediction.values[index] - arrays[label].values[index] - background.values[index],
                "signal_sumw2": arrays[label].errors[index] ** 2,
                "background_sumw2": background.errors[index] ** 2,
                "prediction_sumw2": prediction.errors[index] ** 2,
                "sumw2_residual": prediction.errors[index] ** 2 - arrays[label].errors[index] ** 2 - background.errors[index] ** 2,
                "status": "pass",
            })
    figures = []
    for normalisation in ("absolute", "unit_area"):
        if normalisation == "absolute":
            plotted_data = data
            plotted_predictions = predictions
            ylabel = "Sumw per displayed bin"
            title = f"{spec.title}: data / complete MC predictions"
        else:
            data_values, data_errors = normalise_shape(data.values, data.errors)
            plotted_data = Binned(data.edges, tuple(data_values), tuple(data_errors), source_edges=data.source_edges)
            plotted_predictions = {}
            for label, prediction in predictions.items():
                values, errors = normalise_shape(prediction.values, prediction.errors)
                plotted_predictions[label] = Binned(prediction.edges, tuple(values), tuple(errors), source_edges=prediction.source_edges)
            ylabel = "fraction per displayed bin"
            title = f"{spec.title}: unit-area data / complete MC predictions"
        series = [("Data", plotted_data, "data")]
        series.extend((label, plotted_predictions[label], "prediction") for label, _path in GENERATORS)
        ratios = []
        rows = []
        for label, _path in GENERATORS:
            prediction = plotted_predictions[label]
            ratio_values, ratio_errors = _ratio_series(plotted_data, prediction)
            ratios.append((f"Data / {label}", ratio_values, ratio_errors, GENERATOR_COLOURS[label]))
            for index in range(len(prediction.values)):
                row = _raw_table_row(spec, index, prediction)
                row.update({
                    "hypothesis": label,
                    "normalisation": normalisation,
                    "data_sumw": plotted_data.values[index],
                    "data_error": plotted_data.errors[index],
                    "signal_sumw": arrays[label].values[index],
                    "background_sumw": background.values[index],
                    "background_error": background.errors[index],
                    "prediction_sumw": prediction.values[index],
                    "prediction_error": prediction.errors[index],
                    "data_over_prediction": ratio_values[index],
                    "data_over_prediction_error": ratio_errors[index],
                    "background_components": "W+jets;Z+jets;Single-top;Diboson",
                })
                rows.append(row)
        _write_csv(output / "tables" / "ttbar" / "data_mc" / spec.group / f"{spec.stem}_{normalisation}.csv", rows)
        figures.extend(_plot_comparison(
            output / "figures" / "ttbar" / "data_mc" / spec.group / f"{spec.stem}_{normalisation}",
            spec, series, ratios,
            ylabel=ylabel, ratio_ylabel="Data / prediction", title=title,
            show_common_background_note=True,
        ))
        if normalisation == "unit_area":
            for label, prediction in plotted_predictions.items():
                closure_rows.append({
                    "check": "unit_area_closure",
                    "group": spec.group,
                    "variable": spec.stem,
                    "hypothesis": label,
                    "normalisation": normalisation,
                    "data_fraction_sum": sum(plotted_data.values),
                    "prediction_fraction_sum": sum(prediction.values),
                    "status": "pass",
                })
    return figures


def _write_mc_mc(spec: PlotSpec, arrays: dict[str, Binned], output: Path, closure_rows: list[dict[str, Any]]) -> list[Path]:
    reference = arrays[GENERATORS[0][0]]
    figures = []
    ratio_colours = {
        "Powheg+Herwig": GENERATOR_COLOURS["Powheg+Herwig"],
        "Sherpa": GENERATOR_COLOURS["Sherpa"],
    }
    for normalisation in ("absolute", "unit_area"):
        plotted = {}
        for label, _path in GENERATORS:
            if normalisation == "absolute":
                plotted[label] = arrays[label]
            else:
                values, errors = normalise_shape(arrays[label].values, arrays[label].errors)
                plotted[label] = Binned(
                    arrays[label].edges, tuple(values), tuple(errors),
                    source_edges=arrays[label].source_edges,
                )
            closure_rows.append({
                "check": "mc_mc_unit_area_closure" if normalisation == "unit_area" else "mc_mc_absolute_inventory",
                "group": spec.group,
                "variable": spec.stem,
                "source": label,
                "normalisation": normalisation,
                "sumw": sum(plotted[label].values),
                "status": "pass",
            })
        series = [(label, plotted[label], "prediction") for label, _path in GENERATORS]
        ratios = []
        rows = []
        for label, _path in GENERATORS:
            ratio_values = tuple(1.0 for _value in plotted[label].values)
            ratio_errors = tuple(0.0 for _value in plotted[label].values)
            if label != GENERATORS[0][0]:
                ratio_values, ratio_errors = _ratio_series(plotted[label], plotted[GENERATORS[0][0]])
            display_values, display_errors = _display_ratio(
                ratio_values, ratio_errors,
                reference=1.0 if normalisation == "absolute" else 0.0,
            )
            if label != GENERATORS[0][0]:
                ratios.append((f"{label} / Powheg+Pythia", display_values, display_errors, ratio_colours[label]))
            for index in range(len(plotted[label].values)):
                row = _raw_table_row(spec, index, plotted[label])
                row.update({
                    "source": label,
                    "reference_source": "Powheg+Pythia",
                    "normalisation": normalisation,
                    "value": plotted[label].values[index],
                    "error": plotted[label].errors[index],
                    "reference_value": reference.values[index] if normalisation == "absolute" else plotted["Powheg+Pythia"].values[index],
                    "reference_error": reference.errors[index] if normalisation == "absolute" else plotted["Powheg+Pythia"].errors[index],
                    "ratio_to_pythia": ratio_values[index],
                    "ratio_to_pythia_error": ratio_errors[index],
                    "ratio_display_value": display_values[index],
                    "ratio_display_error": display_errors[index],
                    "ratio_display_units": "ratio" if normalisation == "absolute" else "percent_difference",
                    "backgrounds_included": False,
                })
                rows.append(row)
        _write_csv(output / "tables" / "ttbar" / "mc_mc" / spec.group / f"{spec.stem}_{normalisation}.csv", rows)
        figures.extend(_plot_comparison(
            output / "figures" / "ttbar" / "mc_mc" / spec.group / f"{spec.stem}_{normalisation}",
            spec, series, ratios,
            ylabel="Sumw per displayed bin" if normalisation == "absolute" else "fraction per displayed bin",
            ratio_ylabel=(
                "generator / Powheg+Pythia"
                if normalisation == "absolute"
                else "(generator / Powheg+Pythia − 1) [%]"
            ),
            title=f"{spec.title}: ttbar-only MC/MC" + (" shape-only" if normalisation == "unit_area" else ""),
            ratio_reference=1.0 if normalisation == "absolute" else 0.0,
        ))
    return figures


def _write_composition(spec: PlotSpec, arrays: dict[str, Binned], output: Path) -> list[Path]:
    components = [(GENERATORS[0][0], arrays[GENERATORS[0][0]])] + [(label, arrays[label]) for label, _path in BACKGROUNDS]
    total = _sum_binned(item for _label, item in components)
    rows = []
    for index in range(len(total.values)):
        component_values = [(item.values[index], item.errors[index]) for _label, item in components]
        if total.values[index] <= 0.0:
            raise ValueError(f"Non-positive nominal composition total in {spec.stem}, bin {index + 1}")
        for component_index, (label, item) in enumerate(components):
            fraction, fraction_error = fraction_with_uncertainty(
                item.values[index], item.errors[index], component_values, component_index=component_index,
            )
            row = _raw_table_row(spec, index, total)
            row.update({
                "component": label,
                "component_sumw": item.values[index],
                "component_error": item.errors[index],
                "fraction_of_total": fraction,
                "fraction_of_total_error": fraction_error,
                "total_prediction_sumw": total.values[index],
                "total_prediction_error": total.errors[index],
                "closure_sumw": total.values[index] - sum(value for value, _error in component_values),
                "closure_sumw2": total.errors[index] ** 2 - sum(error ** 2 for _value, error in component_values),
            })
            rows.append(row)
    _write_csv(output / "tables" / "ttbar" / "background_composition" / f"{spec.stem}.csv", rows)
    return _plot_composition(
        output / "figures" / "ttbar" / "background_composition" / spec.stem,
        spec, arrays[DATA[0]], components, total,
    )


def _blep_category_rows(output: Path, sources: dict[str, RootSource], closure_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for label, _path in ALL_SOURCES:
        parent = sources[label].file.Get(BLEP_RECO_KEY)
        if not parent:
            raise RuntimeError(f"Missing exact bLep CvsLight score/status parent: {sources[label].path}")
        if not parent.InheritsFrom("THnBase") or int(parent.GetNdimensions()) != 7:
            raise RuntimeError(f"Wrong bLep CvsLight parent class/dimension in {sources[label].path}")
        categories = cvslight_truth_sf.score_category_yields_from_parent(parent, score_axis=5, status_axis=6, projection_axis=0)
        valid = (categories["low"][0] + categories["high"][0], categories["low"][1] + categories["high"][1])
        for category in ("low", "high", "invalid"):
            value, variance = categories[category]
            if category in ("low", "high"):
                fraction, fraction_error, fraction_status = contained_efficiency(value, valid[0], variance, valid[1])
                denominator_name = "valid"
            else:
                fraction, fraction_error, fraction_status = contained_efficiency(value, categories["inclusive"][0], variance, categories["inclusive"][1])
                denominator_name = "inclusive"
            rows.append({
                "source": label,
                "source_kind": SOURCE_KIND[label],
                "source_file": str(sources[label].path),
                "parent_key": BLEP_RECO_KEY,
                "score_definition": "reconstructed bLep GN2 CvsLight = pC/(pC + plight)",
                "score_threshold": 0.90,
                "score_category": category,
                "score_inequality": {"low": "status 0 and score < 0.90", "high": "status 0 and score >= 0.90", "invalid": "status 1-5 or status-0 score underflow"}[category],
                "sumw": value,
                "sumw2": variance,
                "effective_entries": effective_count(value, variance),
                "fraction": fraction,
                "fraction_error": fraction_error,
                "fraction_denominator": denominator_name,
                "fraction_status": fraction_status,
                "full_sumw": categories["inclusive"][0],
                "full_sumw2": categories["inclusive"][1],
                "valid_sumw": valid[0],
                "valid_sumw2": valid[1],
                "score_underflow_sumw": categories["score_underflow"][0],
                "score_underflow_sumw2": categories["score_underflow"][1],
                "score_overflow_sumw": categories["score_overflow"][0],
                "score_overflow_sumw2": categories["score_overflow"][1],
            })
        residual = categories["residual"]
        closure_rows.append({
            "check": "cvslight_score_category_closure",
            "source": label,
            "parent_key": BLEP_RECO_KEY,
            "low_plus_high_plus_invalid_sumw": categories["low"][0] + categories["high"][0] + categories["invalid"][0],
            "full_sumw": categories["inclusive"][0],
            "sumw_residual": residual[0],
            "low_plus_high_plus_invalid_sumw2": categories["low"][1] + categories["high"][1] + categories["invalid"][1],
            "full_sumw2": categories["inclusive"][1],
            "sumw2_residual": residual[1],
            "status": "pass" if abs(residual[0]) <= 1.0e-8 * max(1.0, abs(categories["inclusive"][0])) and abs(residual[1]) <= 1.0e-8 * max(1.0, abs(categories["inclusive"][1])) else "FAIL",
        })
    _write_csv(output / "tables" / "ttbar" / "score_categories" / "cvslight.csv", rows)
    return rows


def _write_cvslight_summary(output: Path, category_rows: list[dict[str, Any]]) -> None:
    by_source = {label: [row for row in category_rows if row["source"] == label] for label, _path in ALL_SOURCES}
    rows = []
    for label, entries in by_source.items():
        lookup = {entry["score_category"]: entry for entry in entries}
        full = float(lookup["low"]["full_sumw"])
        valid = float(lookup["low"]["valid_sumw"])
        low = float(lookup["low"]["sumw"])
        high = float(lookup["high"]["sumw"])
        invalid = float(lookup["invalid"]["sumw"])
        rows.append({
            "source": label,
            "source_kind": SOURCE_KIND[label],
            "full_yield": full,
            "valid_yield": valid,
            "low_yield": low,
            "high_yield": high,
            "invalid_yield": invalid,
            "low_fraction_of_valid": low / valid if valid else None,
            "high_fraction_of_valid": high / valid if valid else None,
            "invalid_fraction_of_full": invalid / full if full else None,
            "generator_comparison_role": "nominal reference" if label == "Powheg+Pythia" else ("alternative generator" if SOURCE_KIND[label] == "generator" else "common background/data"),
            "interpretation": "normalisation and low/high/invalid migration summary; unit-area shape alone is not a data preference test",
        })
    nominal_full = next(row["full_yield"] for row in rows if row["source"] == "Powheg+Pythia")
    background_full = sum(row["full_yield"] for row in rows if row["source_kind"] == "background")
    for row in rows:
        row["background_fraction_of_nominal_plus_background"] = background_full / (nominal_full + background_full) if nominal_full + background_full else None
    _write_csv(output / "tables" / "ttbar" / "score_categories" / "cvslight_generator_summary.csv", rows)


def _run_truth_sf(output: Path) -> list[dict[str, Any]]:
    summaries = []
    for topology in cvslight_truth_sf.build_topologies(ROOTDIR, REPO_ROOT):
        table_dir = output / "tables" / "cvslight_truth_sf" / topology.name
        figure_dir = output / "figures" / "cvslight_truth_sf" / topology.name
        result = cvslight_truth_sf.run_topology(topology, table_dir, figure_output=figure_dir)
        summaries.append({
            "topology": topology.name,
            "probe": topology.display_name,
            "selection": topology.selection,
            "nominal_generator": topology.nominal_label,
            "alternative_generator": topology.alternative_label,
            "nominal_source": str(topology.nominal_path),
            "alternative_source": str(topology.alternative_path),
            "parent_key": topology.parent_key,
            "pT_bins": ";".join(f"[{low},{high})" for low, high in topology.pt_bins),
            "status": result["status"],
        })
    _write_csv(output / "tables" / "cvslight_truth_sf" / "topology_summary.csv", summaries)
    return summaries


def _write_truth_parent_inventory(output: Path) -> None:
    rows = []
    for topology in cvslight_truth_sf.build_topologies(ROOTDIR, REPO_ROOT):
        for label, path in ((topology.nominal_label, topology.nominal_path), (topology.alternative_label, topology.alternative_path)):
            rows.append({"source": label, "source_file": str(path), "topology": topology.name, "parent_key": topology.parent_key, "selection": topology.selection, "status": "required exact sparse parent"})
    _write_csv(output / "validation" / "truth_parent_inventory.csv", rows)


def _write_input_inventory(output: Path) -> None:
    rows = []
    seen = set()
    for label, path in ALL_SOURCES:
        key = str(path.resolve())
        if key in seen:
            continue
        seen.add(key)
        rows.append({
            "label": label,
            "role": SOURCE_KIND[label],
            "path": str(path),
            "filename": path.name,
            "required": True,
            "exists": path.is_file(),
            "size_bytes": path.stat().st_size if path.is_file() else None,
            "modified_utc": datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat() if path.is_file() else None,
        })
    for topology in cvslight_truth_sf.build_topologies(ROOTDIR, REPO_ROOT):
        for role, label, path in (
            (f"{topology.name}_nominal", topology.nominal_label, topology.nominal_path),
            (f"{topology.name}_alternative", topology.alternative_label, topology.alternative_path),
        ):
            key = str(path.resolve())
            if key in seen:
                continue
            seen.add(key)
            rows.append({
                "label": label,
                "role": role,
                "path": str(path),
                "filename": path.name,
                "required": True,
                "exists": path.is_file(),
                "size_bytes": path.stat().st_size if path.is_file() else None,
                "modified_utc": datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat() if path.is_file() else None,
            })
    _write_csv(output / "validation" / "input_inventory.csv", rows)


def _key_info(spec: PlotSpec) -> dict[str, Any]:
    for item in KEY_OBSERVABLES:
        if item["group"] == spec.group and item["stem"] == spec.stem:
            return item
    return {
        "probe": spec.group,
        "fit_or_control": "control",
        "closure_question": "Supporting reconstructed-shape diagnostic.",
        "limitation": "Not in the curated closure-priority subset.",
    }


def _fit_template_reference(spec: PlotSpec) -> str:
    if spec.stem == "mlb":
        return "[region_split.blep_untagged_mlb] m_lb children"
    if spec.stem in {"w1_raw_gn2", "w2_raw_gn2", "min_gn2", "max_gn2"}:
        return "[region_split.wprobe_raw_gn2] raw-GN2 parent(s)"
    if spec.stem in {"sv_mass", "pt"} and spec.group == "blep":
        return "bLep pT/SV-mass fit population; exact matched template unavailable"
    return "not a direct fit template"


def _region_for_spec(spec: PlotSpec) -> str:
    if spec.group.startswith("muon"):
        return "Muon calibration control diagnostics (16_9)"
    if "BQuality" in spec.histogram_path:
        return "Electron B-quality diagnostics (16_9)"
    if "BGN2" in spec.histogram_path:
        return "Electron bLep GN2 diagnostics (16_9)"
    return "Electron calibration control diagnostics (16_9)"


def _write_observable_binning_audit(output: Path, sources: dict[str, RootSource]) -> None:
    rows = []
    reference = sources[GENERATORS[0][0]]
    for spec in PLOTS:
        histogram = reference.histogram(spec.histogram_path)
        edges, values, errors = histogram_arrays(histogram)
        edges = tuple(edges)
        display_edges, display_values, _display_errors = rebin_histogram(
            edges, values, errors, spec.target_edges,
            label=f"{GENERATORS[0][0]}/{spec.histogram_path}/audit",
        )
        regular_sumw = sum(values)
        underflow = float(histogram.GetBinContent(0))
        overflow = float(histogram.GetBinContent(histogram.GetNbinsX() + 1))
        recorded = abs(underflow) + abs(regular_sumw) + abs(overflow)
        key = _key_info(spec)
        if len(edges) - 1 == 4:
            four_bin_operation = "native source has four bins; display uses every native boundary"
        elif len(spec.target_edges) - 1 == 4:
            four_bin_operation = "exact display merge to four requested bins from a finer native axis"
        else:
            four_bin_operation = "not a four-bin source or display"
        axes_match = True
        for label, _path in ALL_SOURCES:
            other_edges, _other_values, _other_errors = histogram_arrays(
                sources[label].histogram(spec.histogram_path)
            )
            if tuple(other_edges) != edges:
                axes_match = False
                break
        rows.append({
            "observable": f"{spec.group}/{spec.stem}",
            "file": str(ROOTDIR / "ttbar_nonallhad_run3.root"),
            "histogram_path": spec.histogram_path,
            "source_class": histogram.ClassName(),
            "source_dimension": histogram.GetDimension(),
            "axis_title": histogram.GetXaxis().GetTitle(),
            "axis_min": histogram.GetXaxis().GetXmin(),
            "axis_max": histogram.GetXaxis().GetXmax(),
            "native_bin_count": histogram.GetNbinsX(),
            "native_edges": _edge_text(edges),
            "native_populated_bins": sum(value != 0.0 for value in values),
            "regular_sumw": regular_sumw,
            "underflow": underflow,
            "overflow": overflow,
            "underflow_fraction": underflow / recorded if recorded else None,
            "overflow_fraction": overflow / recorded if recorded else None,
            "display_edges": _edge_text(display_edges),
            "display_bin_count": len(display_edges) - 1,
            "display_populated_bins": sum(value != 0.0 for value in display_values),
            "representation": spec.representation,
            "observable_type": spec.observable_type,
            "selection": spec.selection,
            "probe": key["probe"],
            "fit_or_control": key["fit_or_control"],
            "fit_template_reference": _fit_template_reference(spec),
            "all_input_axes_identical": axes_match,
            "four_bin_operation": four_bin_operation,
            "same_population_as_fit_template": "not established; see closure_observable_mapping.csv",
            "comments": key["limitation"],
        })
    _write_csv(output / "validation" / "key_observable_binning_audit.csv", rows)
    four = [row for row in rows if "four" in row["four_bin_operation"] and "not a four" not in row["four_bin_operation"]]
    lines = [
        "# Key-observable binning audit",
        "",
        "This audit uses the Powheg+Pythia 16_9 merged input as the representative source and verifies the native axis against every data/MC/background input. Display bins are exact combinations of native ROOT bins.",
        "",
        "## Four-bin figures",
        "",
    ]
    if four:
        for row in four:
            lines.append(
                f"- `{row['observable']}`: native `{row['native_edges']}`; display `{row['display_edges']}`. "
                f"{row['four_bin_operation']}. This is not a truth-SF pT grid imposed on a finer reconstructed histogram."
            )
    else:
        lines.append("No four-bin source or display was found.")
    lines.extend([
        "",
        "## Important distinctions",
        "",
        "- `electron/electron_pt` and `muon/muon_pt` are 50-bin native 0–500 GeV histograms displayed after exact 20 GeV merges.",
        "- `muon_wjets/w1_pt` and `w2_pt` are 96-bin native 5 GeV histograms displayed after exact 20 GeV merges.",
        "- `muon_wjets/sv_mass` is an encoded/transformed W SV-mass observable. Its numerical axis is retained, but it is not labelled as MeV.",
        "- The electron and muon MET sources remain unavailable because their regular bins are empty and all recorded yield is overflow; no overflow folding is performed.",
        "",
        "The complete machine-readable audit is `key_observable_binning_audit.csv`. The fit pT intervals in the closure settings are recorded separately and are not used to manufacture finer reconstructed-shape bins.",
    ])
    (output / "validation" / "key_observable_binning_audit.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_closure_mapping(output: Path) -> None:
    rows = []
    for study in CLOSURE_STUDIES:
        for spec in PLOTS:
            key = _key_info(spec)
            rows.append({
                "closure_study": study["study"],
                "observable": f"{spec.group}/{spec.stem}",
                "region": _region_for_spec(spec),
                "probe": key["probe"],
                "fit_or_control": key["fit_or_control"],
                "histogram_path": spec.histogram_path,
                "nominal_generator": study["nominal_generator"],
                "alternative_generator": study["alternative_generator"],
                "nominal_sample": study["nominal_sample"],
                "alternative_sample_as_pseudodata": study["alternative_sample"],
                "fit_template_reference": _fit_template_reference(spec),
                "configuration": str(study["configuration"]),
                "fit_result_directory": str(study["fit_result_directory"]),
                "postprocess_root": study["postprocess_root"],
                "selection": study["selection"],
                "pT_bins": study["pT_bins"],
                "selection_match_status": "not exact: diagnostic is 16_9 merged control input; closure configuration points to 5_9",
                "comments": "target=alt_mc observes the alternative sample plus common backgrounds. Reconstructed data/MC and MC/MC plots support a closure hypothesis; they are not matched pseudo-data template comparisons.",
            })
    _write_csv(output / "validation" / "closure_observable_mapping.csv", rows)

    template_rows = []
    audit_path = REPO_ROOT / "Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/ttbar_fit_comparison.csv"
    reason = "No exact template-level comparison produced: T0/T1/T2/T3 were blocked by workspace-memory failures; T4/T5 were blocked because the live D1c parent lacks the SV-mass fit axis."
    for study in CLOSURE_STUDIES:
        template_rows.append({
            "closure_study": study["study"],
            "configuration": str(study["configuration"]),
            "fit_result_directory": str(study["fit_result_directory"]),
            "nominal_generator": study["nominal_generator"],
            "alternative_generator_as_pseudodata": study["alternative_generator"],
            "nominal_sample": study["nominal_sample"],
            "alternative_sample": study["alternative_sample"],
            "selection": study["selection"],
            "pT_bins": study["pT_bins"],
            "template_audit": str(audit_path),
            "status": "unavailable",
            "reason": reason,
            "safe_interpretation": "Use reconstructed control shape comparisons as supporting evidence only; do not call them closure-template comparisons.",
        })
    _write_csv(output / "validation" / "closure_template_inventory.csv", template_rows)


def _write_key_observables(output: Path) -> None:
    spec_lookup = {(spec.group, spec.stem): spec for spec in PLOTS}
    rows = []
    for item in KEY_OBSERVABLES:
        spec = spec_lookup[(item["group"], item["stem"])]
        for family in ("data_mc", "mc_mc"):
            for normalisation in ("absolute", "unit_area"):
                relative = f"figures/ttbar/{family}/{spec.group}/{spec.stem}_{normalisation}"
                csv_path = f"tables/ttbar/{family}/{spec.group}/{spec.stem}_{normalisation}.csv"
                rows.append({
                    "observable": f"{spec.group}/{spec.stem}",
                    "family": family,
                    "normalisation": normalisation,
                    "figure_png": relative + ".png",
                    "figure_pdf": relative + ".pdf",
                    "table_csv": csv_path,
                    "region": _region_for_spec(spec),
                    "probe": item["probe"],
                    "fit_or_control": item["fit_or_control"],
                    "lower_panel": "Data / complete prediction" if family == "data_mc" else ("generator / Powheg+Pythia" if normalisation == "absolute" else "(generator / Powheg+Pythia - 1) [%]"),
                    "closure_question": item["closure_question"],
                    "limitation": item["limitation"],
                })
    _write_csv(output / "key_observables.csv", rows)
    lines = [
        "# Curated closure-comparison observables",
        "",
        "This index points to the authoritative figures and CSVs. It does not duplicate plots. The subset prioritises reconstructed observables connected to the ttbar closure settings; the existing bLep CvsLight and Zll truth-SF products remain available but are not promoted here as an explanation of the Zll question.",
        "",
    ]
    for item in KEY_OBSERVABLES:
        spec = spec_lookup[(item["group"], item["stem"])]
        lines.extend([
            f"## `{spec.group}/{spec.stem}` — {spec.title}",
            "",
            f"- Probe/population: {item['probe']}; {_region_for_spec(spec)}.",
            f"- Fit role: {item['fit_or_control']}; representation: {spec.representation}.",
            f"- Closure question: {item['closure_question']}",
            f"- Limitation: {item['limitation']}",
            f"- Data/MC: `figures/ttbar/data_mc/{spec.group}/{spec.stem}_absolute.png` and `_unit_area.png`.",
            f"- ttbar-only MC/MC: `figures/ttbar/mc_mc/{spec.group}/{spec.stem}_absolute.png` and `_unit_area.png`.",
            "",
        ])
    (output / "key_observables.md").write_text("\n".join(lines), encoding="utf-8")


def _write_readme(output: Path) -> None:
    (output / "README.md").write_text(
        """# Run-3 generator and CvsLight diagnostics

This is the canonical presentation output for the merged Run-3 ttbar generator comparisons and the conditional CvsLight truth-SF checks.

## Reproduce

```bash
cd /home/leet/FF/sim_cali_test
source Fit/setup.sh
python Postprocess/diagnostics/run_ttbar_generator_comparison.py
```

The runner has no required command-line arguments. It uses the verified merged input directory `/data/leet/FFTutorial/sim_cali_postprocess_16_9/all` and publishes only below the canonical `diagnostics/generator_and_cvslight` directory. Generation is staged and the previous owned package is retained if validation fails.

## Conventions

- Data/MC predictions are one ttbar generator plus W+jets, Z+jets, single-top and diboson, each added exactly once. The three generator alternatives are never summed.
- MC/MC plots are ttbar-only, with Powheg+Pythia as the reference; ratios are Herwig/Pythia and Sherpa/Pythia.
- Data/MC legends use the short generator labels; the annotation states that the four common backgrounds are added once. MC curves are physical-bin steps and data are points at physical bin centres. Ratio markers are larger, generator-specific, and use display-only within-bin offsets for continuous variables; unshifted centres and edges remain in the CSVs.
- All displayed bins are exact combinations of original ROOT bins. Tables record native source-axis and final display edges. Values are raw per-displayed-bin yields or unit-area fractions, never bin-width densities.
- Unit-area shape MC/MC lower panels show the fractional generator difference in percent, `(alternative/Powheg+Pythia - 1)`, with Powheg+Pythia represented by the zero reference line. This is a generator-shape diagnostic, not a data constraint.
- The bLep CvsLight category convention is valid status 0 with low `< 0.90` and high `>= 0.90`; status 1–5 and valid-score underflow are invalid. Score overflow is retained in high following the maintained Postprocess convention and is separately reported.
- Truth SFs are alternative/nominal tagged-efficiency ratios with the same truth flavour, PCBT interval, pT bin, probe and score category in numerator and denominator. They are generator-truth diagnostics, not fitted data SFs.

## Known limitation

The current electron and muon MET control histograms have zero regular-bin yield and all recorded yield in overflow in every checked source. They are listed in `validation/histogram_quality.csv` and `validation/skipped_plots.csv`, not folded into a visible bin or relabelled as a recovered spectrum. The checked FastFrames definition uses `met_met_NOSYS` with a 0–500 GeV axis; an upstream unit mismatch remains to be corrected and reprocessed before presenting MET.

The direct ttbar truth-parent result uses the verified 16_9 merged parents. The maintained historical ttbar Fit settings still point to the 5_9 production, so their inclusive truth reference is not treated as a same-source closure. The Zll conditional truth-SF output is preserved as a separately labelled topology.

The curated closure-priority index is `key_observables.md`; the native/display axis audit is `validation/key_observable_binning_audit.md`; and `validation/closure_observable_mapping.csv` records the nominal/alternative ordering used by the Sherpa and Powheg alt-MC settings. The live ttbar template-level comparison remains unavailable for the documented workspace-memory/D1c-parent reasons, so the reconstructed-shape figures are supporting diagnostics rather than matched closure templates.

See `manifest.json` for exact provenance and `validation/validation_summary.md` for closure and skipped-input details.
The checked input files, sizes and modification times are listed in `validation/input_inventory.csv`; the exact sparse truth-parent contracts are listed in `validation/truth_parent_inventory.csv`.
""",
        encoding="utf-8",
    )


def _write_manifest(
    output: Path,
    skipped: list[dict[str, Any]],
    summaries: list[dict[str, Any]],
    started: str,
    *,
    manifest_output_root: Path = OUTPUT_ROOT,
) -> None:
    git = _git_info()
    files = sorted(str(path.relative_to(output)) for path in output.rglob("*") if path.is_file() and path.name != "manifest.json")
    truth_files = []
    for topology in cvslight_truth_sf.build_topologies(ROOTDIR, REPO_ROOT):
        truth_files.extend([
            {"topology": topology.name, "role": "nominal", "label": topology.nominal_label, "path": str(topology.nominal_path)},
            {"topology": topology.name, "role": "alternative", "label": topology.alternative_label, "path": str(topology.alternative_path)},
        ])
    manifest = {
        "diagnostic_started_utc": started,
        "diagnostic_finished_utc": datetime.now(timezone.utc).isoformat(),
        "git": git,
        "script": str(Path(__file__).resolve()),
        "supporting_code": [str((REPO_ROOT / "Postprocess/diagnostics/generator_comparison.py").resolve()), str((REPO_ROOT / "Postprocess/diagnostics/cvslight_truth_sf.py").resolve())],
        "configuration_paths": [
            str((REPO_ROOT / "FastFramesConfig/TtbarSingleLeptonCalibration.yml").resolve()),
            str((REPO_ROOT / "Fit/20-9-Presentation/settings/alt_mc/ttbar_base.ini").resolve()),
            str((REPO_ROOT / "Fit/20-9-Presentation/settings/alt_mc/ttbar_optimal.ini").resolve()),
            str((REPO_ROOT / "Fit/20-9-Presentation/settings/alt_mc/ttbar_optimal_sherpa.ini").resolve()),
            str((REPO_ROOT / "Fit/20-9-Presentation/settings/alt_mc/zll_direct_cvslight_only.ini").resolve()),
        ],
        "input_root_directory": str(ROOTDIR),
        "input_files": [{"label": label, "kind": SOURCE_KIND[label], "path": str(path)} for label, path in ALL_SOURCES],
        "truth_sf_input_files": truth_files,
        "observables": [{"group": spec.group, "stem": spec.stem, "histogram_path": spec.histogram_path, "title": spec.title, "xlabel": spec.xlabel, "display_edges": list(spec.target_edges), "observable_type": spec.observable_type, "representation": spec.representation, "selection": spec.selection} for spec in PLOTS],
        "generator_labels": [label for label, _path in GENERATORS],
        "generator_reference": "Powheg+Pythia",
        "background_composition": [label for label, _path in BACKGROUNDS],
        "normalisation_conventions": {"absolute_data_mc": "one generator plus the four common backgrounds; no generator rescaling", "unit_area_data_mc": "rebin, add all backgrounds, then normalise the complete prediction; data normalised independently", "absolute_mc_mc": "ttbar-only original weighted yields", "unit_area_mc_mc": "each ttbar generator normalised independently over the same displayed range", "unit_area_uncertainty": "shared-total covariance for each weighted histogram", "ratio_directions": {"data_mc": "data/prediction", "mc_mc": "alternative/Powheg+Pythia"}, "unit_area_mc_mc_display": "100*(alternative/Powheg+Pythia - 1) with Powheg+Pythia at zero"},
        "closure_studies": [{key: (str(value) if isinstance(value, Path) else value) for key, value in study.items()} for study in CLOSURE_STUDIES],
        "audit_files": {"key_observable_binning": "validation/key_observable_binning_audit.csv", "closure_mapping": "validation/closure_observable_mapping.csv", "closure_templates": "validation/closure_template_inventory.csv", "curated_index": "key_observables.csv"},
        "truth_sf_studies": summaries,
        "skipped_plots": skipped,
        "output_root": str(manifest_output_root),
        "output_files": files,
        "caveats": ["Electron and muon MET regular bins are empty with all yield in overflow in every checked Run-3 source; no MET figure is claimed.", "The truth-SF low/high difference uncertainty treats disjoint score-category SF estimates as independent; the shared inclusive reference is reported separately.", "Truth-SF canonical inclusive-reference cross-check status is recorded per row; an unavailable cross-check does not replace the direct joint-parent result.", "The active maintained ttbar Fit settings point to the 5_9 production, so the direct ttbar 16_9 truth-parent inclusive SF is not compared numerically to that different production."],
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8")


def _write_validation_summary(output: Path, quality_rows: list[dict[str, Any]], skipped: list[dict[str, Any]], closure_rows: list[dict[str, Any]]) -> None:
    usable = sum(row["status"] == "usable" for row in quality_rows)
    unavailable = len(quality_rows) - usable
    passed = sum(row.get("status") == "pass" for row in closure_rows)
    failed = sum(row.get("status") == "FAIL" for row in closure_rows)
    truth_closure_rows = []
    truth_unavailable = 0
    for path in (output / "tables" / "cvslight_truth_sf").glob("*/truth_sf_closure.csv"):
        with path.open(newline="") as stream:
            truth_closure_rows.extend(csv.DictReader(stream))
    for path in (output / "tables" / "cvslight_truth_sf").glob("*/truth_sf_points.csv"):
        with path.open(newline="") as stream:
            truth_unavailable += sum(
                row.get("status") == "unavailable"
                for row in csv.DictReader(stream)
            )
    truth_failed = sum(row.get("status") == "FAIL" for row in truth_closure_rows)
    (output / "validation" / "validation_summary.md").write_text(
        f"""# Validation summary

- Histogram-quality rows: {len(quality_rows)} ({usable} usable, {unavailable} unavailable).
- Skipped plot families: {len(skipped)}.
- Numerical closure rows: {len(closure_rows)} ({passed} pass, {failed} fail).
- Truth-parent closure rows: {len(truth_closure_rows)} ({len(truth_closure_rows) - truth_failed} pass, {truth_failed} fail).
- Truth-SF rows marked unavailable: {truth_unavailable} (the invalid-score tagged-efficiency cells have zero eligible/tagged denominators and are not assigned a value).
- Key-observable source-axis audit: `key_observable_binning_audit.csv` and `.md`.
- Closure mapping: `closure_observable_mapping.csv`; matched ttbar template inventory: `closure_template_inventory.csv`.

The two MET families are intentionally unavailable because the checked regular bins are empty and the source yield is in overflow. Exact rebinning checks preserve regular-bin Sumw and Sumw2, including native/display edge records. Complete prediction checks verify one signal plus the four named common backgrounds. CvsLight category checks use the joint bLep score/status parent and verify low + high + invalid closure.

The data/MC ratios are data/prediction. The absolute MC/MC ratios are alternative/Powheg+Pythia; the unit-area MC/MC panels display 100*(alternative/Powheg+Pythia - 1) with a zero reference. Ratio y-ranges include every finite point and its displayed statistical error; undefined denominator bins are masked.

A plot is only listed as generated when both PNG and PDF files were written. Numerical details and source provenance are in the sibling CSV tables and `manifest.json`.
""",
        encoding="utf-8",
    )


def _validate_staged_output(output: Path) -> None:
    manifest_path = output / "manifest.json"
    if not manifest_path.is_file():
        raise RuntimeError(f"Staged diagnostic output has no manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    listed = manifest.get("output_files", [])
    missing = [relative for relative in listed if not (output / relative).is_file()]
    if missing:
        raise RuntimeError("Staged manifest lists missing files: " + ", ".join(missing[:10]))
    figures = list((output / "figures").rglob("*.png"))
    missing_pairs = [str(path.relative_to(output)) for path in figures if not path.with_suffix(".pdf").is_file()]
    if missing_pairs:
        raise RuntimeError("Staged figures without PDF counterparts: " + ", ".join(missing_pairs[:10]))
    reverse_missing = [str(path.relative_to(output)) for path in (output / "figures").rglob("*.pdf") if not path.with_suffix(".png").is_file()]
    if reverse_missing:
        raise RuntimeError("Staged figures without PNG counterparts: " + ", ".join(reverse_missing[:10]))


def _publish_staged_output(staging: Path) -> None:
    parent = OUTPUT_ROOT.parent
    backup = parent / f".generator_and_cvslight_previous_{os.getpid()}"
    if backup.exists():
        raise RuntimeError(f"Refusing to overwrite an existing diagnostic backup: {backup}")
    moved_old = False
    try:
        if OUTPUT_ROOT.exists():
            os.replace(OUTPUT_ROOT, backup)
            moved_old = True
        os.replace(staging, OUTPUT_ROOT)
        _validate_staged_output(OUTPUT_ROOT)
    except Exception:
        if OUTPUT_ROOT.exists():
            shutil.rmtree(OUTPUT_ROOT)
        if moved_old and backup.exists():
            os.replace(backup, OUTPUT_ROOT)
        raise
    if backup.exists():
        # This is the previous contents of the explicitly owned canonical
        # subtree, not an arbitrary presentation or repository directory.
        shutil.rmtree(backup)


def main() -> None:
    started = datetime.now(timezone.utc).isoformat()
    staging = Path(tempfile.mkdtemp(prefix=".generator_and_cvslight_staging_", dir=str(OUTPUT_ROOT.parent)))
    try:
        output = staging
        output.mkdir(parents=True, exist_ok=True)
        (output / "validation").mkdir(parents=True, exist_ok=True)
        _write_readme(output)
        _write_input_inventory(output)
        _write_truth_parent_inventory(output)

        quality_rows: list[dict[str, Any]] = []
        closure_rows: list[dict[str, Any]] = []
        skipped: list[dict[str, Any]] = []

        with ExitStack() as stack:
            sources = _open_sources(stack)
            for spec in PLOTS:
                arrays = _validate_and_read(sources, spec, quality_rows, closure_rows)
                if arrays is None:
                    reasons = [row["status"] for row in quality_rows if row["group"] == spec.group and row["variable"] == spec.stem and row["status"] != "usable"]
                    skipped.append({"group": spec.group, "variable": spec.stem, "histogram_path": spec.histogram_path, "reason": "; ".join(sorted(set(reasons))), "status": "unavailable"})
                    continue
                try:
                    _write_data_mc(spec, arrays, output, closure_rows)
                    _write_mc_mc(spec, arrays, output, closure_rows)
                except ValueError as exc:
                    if "unit-area" not in str(exc):
                        raise
                    skipped.append({"group": spec.group, "variable": spec.stem, "histogram_path": spec.histogram_path, "reason": str(exc), "status": "unit_area_unavailable"})
                if spec.group == "blep" and spec.stem == "cvslight":
                    _write_composition(spec, arrays, output)
            _write_observable_binning_audit(output, sources)
            category_rows = _blep_category_rows(output, sources, closure_rows)

        _write_closure_mapping(output)
        _write_key_observables(output)
        _write_cvslight_summary(output, category_rows)
        _write_csv(output / "validation" / "histogram_quality.csv", quality_rows)
        _write_csv(output / "validation" / "skipped_plots.csv", skipped or [{"status": "none", "reason": "No plot families skipped"}])
        _write_csv(output / "validation" / "numerical_closure.csv", closure_rows)
        truth_summaries = _run_truth_sf(output)
        _write_validation_summary(output, quality_rows, skipped, closure_rows)
        _write_manifest(output, skipped, truth_summaries, started, manifest_output_root=OUTPUT_ROOT)
        _validate_staged_output(output)
        _publish_staged_output(output)
        print(f"Generated canonical diagnostics in {OUTPUT_ROOT}")
        print(f"Valid histogram rows: {sum(row['status'] == 'usable' for row in quality_rows)}/{len(quality_rows)}")
        print(f"Skipped plot families: {len(skipped)}")
        print(f"Truth-SF topologies: {', '.join(summary['topology'] for summary in truth_summaries)}")
    finally:
        if staging.exists():
            shutil.rmtree(staging)


if __name__ == "__main__":
    main()
