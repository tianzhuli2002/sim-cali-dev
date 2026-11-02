#!/usr/bin/env python3
"""Measure SumW/SumW2 support in exact Zll fit templates from local ROOT copies."""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
GENERATORS = {
    "Sherpa": "Zll_Z_jets_Sherpa_run3.root",
    "MadGraph": "Zll_Z_jets_MadGraph_run3.root",
    "Powheg": "Zll_Z_jets_Powheg_Pythia_run3.root",
}
STAGED_ROOT_FILES = (
    "Zll_VBS_run3.root",
    "Zll_WZ_run3.root",
    "Zll_W_jets_Sherpa_run3.root",
    "Zll_ZZ_run3.root",
    "Zll_Z_jets_MadGraph_run3.root",
    "Zll_Z_jets_Powheg_Pythia_run3.root",
    "Zll_Z_jets_Sherpa_run3.root",
    "Zll_single_top_run3.root",
    "Zll_ttbar_run3.root",
)
MASS_EDGES = (-1000.0, 0.0, 3000.0, 6000.0)


def parse_config(path: Path) -> tuple[dict[str, dict[str, str]], list[dict[str, str]]]:
    text = path.read_text(encoding="utf-8")
    regions: dict[str, dict[str, str]] = {}
    current_region: dict[str, str] | None = None
    samples: list[dict[str, str]] = []
    current_sample: dict[str, str] | None = None
    for line in text.splitlines():
        if line.startswith("Region: "):
            current_region = {"name": line.split(":", 1)[1].strip()}
            regions[current_region["name"]] = current_region
            current_sample = None
            continue
        if line.startswith("Sample: "):
            current_sample = {"name": line.split(":", 1)[1].strip()}
            samples.append(current_sample)
            current_region = None
            continue
        stripped = line.strip()
        if ":" not in stripped:
            continue
        key, value = (part.strip() for part in stripped.split(":", 1))
        if current_region is not None and key in ("Label", "Binning"):
            current_region[key] = value
        if current_sample is not None and key in ("HistoNames", "HistoFiles", "Regions", "Type"):
            current_sample[key] = value
    return regions, samples


def get_fit_cells(config_path: Path) -> tuple[list[dict[str, str]], tuple[float, ...]]:
    regions, samples = parse_config(config_path)
    fit_binning = None
    for name, region in regions.items():
        if not (name.startswith("Zll_SCORE_") or name.startswith("Zll_HIER3_")):
            continue
        if "Binning" not in region:
            raise RuntimeError(f"Missing Binning in active Zll region {name}")
        edges = tuple(float(value.strip()) for value in region["Binning"].split(","))
        if fit_binning is None:
            fit_binning = edges
        elif edges != fit_binning:
            raise RuntimeError(f"Incompatible Zll region binning: {name} uses {edges}, expected {fit_binning}")
    if fit_binning != MASS_EDGES:
        raise RuntimeError(f"Unexpected configured mSV fit edges: {fit_binning}")

    cells = []
    for sample in samples:
        name = sample["name"]
        match = re.fullmatch(r"Zll_(b|c|light)_jets_pass_pcbt(\d+)_(\d+)_(\d+)_(C_low_t0p90|C_high_t0p90)", name)
        hier = re.fullmatch(r"Zll_(b|c|light)_jets_pass_pcbt65_HIER3_(RAW_HIGH|RAW_LOW_C_HIGH|RAW_LOW_C_LOW)_(\d+)_(\d+)", name)
        if not match and not hier:
            continue
        if "HistoNames" not in sample or "HistoFiles" not in sample or "Regions" not in sample:
            raise RuntimeError(f"Incomplete fit sample block for {name}")
        hist_paths = [value.strip() for value in sample["HistoNames"].split(",")]
        if len(hist_paths) != 1:
            raise RuntimeError(f"Expected one HistoNames entry for {name}, found {hist_paths}")
        region_names = [value.strip() for value in sample["Regions"].split(",")]
        if len(region_names) != 1 or region_names[0] not in regions:
            raise RuntimeError(f"Unexpected fit region mapping for {name}: {region_names}")
        if match:
            flavour = {"b": "b", "c": "c", "light": "l"}[match.group(1)]
            parameter = match.group(2)
            low, high = int(match.group(3)), int(match.group(4))
            child = match.group(5)
            region_name = region_names[0]
            region_match = re.fullmatch(
                r"Zll_SCORE_(\d+)_(\d+)_(C_low_t0p90|C_high_t0p90)_(\d+)_(\d+)",
                region_name,
            )
            if not region_match:
                raise RuntimeError(f"Unexpected normal-WP region name: {region_name}")
            interval = f"{region_match.group(1)}-{region_match.group(2)}"
            if (int(region_match.group(4)), int(region_match.group(5))) != (low, high):
                raise RuntimeError(f"pT mismatch between sample and region: {name}, {region_name}")
            if region_match.group(3) != child:
                raise RuntimeError(f"CvsLight child mismatch between sample and region: {name}, {region_name}")
        else:
            flavour = {"b": "b", "c": "c", "light": "l"}[hier.group(1)]
            category = hier.group(2)
            low, high = int(hier.group(3)), int(hier.group(4))
            parameter = "65"
            interval = "65-0"
            child = category
            region_name = region_names[0]
            region_match = re.fullmatch(r"Zll_HIER3_(RAW_HIGH|RAW_LOW_C_HIGH|RAW_LOW_C_LOW)_(\d+)_(\d+)", region_name)
            if not region_match or region_match.group(1) != category:
                raise RuntimeError(f"Unexpected HIER3 region mapping: {name}, {region_name}")
            if (int(region_match.group(2)), int(region_match.group(3))) != (low, high):
                raise RuntimeError(f"pT mismatch between HIER3 sample and region: {name}, {region_name}")
        cells.append({
            "fit_sample": name,
            "fit_region": region_name,
            "pcbt_interval": interval,
            "pcbt_parameter": parameter,
            "pt_low_GeV": str(low),
            "pt_high_GeV": str(high),
            "child": child,
            "truth_flavour": flavour,
            "histogram_path": hist_paths[0],
            "configured_input_files": sample["HistoFiles"],
        })
    if not cells:
        raise RuntimeError(f"No supported Zll flavour-template samples found in {config_path}")
    return cells, fit_binning


def finite(value: float, context: str) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise RuntimeError(f"Non-finite ROOT histogram value in {context}: {value}")
    return value


def histogram_rows(hist: object, edges: tuple[float, ...], context: str) -> list[dict[str, str]]:
    if not hist or not hist.InheritsFrom("TH1") or int(hist.GetDimension()) != 1:
        raise TypeError(f"Wrong ROOT class/dimension for {context}")
    if int(hist.GetSumw2N()) <= 0:
        raise RuntimeError(f"Missing stored Sumw2 for {context}")
    axis = hist.GetXaxis()
    n_bins = int(hist.GetNbinsX())
    axis_edges = [float(axis.GetBinLowEdge(i)) for i in range(1, n_bins + 1)]
    axis_edges.append(float(axis.GetBinUpEdge(n_bins)))
    for edge in edges:
        if not any(math.isclose(edge, observed, rel_tol=0.0, abs_tol=1e-10) for observed in axis_edges):
            raise RuntimeError(f"Requested exact mSV edge {edge} absent for {context}: {axis_edges}")
    rows = []
    for low, high in zip(edges[:-1], edges[1:], strict=True):
        selected = []
        for index in range(1, n_bins + 1):
            bin_low = float(axis.GetBinLowEdge(index))
            bin_high = float(axis.GetBinUpEdge(index))
            if bin_low >= low - 1e-10 and bin_high <= high + 1e-10:
                selected.append(index)
        if not selected:
            raise RuntimeError(f"No source mSV bins map to fit bin [{low},{high}) for {context}")
        if not math.isclose(float(axis.GetBinLowEdge(selected[0])), low, abs_tol=1e-10):
            raise RuntimeError(f"mSV source bins do not start at fit edge {low} for {context}")
        if not math.isclose(float(axis.GetBinUpEdge(selected[-1])), high, abs_tol=1e-10):
            raise RuntimeError(f"mSV source bins do not end at fit edge {high} for {context}")
        sumw = math.fsum(finite(hist.GetBinContent(index), context) for index in selected)
        sumw2 = math.fsum(finite(hist.GetBinError(index), context) ** 2 for index in selected)
        rows.append({
            "fit_msv_low": f"{low:.17g}",
            "fit_msv_high": f"{high:.17g}",
            "fit_msv_bin_sumw": f"{sumw:.17g}",
            "fit_msv_bin_sumw2": f"{sumw2:.17g}",
            "fit_msv_bin_neff": f"{sumw * sumw / sumw2:.17g}" if sumw2 > 0 else "0",
            "source_msv_bin_count": str(len(selected)),
        })
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("staged_root", type=Path)
    parser.add_argument("results_root", type=Path)
    args = parser.parse_args()

    cells, edges = get_fit_cells(args.config)
    ROOT.gROOT.SetBatch(True)
    files = {}
    try:
        for filename in STAGED_ROOT_FILES:
            path = args.staged_root / filename
            root_file = ROOT.TFile.Open(str(path), "READ")
            if not root_file or root_file.IsZombie():
                raise RuntimeError(f"Cannot open exact staged ROOT input: {path}")
            files[filename.removesuffix(".root")] = root_file

        rows = []
        missing: list[str] = []
        for generator, primary_filename in GENERATORS.items():
            primary_label = primary_filename.removesuffix(".root")
            for cell in cells:
                configured = [value.strip() for value in cell["configured_input_files"].split(",")]
                signal_labels = [label for label in configured if label.startswith("Zll_Z_jets_")]
                if len(signal_labels) != 1:
                    raise RuntimeError(
                        f"Expected one alternative Z+jets input in {cell['fit_sample']}: {signal_labels}"
                    )
                input_labels = [primary_label if label in signal_labels else label for label in configured]
                if len(set(input_labels)) != len(input_labels):
                    raise RuntimeError(f"Repeated configured input file for {generator}/{cell['fit_sample']}")
                context = f"{generator} {cell['fit_region']} {cell['truth_flavour']}"
                source_hists = []
                for label in input_labels:
                    root_file = files.get(label)
                    if root_file is None:
                        raise RuntimeError(f"Configured HistoFiles label has no staged ROOT file: {label}")
                    hist = root_file.Get(cell["histogram_path"])
                    if not hist:
                        missing.append(f"{context} {label}: {cell['histogram_path']}")
                        break
                    source_hists.append((label, hist))
                if len(source_hists) != len(input_labels):
                    continue
                component_rows = [
                    (label, histogram_rows(hist, edges, f"{context} {label}"))
                    for label, hist in source_hists
                ]
                bin_rows = []
                for bin_index in range(len(edges) - 1):
                    sumw = math.fsum(float(rows[bin_index]["fit_msv_bin_sumw"]) for _, rows in component_rows)
                    sumw2 = math.fsum(float(rows[bin_index]["fit_msv_bin_sumw2"]) for _, rows in component_rows)
                    bin_rows.append({
                        "fit_msv_low": f"{edges[bin_index]:.17g}",
                        "fit_msv_high": f"{edges[bin_index + 1]:.17g}",
                        "fit_msv_bin_sumw": f"{sumw:.17g}",
                        "fit_msv_bin_sumw2": f"{sumw2:.17g}",
                        "fit_msv_bin_neff": f"{sumw * sumw / sumw2:.17g}" if sumw2 > 0 else "0",
                        "source_msv_bin_count": str(component_rows[0][1][bin_index]["source_msv_bin_count"]),
                    })
                total_sumw = math.fsum(float(row["fit_msv_bin_sumw"]) for row in bin_rows)
                total_sumw2 = math.fsum(float(row["fit_msv_bin_sumw2"]) for row in bin_rows)
                root_entries = math.fsum(finite(hist.GetEntries(), f"{context} {label}")
                                          for label, hist in source_hists)
                for bin_row in bin_rows:
                    rows.append({
                        "generator": generator,
                        "template_scope": "configured Zll flavour-template composite (alternative Z+jets + listed common backgrounds)",
                        **cell,
                        "n_raw": "",
                        "n_raw_status": "not retained; TH1::GetEntries is non-integral for representative weighted histograms",
                        "root_entries_metadata": f"{root_entries:.17g}",
                        "template_sumw_in_fit_range": f"{total_sumw:.17g}",
                        "template_sumw2_in_fit_range": f"{total_sumw2:.17g}",
                        "template_neff_in_fit_range": (
                            f"{total_sumw * total_sumw / total_sumw2:.17g}" if total_sumw2 > 0 else "0"
                        ),
                        **bin_row,
                        "negative_weight_status": "positive/negative event-weight split not retained in projected TH1; not inferred from signed bin contents",
                    })
        if missing:
            raise RuntimeError(
                f"Missing {len(missing)} fit-referenced histograms; first examples: {missing[:10]}"
            )
        output = args.results_root / "ZLL_EFFECTIVE_STATISTICS_FIT_COMPOSITE.csv"
        if output.exists():
            raise FileExistsError(f"Refusing to overwrite {output}")
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(
            f"Wrote {len(rows)} fit-bin rows from {len(cells)} configured flavour templates per generator; "
            f"mSV edges={edges}. Raw counts and signed-weight decomposition are not retained in these inputs."
        )
    finally:
        for root_file in files.values():
            root_file.Close()


if __name__ == "__main__":
    main()
