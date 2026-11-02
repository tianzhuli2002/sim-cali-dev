#!/usr/bin/env python3
"""Measure the bLep transitions supported by the produced ROOT stage parents.

Run from Fit/ after sourcing setup.sh. The available ROOTs contain the parent
unique-match reco-pT distribution and pretag/selected origin sparse histograms.
They do not contain the configured truth-pT/eta joint histogram or event
ntuples, so truth-pT population, fiducial acceptance, and pT-dependent
reconstruction/unique-match efficiency cannot be measured here.
"""

from __future__ import annotations

from array import array
import csv
import math
from pathlib import Path

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
INPUT_DIR = Path("/data/leet/FFTutorial/ttbar_blep_stage_2026_10_17")
OUTPUT_STAGE = RESULTS / "TTBAR_BLEP_STAGE_TRANSFER_AVAILABLE.csv"
OUTPUT_SCREEN = RESULTS / "TTBAR_BLEP_PHYSICAL_CANDIDATE_SCREEN_AVAILABLE.csv"
PT_BINS = ((20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0))
PT_LABELS = tuple(f"{low:g}-{high:g}" for low, high in PT_BINS)
ORIGINS = {
    0: "correct_leptonic_top_b",
    1: "hadronic_top_b",
    2: "W_daughter",
    3: "additional_b",
    4: "additional_c",
    5: "unmatched_or_radiation",
    6: "ambiguous",
}
FIT_FLAVOURS = {
    -1: "unavailable_or_other",
    0: "light",
    1: "charm",
    2: "bottom",
}
SOURCES = {
    "PythiaSL": INPUT_DIR / "ttbar_blep_stage_PythiaSL.root",
    "HerwigSL": INPUT_DIR / "ttbar_blep_stage_HerwigSL.root",
    "SherpaSL": INPUT_DIR / "ttbar_blep_stage_SherpaSL.root",
}
PARENT_1D = "NOSYS/TtbarSemileptonicTruthStageParent/parent_mc_event_TtbarSemileptonicTruthStageParent"
PARENT_MATCH = (
    "NOSYS/TtbarSemileptonicTruthStageParent/"
    "hist_nd_parent_mc_event_vs_leptonic_b_matched_jet_pt_TtbarSemileptonicTruthStageParent"
)
PARENT_MATCH_1D = "NOSYS/TtbarSemileptonicTruthStageParent/leptonic_b_matched_jet_pt_TtbarSemileptonicTruthStageParent"
REGION_STEMS = {
    "pretag": "NOSYS/ElectronCalibrationBlepPreTagOriginParent/",
    "selected": "NOSYS/ElectronCalibrationBlepSelectedOriginParent/",
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def get_object(root_file, path: str, class_name: str | None = None, dimensions: int | None = None):
    obj = root_file.Get(path)
    if not obj:
        raise RuntimeError(f"Missing required ROOT object: file={root_file.GetName()}, object={path}")
    if class_name and not obj.InheritsFrom(class_name):
        raise TypeError(
            f"Wrong ROOT class: file={root_file.GetName()}, object={path}, "
            f"expected={class_name}, actual={obj.ClassName()}"
        )
    if dimensions is not None and (not obj.InheritsFrom("THnBase") or obj.GetNdimensions() != dimensions):
        raise TypeError(
            f"Wrong sparse dimension: file={root_file.GetName()}, object={path}, "
            f"expected={dimensions}, actual={obj.GetNdimensions() if obj else 'missing'}"
        )
    return obj


def axis_signature(axis) -> tuple[float, ...]:
    return tuple(float(axis.GetBinLowEdge(i)) for i in range(1, axis.GetNbins() + 2))


def require_analysis_edges(axis, path: Path, axis_name: str) -> None:
    edges = {round(value, 8) for value in axis_signature(axis)}
    missing = [edge for pair in PT_BINS for edge in pair if round(edge, 8) not in edges]
    if missing:
        raise RuntimeError(f"Missing exact pT edges in {path}, axis={axis_name}: {missing}")


def pt_bin(axis, coordinate: int) -> int | None:
    low = float(axis.GetBinLowEdge(coordinate))
    high = float(axis.GetBinUpEdge(coordinate))
    for index, (wanted_low, wanted_high) in enumerate(PT_BINS):
        if low >= wanted_low - 1.0e-8 and high <= wanted_high + 1.0e-8:
            return index
    return None


def reco_pt_label(axis, coordinate: int) -> str | None:
    low = float(axis.GetBinLowEdge(coordinate))
    high = float(axis.GetBinUpEdge(coordinate))
    if low >= 0.0 and high <= 20.0:
        return "0-20"
    index = pt_bin(axis, coordinate)
    return PT_LABELS[index] if index is not None else None


def is_unique_reco_match(axis, coordinate: int) -> bool:
    return float(axis.GetBinLowEdge(coordinate)) >= 0.0


def add(table: dict, key, sumw: float, sumw2: float) -> None:
    value = table.setdefault(key, [0.0, 0.0])
    value[0] += sumw
    value[1] += sumw2


def sparse_rows(hist, path: Path, key: str):
    coordinates = array("i", [0] * hist.GetNdimensions())
    for linear in range(int(hist.GetNbins())):
        sumw = float(hist.GetBinContent(linear, coordinates))
        sumw2 = float(hist.GetBinError2(linear))
        if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
            raise RuntimeError(
                f"Invalid sparse bin: file={path}, object={key}, bin={linear}, "
                f"sumw={sumw}, sumw2={sumw2}"
            )
        if sumw != 0.0 or sumw2 != 0.0:
            yield tuple(int(value) for value in coordinates), sumw, sumw2


def hist_total(hist, path: Path, key: str) -> list[float]:
    sumw = math.fsum(float(hist.GetBinContent(i)) for i in range(0, hist.GetNbinsX() + 2))
    sumw2 = math.fsum(float(hist.GetBinError(i)) ** 2 for i in range(0, hist.GetNbinsX() + 2))
    if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
        raise RuntimeError(f"Invalid TH1 total: file={path}, object={key}, sumw={sumw}, sumw2={sumw2}")
    return [sumw, sumw2]


def close_pair(a: list[float], b: list[float], context: str) -> None:
    for label, x, y in (("SumW", a[0], b[0]), ("Sumw2", a[1], b[1])):
        if not math.isclose(x, y, rel_tol=1.0e-9, abs_tol=1.0e-5):
            raise RuntimeError(f"{label} does not close for {context}: {x} versus {y}")


def subset_efficiency(num: list[float], den: list[float], context: str) -> tuple[float | str, float | str]:
    if den[0] <= 0.0:
        return "", ""
    tolerance = 1.0e-8 * max(1.0, abs(den[0]), abs(num[0]))
    if num[0] < -tolerance or num[0] > den[0] + tolerance:
        raise RuntimeError(f"Invalid subset yield for {context}: numerator={num[0]}, denominator={den[0]}")
    complement = den[0] - num[0]
    complement_var = den[1] - num[1]
    var_tol = 1.0e-8 * max(1.0, abs(den[1]), abs(num[1]))
    if complement_var < -var_tol:
        raise RuntimeError(
            f"Invalid subset Sumw2 for {context}: numerator={num[1]}, denominator={den[1]}"
        )
    complement_var = max(0.0, complement_var)
    efficiency = num[0] / den[0]
    error = math.sqrt(max(0.0, complement**2 * num[1] + num[0]**2 * complement_var)) / den[0]**2
    return efficiency, error


def ratio_of_efficiencies(value: float | str, error: float | str,
                          reference: float | str, reference_error: float | str):
    if value == "" or reference == "" or float(value) <= 0.0 or float(reference) <= 0.0:
        return "", ""
    result = float(value) / float(reference)
    uncertainty = result * math.sqrt(
        (float(error) / float(value)) ** 2 + (float(reference_error) / float(reference)) ** 2
    )
    return result, uncertainty


def read_region_sparse(root_file, source_path: Path, region: str):
    directory = REGION_STEMS[region]
    suffix = "ElectronCalibrationBlepPreTagOriginParent" if region == "pretag" else "ElectronCalibrationBlepSelectedOriginParent"
    key = directory + f"hist_nd_leptonic_b_matched_jet_pt_vs_blep_candidate_pt_vs_blep_top_origin_vs_blep_top_origin_reason_vs_blep_fit_flavour_{suffix}"
    hist = get_object(root_file, key, class_name="THnBase", dimensions=5)
    require_analysis_edges(hist.GetAxis(0), source_path, f"{region} matched jet pT")
    require_analysis_edges(hist.GetAxis(1), source_path, f"{region} bLep candidate pT")
    require(hist.GetAxis(2).GetNbins() == 7, f"Unexpected top-origin axis in {source_path}:{key}")
    require(hist.GetAxis(4).GetNbins() == 4, f"Unexpected bLep fit-flavour axis in {source_path}:{key}")
    total = [0.0, 0.0]
    matched_pt = {}
    correct_pt = {}
    origin_pt = {}
    selected_flavour_candidate_pt = {}
    candidate_flavour_total = {}
    candidate_pt_total = {}
    for coords, sumw, sumw2 in sparse_rows(hist, source_path, key):
        total[0] += sumw
        total[1] += sumw2
        match_label = reco_pt_label(hist.GetAxis(0), coords[0])
        if match_label is not None and is_unique_reco_match(hist.GetAxis(0), coords[0]):
            add(matched_pt, match_label, sumw, sumw2)
            origin = int(round(hist.GetAxis(2).GetBinCenter(coords[2])))
            add(origin_pt, (match_label, origin), sumw, sumw2)
            if origin == 0:
                add(correct_pt, match_label, sumw, sumw2)
        candidate_label = reco_pt_label(hist.GetAxis(1), coords[1])
        if candidate_label is not None:
            add(candidate_pt_total, candidate_label, sumw, sumw2)
            flavour = int(round(hist.GetAxis(4).GetBinCenter(coords[4])))
            if flavour not in FIT_FLAVOURS:
                raise RuntimeError(
                    f"Unexpected fit-flavour code {flavour}: file={source_path}, object={key}"
                )
            add(selected_flavour_candidate_pt, (candidate_label, flavour), sumw, sumw2)
            add(candidate_flavour_total, candidate_label, sumw, sumw2)
        if match_label is not None and is_unique_reco_match(hist.GetAxis(0), coords[0]):
            origin = int(round(hist.GetAxis(2).GetBinCenter(coords[2])))
            if origin not in ORIGINS:
                raise RuntimeError(
                    f"Unexpected top-origin code {origin}: file={source_path}, object={key}"
                )
    for label, candidate_total in candidate_pt_total.items():
        close_pair(
            candidate_total,
            candidate_flavour_total.get(label, [0.0, 0.0]),
            f"{source_path}:{key} candidate fit-flavour closure at {label}",
        )
    for label, matched_total in matched_pt.items():
        origin_total = [0.0, 0.0]
        for origin in ORIGINS:
            category = origin_pt.get((label, origin), [0.0, 0.0])
            origin_total[0] += category[0]
            origin_total[1] += category[1]
        close_pair(
            matched_total,
            origin_total,
            f"{source_path}:{key} top-origin closure at matched pT {label}",
        )
    hist.Delete()
    one_d_names = (
        "leptonic_b_matched_jet_pt", "blep_candidate_pt", "blep_top_origin",
        "blep_top_origin_reason", "blep_fit_flavour",
    )
    for name in one_d_names:
        hist_key = directory + f"{name}_{suffix}"
        one_d = get_object(root_file, hist_key, class_name="TH1")
        close_pair(total, hist_total(one_d, source_path, hist_key), f"{source_path}:{hist_key} vs {key}")
        one_d.Delete()
    return {
        "total": total, "matched_pt": matched_pt, "correct_pt": correct_pt,
        "origin_pt": origin_pt, "selected_flavour_candidate_pt": selected_flavour_candidate_pt,
        "candidate_pt_total": candidate_pt_total,
    }


def read_source(source: str, path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"Required truth-stage ROOT input is missing: {path}")
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Could not open truth-stage ROOT input: {path}")
    try:
        parent_1d = get_object(root_file, PARENT_1D, class_name="TH1")
        parent_total = hist_total(parent_1d, path, PARENT_1D)
        parent_match_hist = get_object(root_file, PARENT_MATCH, class_name="THnBase", dimensions=2)
        require_analysis_edges(parent_match_hist.GetAxis(1), path, "parent uniquely matched reco-jet pT")

        parent_match_total = [0.0, 0.0]
        parent_unique_total = [0.0, 0.0]
        parent_unique_reco_pt = {}
        parent_unmatched_total = [0.0, 0.0]
        for coords, sumw, sumw2 in sparse_rows(parent_match_hist, path, PARENT_MATCH):
            parent_match_total[0] += sumw
            parent_match_total[1] += sumw2
            axis = parent_match_hist.GetAxis(1)
            if is_unique_reco_match(axis, coords[1]):
                parent_unique_total[0] += sumw
                parent_unique_total[1] += sumw2
                label = reco_pt_label(axis, coords[1])
                if label is not None:
                    add(parent_unique_reco_pt, label, sumw, sumw2)
            else:
                parent_unmatched_total[0] += sumw
                parent_unmatched_total[1] += sumw2
        close_pair(parent_total, parent_match_total, f"parent counter versus parent match sparse {source}")

        parent_match_1d = get_object(root_file, PARENT_MATCH_1D, class_name="TH1")
        close_pair(parent_total, hist_total(parent_match_1d, path, PARENT_MATCH_1D),
                   f"parent counter versus parent matched-pT TH1 {source}")
        close_pair(parent_total, [parent_unique_total[0] + parent_unmatched_total[0],
                                  parent_unique_total[1] + parent_unmatched_total[1]],
                   f"unique-match plus unmatched parent closure {source}")

        pretag = read_region_sparse(root_file, path, "pretag")
        selected = read_region_sparse(root_file, path, "selected")
        return {
            "source": source,
            "path": path,
            "parent_total": parent_total,
            "parent_unique_total": parent_unique_total,
            "parent_unmatched_total": parent_unmatched_total,
            "parent_unique_reco_pt": parent_unique_reco_pt,
            "pretag": pretag,
            "selected": selected,
        }
    finally:
        root_file.Close()


def value(table: dict, key) -> list[float]:
    return table.get(key, [0.0, 0.0])


def row(source: str, stage: str, pT_definition: str, pT_label: str,
        num: list[float], den: list[float], *, denominator_stage: str,
        note: str = "") -> dict:
    eff, err = subset_efficiency(num, den, f"{source}/{stage}/{pT_label}")
    return {
        "source": source,
        "stage": stage,
        "pT_definition": pT_definition,
        "pT_bin_GeV": pT_label,
        "numerator_sumw": num[0],
        "numerator_sumw2": num[1],
        "denominator_sumw": den[0],
        "denominator_sumw2": den[1],
        "conditional_efficiency": eff,
        "conditional_efficiency_error": err,
        "denominator_stage": denominator_stage,
        "stage_semantics": note,
    }


def build_stage_rows(data: dict[str, dict]) -> list[dict]:
    rows = []
    for source, summary in data.items():
        rows.append(row(
            source, "parent_population", "sample weighted MC parent", "ALL",
            summary["parent_total"], summary["parent_total"],
            denominator_stage="all parent events",
            note="SumW is the sample population; conditional efficiency is 1 by definition.",
        ))
        rows.append(row(
            source, "unique_reco_match_inclusive", "no pT subdivision", "ALL",
            summary["parent_unique_total"], summary["parent_total"],
            denominator_stage="all parent events",
            note="Unique-match indicator is the retained leptonic-top-b match index >= 0. The produced parent lacks the truth-pT/eta joint histogram, so this rate cannot be split by truth pT.",
        ))
        rows.append(row(
            source, "no_unique_reco_match_inclusive", "no pT subdivision", "ALL",
            summary["parent_unmatched_total"], summary["parent_total"],
            denominator_stage="all parent events",
            note="Complement of unique_reco_match_inclusive; matched-pT sentinel/negative bins are retained as unmatched.",
        ))
        for label in sorted(summary["parent_unique_reco_pt"], key=lambda x: float(x.split("-")[0])):
            parent_unique = value(summary["parent_unique_reco_pt"], label)
            pretag_match = value(summary["pretag"]["matched_pt"], label)
            pretag_correct = value(summary["pretag"]["correct_pt"], label)
            selected_match = value(summary["selected"]["matched_pt"], label)
            selected_correct = value(summary["selected"]["correct_pt"], label)
            rows.append(row(
                source, "parent_unique_match_reco_pt_population", "uniquely matched leptonic-b reco-jet pT", label,
                parent_unique, summary["parent_total"], denominator_stage="all parent events",
                note="Parent population after unique matching, binned in reconstructed pT; it is not a truth-pT efficiency.",
            ))
            rows.append(row(
                source, "pretag_event_selection", "uniquely matched leptonic-b reco-jet pT", label,
                pretag_match, parent_unique, denominator_stage="parent_unique_reco_match",
                note="Electron basic, transverse mass, MET, electron pT, HyPER; before hadronic-b tag requirement.",
            ))
            rows.append(row(
                source, "correct_bLep_assignment", "uniquely matched leptonic-b reco-jet pT", label,
                pretag_correct, pretag_match, denominator_stage="pretag_event_selection",
                note="Top-origin code 0 among pretag selected unique-match probes.",
            ))
            rows.append(row(
                source, "final_selected_probe", "uniquely matched leptonic-b reco-jet pT", label,
                selected_match, pretag_match, denominator_stage="pretag_event_selection",
                note="Adds Electron_pass_bhadtag_HyPER; numerator requires a unique leptonic-b match.",
            ))
            rows.append(row(
                source, "selected_correct_bLep_probe", "uniquely matched leptonic-b reco-jet pT", label,
                selected_correct, pretag_match, denominator_stage="pretag_event_selection",
                note="Final selected probe with top-origin code 0; total selected and correct assignment are separated.",
            ))
        for label in sorted(summary["selected"]["candidate_pt_total"], key=lambda x: float(x.split("-")[0])):
            den = value(summary["selected"]["candidate_pt_total"], label)
            for code, flavour in FIT_FLAVOURS.items():
                num = value(summary["selected"]["selected_flavour_candidate_pt"], (label, code))
                rows.append(row(
                    source, "selected_probe_fit_flavour_fraction", "HyPER bLep candidate reco pT", label,
                    num, den, denominator_stage="final_selected_probe_all_flavours",
                    note=f"Candidate fit-flavour code {code} ({flavour}); this is selected-probe composition, not a parent rate.",
                ))
        for label in sorted(summary["selected"]["matched_pt"], key=lambda x: float(x.split("-")[0])):
            den = value(summary["selected"]["matched_pt"], label)
            for code, origin in ORIGINS.items():
                num = value(summary["selected"]["origin_pt"], (label, code))
                rows.append(row(
                    source, "selected_probe_top_origin_fraction", "uniquely matched leptonic-b reco-jet pT", label,
                    num, den, denominator_stage="final_selected_probe_unique_match",
                    note=f"Top-origin code {code} ({origin}); includes ambiguous and wrong-origin categories.",
                ))
    return rows


def build_candidate_screen(data: dict[str, dict]) -> list[dict]:
    comparisons = (("HerwigSL_over_PythiaSL", "HerwigSL"), ("SherpaSL_over_PythiaSL", "SherpaSL"))
    rows = []
    semantics = {
        "unique_reco_match_efficiency_inclusive": (
            "no pT subdivision",
            "Inclusive P(unique leptonic-top-b reco match); the available parent has no truth-pT coordinate.",
        ),
        "parent_unique_reco_population_per_parent": (
            "uniquely matched leptonic-b reco-jet pT",
            "Parent-normalized unique-match reco-pT population; it is post-match reconstructed pT, not truth pT.",
        ),
        "pretag_selection_given_unique_match": (
            "uniquely matched leptonic-b reco-jet pT",
            "P(pretag event selection | parent unique reco match) in reconstructed pT.",
        ),
        "correct_assignment_given_pretag_unique_match": (
            "uniquely matched leptonic-b reco-jet pT",
            "P(correct leptonic-top b origin | pretag selected unique-match probe).",
        ),
        "final_btag_selection_given_pretag_unique_match": (
            "uniquely matched leptonic-b reco-jet pT",
            "P(final selected probe | pretag selected unique-match probe); final selection adds the hadronic-b tag requirement.",
        ),
    }

    def record(comparison: str, name: str, pT_label: str, alt_pair, ref_pair) -> None:
        transfer, transfer_error = ratio_of_efficiencies(
            alt_pair[0], alt_pair[1], ref_pair[0], ref_pair[1]
        )
        if transfer == "":
            return
        pT_definition, stage_note = semantics[name]
        rows.append({
            "candidate_transition": name,
            "generator_comparison": comparison,
            "pT_definition": pT_definition,
            "pT_bin_GeV": pT_label,
            "alternative_efficiency_or_fraction": alt_pair[0],
            "alternative_stat_error": alt_pair[1],
            "Pythia_efficiency_or_fraction": ref_pair[0],
            "Pythia_stat_error": ref_pair[1],
            "transfer_over_Pythia": transfer,
            "transfer_error_independent_MC": transfer_error,
            "pull_from_unity": (
                (float(transfer) - 1.0) / float(transfer_error)
                if float(transfer_error) > 0.0 else ""
            ),
            "interpretation": stage_note + " Measured stage transfer only; no candidate likelihood parameter profiled or promoted.",
            "data_handle_status": "not tested; a reconstructed data handle is required before promotion",
        })

    for comparison, source in comparisons:
        reference = data["PythiaSL"]
        alternative = data[source]
        record(
            comparison,
            "unique_reco_match_efficiency_inclusive",
            "ALL",
            subset_efficiency(alternative["parent_unique_total"], alternative["parent_total"], f"{source}/unique-match/all"),
            subset_efficiency(reference["parent_unique_total"], reference["parent_total"], "Pythia/unique-match/all"),
        )
        reco_labels = sorted(
            set(alternative["parent_unique_reco_pt"]) | set(reference["parent_unique_reco_pt"]),
            key=lambda item: float(item.split("-")[0]),
        )
        for reco_label in reco_labels:
            record(
                comparison,
                "parent_unique_reco_population_per_parent",
                reco_label,
                subset_efficiency(value(alternative["parent_unique_reco_pt"], reco_label), alternative["parent_total"], f"{source}/parent-unique/{reco_label}"),
                subset_efficiency(value(reference["parent_unique_reco_pt"], reco_label), reference["parent_total"], f"Pythia/parent-unique/{reco_label}"),
            )
            alt_pretag = value(alternative["pretag"]["matched_pt"], reco_label)
            ref_pretag = value(reference["pretag"]["matched_pt"], reco_label)
            record(
                comparison,
                "pretag_selection_given_unique_match",
                reco_label,
                subset_efficiency(alt_pretag, value(alternative["parent_unique_reco_pt"], reco_label), f"{source}/pretag/{reco_label}"),
                subset_efficiency(ref_pretag, value(reference["parent_unique_reco_pt"], reco_label), f"Pythia/pretag/{reco_label}"),
            )
            record(
                comparison,
                "correct_assignment_given_pretag_unique_match",
                reco_label,
                subset_efficiency(value(alternative["pretag"]["correct_pt"], reco_label), alt_pretag, f"{source}/assign/{reco_label}"),
                subset_efficiency(value(reference["pretag"]["correct_pt"], reco_label), ref_pretag, f"Pythia/assign/{reco_label}"),
            )
            record(
                comparison,
                "final_btag_selection_given_pretag_unique_match",
                reco_label,
                subset_efficiency(value(alternative["selected"]["matched_pt"], reco_label), alt_pretag, f"{source}/selected/{reco_label}"),
                subset_efficiency(value(reference["selected"]["matched_pt"], reco_label), ref_pretag, f"Pythia/selected/{reco_label}"),
            )
    return rows

def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty bLep stage result: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    existing = [str(path) for path in (OUTPUT_STAGE, OUTPUT_SCREEN) if path.exists()]
    if existing:
        raise FileExistsError(f"Refusing to overwrite bLep stage results: {existing}")
    data = {source: read_source(source, path) for source, path in SOURCES.items()}
    stage_rows = build_stage_rows(data)
    screen_rows = build_candidate_screen(data)
    write_csv(OUTPUT_STAGE, stage_rows)
    write_csv(OUTPUT_SCREEN, screen_rows)
    print(
        f"Wrote {OUTPUT_STAGE} ({len(stage_rows)} rows) and {OUTPUT_SCREEN} ({len(screen_rows)} rows); "
        f"validated all parent/pretag/selected SumW and Sumw2 closures", flush=True
    )


if __name__ == "__main__":
    main()
