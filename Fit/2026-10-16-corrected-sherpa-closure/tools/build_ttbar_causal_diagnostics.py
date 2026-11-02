#!/usr/bin/env python3
"""Project the bLep and W-matching parent histograms used by the campaign.

Run from Fit/ after sourcing setup.sh. The W table uses the binned
MuonCalibrationReconstructionTruthParent, not event-level trees. The Sherpa
input is the retained corrected Sherpa-SL + fixed Pythia-DL hybrid parent;
this script does not claim that it is a pure Sherpa-SL projection.
"""

from __future__ import annotations

from array import array
import csv
import math
from pathlib import Path

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
ALL = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10/all")
PT_BINS = ((20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0))
PT_LABELS = tuple(f"{low:g}-{high:g}" for low, high in PT_BINS)
PAIR_CODES = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
RELEVANT_PAIRS = ("ll", "lc", "cl")
MATCH_LABELS = {-1: "unknown", 0: "0W", 1: "1W", 2: "2W"}
FLAVOUR_LABELS = {0: "light", 1: "charm", 2: "bottom"}

SOURCES = {
    "Pythia_full": {
        "path": ALL / "ttbar_nonallhad_run3.root",
        "process": "full Pythia non-allhad SL+DL; fit pseudo-data source",
    },
    "Herwig_full": {
        "path": ALL / "ttbar_nonallhad_Herwig_run3.root",
        "process": "full Herwig non-allhad SL+DL; process-compatible generator comparison",
    },
    "Corrected_SherpaSL_plus_PPy8DL": {
        "path": ALL / "ttbar_nonallhad_SherpaSL_PPy8DL_run3.root",
        "process": "corrected fit source composition: Sherpa SL + fixed Pythia DL",
    },
}

BLEP_AXES = (
    "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
    "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
    "probe_HyPER_m_lb", "jet_bLep_HyPER_fit_flavour",
)
W_AXES = (
    "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
    "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    "jet_W_HyPER_ordered_fit_flavour", "wprobe_W_daughter_match_count",
    "W_HyPER_mjj", "hyper_mult3",
)
BLEP_SELECTION = (
    "Electron_pass_basic && Electron_pass_transverseMass && Common_pass_met && "
    "Electron_pass_pt && Common_pass_hyper && Electron_pass_bhadtag && Common_isMC"
)
W_SELECTION = (
    "Muon_pass_basic && Muon_pass_transverseMass && Common_pass_met && Muon_pass_pt && "
    "Common_pass_hyper && Muon_pass_bleptag85 && Muon_pass_bhadtag77 && Common_isMC"
)


def parent_key(region: str, axes: tuple[str, ...]) -> str:
    return f"NOSYS/{region}/hist_nd_{'_vs_'.join(axes)}_{region}"


def open_parent(path: Path, region: str, axes: tuple[str, ...]):
    if not path.is_file():
        raise FileNotFoundError(f"Required ROOT input does not exist: {path}")
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Could not open ROOT input: {path}")
    key = parent_key(region, axes)
    hist = root_file.Get(key)
    if not hist or not hist.InheritsFrom("THnBase") or hist.GetNdimensions() != len(axes):
        root_file.Close()
        raise RuntimeError(
            f"Required parent is missing or has the wrong dimension: file={path}, "
            f"parent={key}, expected_dimensions={len(axes)}"
        )
    return root_file, hist, key


def pt_bin(axis, coordinate: int) -> int | None:
    low = float(axis.GetBinLowEdge(coordinate))
    high = float(axis.GetBinUpEdge(coordinate))
    for index, (wanted_low, wanted_high) in enumerate(PT_BINS):
        if low >= wanted_low - 1.0e-8 and high <= wanted_high + 1.0e-8:
            return index
    return None


def require_pt_edges(axis, path: Path, parent: str, axis_name: str) -> None:
    edges = {
        round(float(axis.GetBinLowEdge(index)), 8)
        for index in range(1, int(axis.GetNbins()) + 1)
    }
    edges.add(round(float(axis.GetBinUpEdge(int(axis.GetNbins()))), 8))
    missing = [edge for edge in sorted({value for pair in PT_BINS for value in pair})
               if round(edge, 8) not in edges]
    if missing:
        raise RuntimeError(
            f"Requested pT edges are unavailable: file={path}, parent={parent}, "
            f"axis={axis_name}, missing_edges={missing}"
        )


def add(table: dict, key, value: float, variance: float) -> None:
    total = table.setdefault(key, [0.0, 0.0])
    total[0] += value
    total[1] += variance


def check_bin(value: float, variance: float, path: Path, parent: str, linear: int) -> None:
    if not math.isfinite(value) or not math.isfinite(variance) or variance < 0:
        raise RuntimeError(
            f"Invalid sparse bin: file={path}, parent={parent}, bin={linear}, "
            f"sumw={value}, sumw2={variance}"
        )


def read_blep_source(path: Path):
    region = "ElectronCalibrationTruthParent"
    root_file, hist, key = open_parent(path, region, BLEP_AXES)
    by_flavour = {}
    totals = {}
    all_sumw = all_sumw2 = 0.0
    coords = array("i", [0] * len(BLEP_AXES))
    try:
        require_pt_edges(hist.GetAxis(1), path, key, BLEP_AXES[1])
        for linear in range(int(hist.GetNbins())):
            value = float(hist.GetBinContent(linear, coords))
            variance = float(hist.GetBinError2(linear))
            check_bin(value, variance, path, key, linear)
            if value == 0.0 and variance == 0.0:
                continue
            pbin = pt_bin(hist.GetAxis(1), coords[1])
            if pbin is None:
                continue
            flavour = int(round(hist.GetAxis(5).GetBinCenter(coords[5])))
            if flavour not in FLAVOUR_LABELS:
                raise RuntimeError(
                    f"Unknown bLep fit-flavour code: file={path}, parent={key}, "
                    f"bin={linear}, code={flavour}"
                )
            add(by_flavour, (pbin, flavour), value, variance)
            add(totals, pbin, value, variance)
            all_sumw += value
            all_sumw2 += variance
    finally:
        hist.Delete()
        root_file.Close()

    for pbin, total in totals.items():
        flavour_sumw = math.fsum(by_flavour.get((pbin, code), [0.0, 0.0])[0] for code in FLAVOUR_LABELS)
        flavour_sumw2 = math.fsum(by_flavour.get((pbin, code), [0.0, 0.0])[1] for code in FLAVOUR_LABELS)
        if not math.isclose(flavour_sumw, total[0], rel_tol=1.0e-10, abs_tol=1.0e-7):
            raise RuntimeError(f"bLep flavour content does not close in pT bin {PT_LABELS[pbin]}")
        if not math.isclose(flavour_sumw2, total[1], rel_tol=1.0e-10, abs_tol=1.0e-7):
            raise RuntimeError(f"bLep flavour Sumw2 does not close in pT bin {PT_LABELS[pbin]}")
    return by_flavour, totals, all_sumw, all_sumw2


def disjoint_fraction(value: float, variance: float, total: float, total_variance: float):
    if total <= 0.0:
        return "", ""
    complement = total - value
    complement_variance = total_variance - variance
    tolerance = 1.0e-9 * max(1.0, abs(total_variance), abs(variance))
    if complement_variance < -tolerance:
        raise RuntimeError(
            f"Negative complement Sumw2 in disjoint fraction: total={total_variance}, "
            f"selected={variance}"
        )
    complement_variance = max(0.0, complement_variance)
    fraction = value / total
    error = math.sqrt(
        max(0.0, complement * complement * variance + value * value * complement_variance)
    ) / (total * total)
    return fraction, error


def ratio(numerator: float, numerator_variance: float, denominator: float, denominator_variance: float):
    if numerator <= 0.0 or denominator <= 0.0:
        return "", ""
    value = numerator / denominator
    error = value * math.sqrt(
        numerator_variance / (numerator * numerator)
        + denominator_variance / (denominator * denominator)
    )
    return value, error


def build_blep_transfer(summaries: dict[str, tuple], output: Path) -> int:
    comparisons = (
        ("Pythia_full_over_Herwig_full", "Pythia_full", "Herwig_full", "independent generator samples"),
        (
            "Pythia_full_over_corrected_Sherpa_hybrid", "Pythia_full",
            "Corrected_SherpaSL_plus_PPy8DL", "shared Pythia-DL component not separated in this parent",
        ),
    )
    rows = []
    for comparison, numerator_source, denominator_source, error_scope in comparisons:
        n_cells, n_totals, _, _ = summaries[numerator_source]
        d_cells, d_totals, _, _ = summaries[denominator_source]
        for pbin in range(len(PT_BINS)):
            n_total = n_totals.get(pbin, [0.0, 0.0])
            d_total = d_totals.get(pbin, [0.0, 0.0])
            for flavour, label in FLAVOUR_LABELS.items():
                n = n_cells.get((pbin, flavour), [0.0, 0.0])
                d = d_cells.get((pbin, flavour), [0.0, 0.0])
                transfer, error = ratio(n[0], n[1], d[0], d[1])
                if denominator_source == "Corrected_SherpaSL_plus_PPy8DL":
                    error = ""
                n_fraction, n_fraction_error = disjoint_fraction(n[0], n[1], *n_total)
                d_fraction, d_fraction_error = disjoint_fraction(d[0], d[1], *d_total)
                rows.append({
                    "comparison": comparison,
                    "stage": "selected_bLep_candidate; true parent/assignment stages unavailable",
                    "selection": BLEP_SELECTION,
                    "pT_low": PT_BINS[pbin][0], "pT_high": PT_BINS[pbin][1],
                    "assigned_candidate_flavour": label,
                    "numerator_source": numerator_source,
                    "numerator_source_path": str(SOURCES[numerator_source]["path"]),
                    "numerator_sumw": n[0], "numerator_sumw2": n[1],
                    "numerator_flavour_fraction": n_fraction,
                    "numerator_flavour_fraction_error": n_fraction_error,
                    "denominator_source": denominator_source,
                    "denominator_sumw": d[0], "denominator_sumw2": d[1],
                    "denominator_flavour_fraction": d_fraction,
                    "denominator_flavour_fraction_error": d_fraction_error,
                    "Pythia_over_reference": transfer,
                    "ratio_error_independent_MC": error,
                    "denominator_source_path": str(SOURCES[denominator_source]["path"]),
                    "ratio_error_scope": error_scope,
                })
    write_csv(output, rows)
    return len(rows)


def mass_bin_label(axis, coordinate: int):
    if coordinate == 0:
        return "underflow", "", float(axis.GetBinUpEdge(coordinate))
    if coordinate == axis.GetNbins() + 1:
        return "overflow", float(axis.GetBinLowEdge(coordinate)), ""
    return (
        f"{axis.GetBinLowEdge(coordinate):g}-{axis.GetBinUpEdge(coordinate):g} MeV",
        float(axis.GetBinLowEdge(coordinate)), float(axis.GetBinUpEdge(coordinate)),
    )


def read_w_source(path: Path):
    region = "MuonCalibrationReconstructionTruthParent"
    root_file, hist, key = open_parent(path, region, W_AXES)
    totals = {}
    matches = {}
    pairs = {}
    ranks = {}
    masses = {}
    selected_sumw = selected_sumw2 = 0.0
    included_bins = 0
    coords = array("i", [0] * len(W_AXES))
    try:
        if hist.GetAxis(5).GetTitle() != "ll,lc,lb,cl,cc,cb,bl,bc,bb":
            raise RuntimeError(f"Unexpected ordered W-flavour axis title in {path}:{key}")
        require_pt_edges(hist.GetAxis(1), path, key, W_AXES[1])
        require_pt_edges(hist.GetAxis(2), path, key, W_AXES[2])
        for linear in range(int(hist.GetNbins())):
            value = float(hist.GetBinContent(linear, coords))
            variance = float(hist.GetBinError2(linear))
            check_bin(value, variance, path, key, linear)
            if value == 0.0 and variance == 0.0:
                continue
            pbin1 = pt_bin(hist.GetAxis(1), coords[1])
            pbin2 = pt_bin(hist.GetAxis(2), coords[2])
            if pbin1 is None or pbin2 is None:
                continue
            pair_code = int(round(hist.GetAxis(5).GetBinCenter(coords[5])))
            match = int(round(hist.GetAxis(6).GetBinCenter(coords[6])))
            rank1 = int(round(hist.GetAxis(3).GetBinCenter(coords[3])))
            rank2 = int(round(hist.GetAxis(4).GetBinCenter(coords[4])))
            if pair_code < 0 or pair_code >= len(PAIR_CODES) or match not in MATCH_LABELS:
                raise RuntimeError(
                    f"Unknown W pair/match code in file={path}, parent={key}, bin={linear}, "
                    f"pair={pair_code}, match={match}"
                )
            cell = (pbin1, pbin2)
            pair = PAIR_CODES[pair_code]
            base = (cell, match)
            pair_key = (cell, match, pair)
            add(totals, cell, value, variance)
            add(matches, base, value, variance)
            add(pairs, pair_key, value, variance)
            add(ranks, (*pair_key, rank1, rank2), value, variance)
            mass_label, mass_low, mass_high = mass_bin_label(hist.GetAxis(0), coords[0])
            add(masses, (*pair_key, mass_label, mass_low, mass_high), value, variance)
            selected_sumw += value
            selected_sumw2 += variance
            included_bins += 1
    finally:
        hist.Delete()
        root_file.Close()

    for (cell, match), match_total in matches.items():
        pair_sumw = math.fsum(pairs.get((cell, match, pair), [0.0, 0.0])[0] for pair in PAIR_CODES)
        pair_sumw2 = math.fsum(pairs.get((cell, match, pair), [0.0, 0.0])[1] for pair in PAIR_CODES)
        if not math.isclose(pair_sumw, match_total[0], rel_tol=1.0e-10, abs_tol=1.0e-7):
            raise RuntimeError(f"W pair content does not close for {path}, {cell}, match={match}")
        if not math.isclose(pair_sumw2, match_total[1], rel_tol=1.0e-10, abs_tol=1.0e-7):
            raise RuntimeError(f"W pair Sumw2 does not close for {path}, {cell}, match={match}")
    for cell, total in totals.items():
        match_sumw = math.fsum(matches.get((cell, match), [0.0, 0.0])[0] for match in MATCH_LABELS)
        match_sumw2 = math.fsum(matches.get((cell, match), [0.0, 0.0])[1] for match in MATCH_LABELS)
        if not math.isclose(match_sumw, total[0], rel_tol=1.0e-10, abs_tol=1.0e-7):
            raise RuntimeError(f"W match content does not close for {path}, cell={cell}")
        if not math.isclose(match_sumw2, total[1], rel_tol=1.0e-10, abs_tol=1.0e-7):
            raise RuntimeError(f"W match Sumw2 does not close for {path}, cell={cell}")

    return {
        "totals": totals, "matches": matches, "pairs": pairs,
        "ranks": ranks, "masses": masses,
        "selected_sumw": selected_sumw, "selected_sumw2": selected_sumw2,
        "included_sparse_bins": included_bins,
    }


def safe_fraction(num, num_variance, den, den_variance):
    if den <= 0.0:
        return "", ""
    return disjoint_fraction(num, num_variance, den, den_variance)


def build_w_matching(summaries: dict[str, dict], output: Path) -> int:
    comparisons = (
        ("Pythia_full_over_Herwig_full", "Pythia_full", "Herwig_full", "independent generator samples"),
        (
            "Pythia_full_over_corrected_Sherpa_hybrid", "Pythia_full",
            "Corrected_SherpaSL_plus_PPy8DL",
            "shared or mixed Pythia-DL component; ratio uncertainty not evaluated",
        ),
    )
    rows = []
    for comparison, numerator_source, denominator_source, error_scope in comparisons:
        numerator = summaries[numerator_source]
        denominator = summaries[denominator_source]
        cells = sorted(set(numerator["totals"]) | set(denominator["totals"]))
        for cell in cells:
            for match, match_label in MATCH_LABELS.items():
                n_match = numerator["matches"].get((cell, match), [0.0, 0.0])
                d_match = denominator["matches"].get((cell, match), [0.0, 0.0])
                n_cell = numerator["totals"].get(cell, [0.0, 0.0])
                d_cell = denominator["totals"].get(cell, [0.0, 0.0])
                n_pmatch, n_pmatch_err = safe_fraction(*n_match, *n_cell)
                d_pmatch, d_pmatch_err = safe_fraction(*d_match, *d_cell)
                pair_rows = [("ALL", n_match, d_match)]
                for pair in RELEVANT_PAIRS:
                    pair_rows.append((
                        pair,
                        numerator["pairs"].get((cell, match, pair), [0.0, 0.0]),
                        denominator["pairs"].get((cell, match, pair), [0.0, 0.0]),
                    ))
                for pair, n_yield, d_yield in pair_rows:
                    if pair == "ALL":
                        n_ppair = d_ppair = 1.0 if n_match[0] > 0.0 and d_match[0] > 0.0 else ""
                        n_ppair_err = d_ppair_err = 0.0 if n_ppair != "" else ""
                    else:
                        n_ppair, n_ppair_err = safe_fraction(*n_yield, *n_match)
                        d_ppair, d_ppair_err = safe_fraction(*d_yield, *d_match)
                    transfer, transfer_error = ratio(*n_yield, *d_yield)
                    if denominator_source == "Corrected_SherpaSL_plus_PPy8DL":
                        transfer_error = ""
                    rows.append({
                        "comparison": comparison,
                        "selection": W_SELECTION,
                        "w1_pT_bin": PT_LABELS[cell[0]], "w2_pT_bin": PT_LABELS[cell[1]],
                        "match_count": match, "match_category": match_label,
                        "pair_flavour": pair,
                        "numerator_source": numerator_source,
                        "numerator_source_path": str(SOURCES[numerator_source]["path"]),
                        "numerator_sumw": n_yield[0], "numerator_sumw2": n_yield[1],
                        "numerator_P_match_given_pt_cell": n_pmatch,
                        "numerator_P_match_error": n_pmatch_err,
                        "numerator_P_pair_given_match": n_ppair,
                        "numerator_P_pair_error": n_ppair_err,
                        "denominator_source": denominator_source,
                        "denominator_source_path": str(SOURCES[denominator_source]["path"]),
                        "denominator_sumw": d_yield[0], "denominator_sumw2": d_yield[1],
                        "denominator_P_match_given_pt_cell": d_pmatch,
                        "denominator_P_match_error": d_pmatch_err,
                        "denominator_P_pair_given_match": d_ppair,
                        "denominator_P_pair_error": d_ppair_err,
                        "Pythia_over_reference": transfer,
                        "ratio_error_independent_MC": transfer_error,
                        "ratio_error_scope": error_scope,
                    })
    write_csv(output, rows)
    return len(rows)


def build_conditional_shape(summaries: dict[str, dict], output: Path) -> int:
    rows = []
    for source, summary in summaries.items():
        for (cell, match, pair, rank1, rank2), content in summary["ranks"].items():
            if pair not in RELEVANT_PAIRS:
                continue
            denominator = summary["pairs"].get((cell, match, pair), [0.0, 0.0])
            fraction, fraction_error = safe_fraction(*content, *denominator)
            rows.append({
                "source": source, "process_semantics": SOURCES[source]["process"],
                "source_path": str(SOURCES[source]["path"]),
                "selection": W_SELECTION,
                "w1_pT_bin": PT_LABELS[cell[0]], "w2_pT_bin": PT_LABELS[cell[1]],
                "match_count": match, "match_category": MATCH_LABELS[match],
                "pair_flavour": pair, "observable": "joint_PCBT_rank",
                "state": f"W1_rank={rank1};W2_rank={rank2}",
                "state_low": "", "state_high": "",
                "sumw": content[0], "sumw2": content[1],
                "conditional_fraction": fraction, "conditional_fraction_error": fraction_error,
                "denominator_sumw": denominator[0], "denominator_sumw2": denominator[1],
            })
        for (cell, match, pair, label, low, high), content in summary["masses"].items():
            if pair not in RELEVANT_PAIRS:
                continue
            denominator = summary["pairs"].get((cell, match, pair), [0.0, 0.0])
            fraction, fraction_error = safe_fraction(*content, *denominator)
            rows.append({
                "source": source, "process_semantics": SOURCES[source]["process"],
                "source_path": str(SOURCES[source]["path"]),
                "selection": W_SELECTION,
                "w1_pT_bin": PT_LABELS[cell[0]], "w2_pT_bin": PT_LABELS[cell[1]],
                "match_count": match, "match_category": MATCH_LABELS[match],
                "pair_flavour": pair, "observable": "average_W_SV_mass",
                "state": label, "state_low": low, "state_high": high,
                "sumw": content[0], "sumw2": content[1],
                "conditional_fraction": fraction, "conditional_fraction_error": fraction_error,
                "denominator_sumw": denominator[0], "denominator_sumw2": denominator[1],
            })
    write_csv(output, rows)
    return len(rows)


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty physics result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    if not RESULTS.is_dir():
        raise FileNotFoundError(f"Campaign results directory does not exist: {RESULTS}")
    expected = (
        RESULTS / "TTBAR_BLEP_STAGE_TRANSFER.csv",
        RESULTS / "TTBAR_WPAIR_MATCHING_TRANSFER.csv",
        RESULTS / "TTBAR_WPROBE_CONDITIONAL_SHAPE.csv",
    )
    existing = [path for path in expected if path.exists()]
    if existing:
        raise FileExistsError(f"Refusing to overwrite existing result products: {existing}")

    blep = {}
    wpair = {}
    for source, metadata in SOURCES.items():
        path = Path(metadata["path"])
        print(f"Reading {source}: {path}", flush=True)
        blep[source] = read_blep_source(path)
        wpair[source] = read_w_source(path)
        print(
            f"  selected bLep sumw={blep[source][2]:.6g}; "
            f"W parent sumw={wpair[source]['selected_sumw']:.6g}; "
            f"included sparse bins={wpair[source]['included_sparse_bins']}",
            flush=True,
        )

    blep_rows = build_blep_transfer(blep, expected[0])
    matching_rows = build_w_matching(wpair, expected[1])
    shape_rows = build_conditional_shape(wpair, expected[2])
    print(
        f"Wrote {expected[0]} ({blep_rows} rows), {expected[1]} ({matching_rows} rows), "
        f"and {expected[2]} ({shape_rows} rows)"
    )


if __name__ == "__main__":
    main()
