#!/usr/bin/env python3
"""Summarise the event-linked bLep truth-to-selection chain in exact smoke ntuples.

The outputs are within-source efficiencies and their alternative/Pythia ratios.
The one-file smoke normalisation is not used as an absolute generator-rate
comparison.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = CAMPAIGN / "inputs" / "ttbar_blep_truth_stage_smoke_ntuple_sources.csv"
DEFAULT_OUTPUT = CAMPAIGN / "results" / "ttbar_truth_roles_smoke" / "TTBAR_BLEP_STAGE_TRANSFER_SMOKE.csv"
PT_EDGES = (20.0, 40.0, 60.0, 140.0, 400.0)
REQUIRED_BRANCHES = (
    "runNumber", "eventNumber", "mcChannelNumber", "weight_total_NOSYS",
    "weight_total_squared_NOSYS", "nJets_good_NOSYS",
    "parton_truth_lep_b_side_NOSYS", "parton_truth_lep_b_pt_NOSYS",
    "parton_truth_lep_b_eta_NOSYS", "parton_truth_lep_b_index_NOSYS",
    "parton_truth_lep_b_match_index_NOSYS",
    "parton_truth_match_counts_NOSYS", "bLep_indexHyPER_NOSYS",
    "jet_bLep_HyPER_Flavour_NOSYS", "jet_bLep_HyPER_fit_flavour_NOSYS",
    "jet_bLep_top_origin_NOSYS",
    "Electron_pass_basic_NOSYS", "Electron_pass_transverseMass_NOSYS",
    "Electron_pass_pt_NOSYS", "Electron_pass_bhadtag_HyPER_NOSYS",
    "Muon_pass_basic_NOSYS", "Muon_pass_transverseMass_NOSYS",
    "Muon_pass_pt_NOSYS", "Muon_pass_bhadtag_HyPER_NOSYS",
    "Common_pass_met_NOSYS", "Common_pass_hyper_NOSYS",
)
STAGES = (
    "parent",
    "truth_b_fiducial",
    "truth_b_reco_matched",
    "truth_b_unique_match",
    "correct_blep_assignment",
    "legacy_lep_b_index_direct_only",
    "legacy_lep_b_index_old_only",
    "legacy_lep_b_index_valid_disagreement",
    "selected_blep_probe",
    "selected_correct_blep_probe",
    "selected_probe_legacy_origin_false_positive",
    "selected_probe_legacy_origin_false_negative",
    "selected_probe_truth_l",
    "selected_probe_truth_c",
    "selected_probe_truth_b",
    "selected_probe_truth_other",
)
DENOMINATOR_STAGE = {
    "parent": "parent",
    "truth_b_fiducial": "parent",
    "truth_b_reco_matched": "truth_b_fiducial",
    "truth_b_unique_match": "truth_b_reco_matched",
    "correct_blep_assignment": "truth_b_unique_match",
    "legacy_lep_b_index_direct_only": "parent",
    "legacy_lep_b_index_old_only": "parent",
    "legacy_lep_b_index_valid_disagreement": "parent",
    # Probe selection is parallel to the assignment branch; it is not a subset
    # of correctly assigned events. The intersection is reported separately.
    "selected_blep_probe": "parent",
    "selected_correct_blep_probe": "correct_blep_assignment",
    "selected_probe_legacy_origin_false_positive": "selected_blep_probe",
    "selected_probe_legacy_origin_false_negative": "selected_blep_probe",
    "selected_probe_truth_l": "selected_blep_probe",
    "selected_probe_truth_c": "selected_blep_probe",
    "selected_probe_truth_b": "selected_blep_probe",
    "selected_probe_truth_other": "selected_blep_probe",
}


def read_manifest(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing exact bLep truth-stage smoke manifest: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    required = {"generator", "dsid", "campaign", "ntuple_root", "source_provenance"}
    if not rows or not required <= set(rows[0]):
        raise ValueError(f"{path} must contain columns {sorted(required)}")
    generators = set()
    for row in rows:
        row["generator"] = row["generator"].strip().lower()
        if row["generator"] not in {"pp8", "herwig", "sherpa"}:
            raise ValueError(f"unsupported generator in {path}: {row['generator']}")
        if row["generator"] in generators:
            raise ValueError(f"duplicate generator in {path}: {row['generator']}")
        generators.add(row["generator"])
        row["ntuple_root"] = row["ntuple_root"].strip()
        if not row["ntuple_root"] or not row["source_provenance"].strip():
            raise ValueError(f"missing exact ntuple path or provenance in {path}: {row}")
    if "pp8" not in generators:
        raise ValueError(f"{path} must include the Pythia reference source")
    return rows


def vector(tree, name: str) -> list:
    try:
        return list(getattr(tree, name))
    except Exception as error:
        raise ValueError(f"cannot read vector branch {name}") from error


def pt_bin(pt: float) -> str:
    if pt < PT_EDGES[0]:
        return "lt20"
    for low, high in zip(PT_EDGES, PT_EDGES[1:]):
        if low <= pt < high:
            return f"{int(low)}_{int(high)}"
    return "ge400"


def strata(abs_eta: float, n_jets: int) -> tuple[tuple[str, str], ...]:
    if abs_eta < 1.0:
        eta_bin = "0_1"
    elif abs_eta < 2.5:
        eta_bin = "1_2p5"
    else:
        eta_bin = "ge2p5"
    if n_jets <= 3:
        jet_bin = "le3"
    elif n_jets == 4:
        jet_bin = "4"
    elif n_jets == 5:
        jet_bin = "5"
    else:
        jet_bin = "ge6"
    return (("inclusive", "all"), ("abs_eta", eta_bin), ("nJets_good", jet_bin))


def add_moment(target: dict, weight: float, weight2: float) -> None:
    target["entries"] += 1
    target["sumw"] += weight
    target["sumw2"] += weight2


def ratio_with_error(num: dict, den: dict) -> tuple[float | str, float | str]:
    if den["sumw"] == 0.0 or not math.isfinite(den["sumw"]):
        return "", ""
    ratio = num["sumw"] / den["sumw"]
    variance = (
        num["sumw2"] / den["sumw"] ** 2
        + ratio**2 * den["sumw2"] / den["sumw"] ** 2
        - 2.0 * ratio * num["sumw2"] / den["sumw"] ** 2
    )
    if variance < -1e-10:
        raise ValueError(f"negative nested weighted-ratio variance: {variance}")
    return ratio, math.sqrt(max(variance, 0.0))


def independent_ratio_with_error(
    numerator: tuple[float | str, float | str],
    denominator: tuple[float | str, float | str],
) -> tuple[float | str, float | str]:
    value, error = numerator
    reference, reference_error = denominator
    if value == "" or reference == "" or reference == 0.0:
        return "", ""
    ratio = float(value) / float(reference)
    variance = (float(error) / float(reference)) ** 2
    variance += (float(value) * float(reference_error) / float(reference) ** 2) ** 2
    return ratio, math.sqrt(variance)


def source_moments(source: dict[str, str]) -> tuple[dict, int]:
    path = Path(source["ntuple_root"])
    if not path.is_file():
        raise FileNotFoundError(f"missing exact bLep truth-stage ntuple: {path}")
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open bLep truth-stage ntuple: {path}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        raise TypeError(f"missing reco TTree in bLep truth-stage ntuple: {path}")
    missing = [name for name in REQUIRED_BRANCHES if not tree.GetBranch(name)]
    if missing:
        root_file.Close()
        raise ValueError(f"missing required bLep truth-stage branches in {path}: {missing}")

    moments = defaultdict(lambda: {stage: {"entries": 0, "sumw": 0.0, "sumw2": 0.0}
                                   for stage in STAGES})
    seen = set()
    dsid = int(source["dsid"])
    try:
        for entry_index in range(int(tree.GetEntries())):
            tree.GetEntry(entry_index)
            found_dsid = int(tree.mcChannelNumber)
            if found_dsid != dsid:
                raise ValueError(
                    f"mcChannelNumber mismatch in {path} entry {entry_index}: "
                    f"found {found_dsid}, expected {dsid}"
                )
            event_key = (found_dsid, int(tree.runNumber), int(tree.eventNumber))
            if event_key in seen:
                raise ValueError(f"duplicate event in {path}: {event_key}")
            seen.add(event_key)

            weight = float(tree.weight_total_NOSYS)
            weight2 = float(tree.weight_total_squared_NOSYS)
            pt = float(tree.parton_truth_lep_b_pt_NOSYS)
            eta = float(tree.parton_truth_lep_b_eta_NOSYS)
            if not math.isfinite(weight) or not math.isfinite(weight2):
                raise ValueError(f"non-finite event weight in {path} entry {entry_index}")
            if not math.isclose(weight2, weight * weight, rel_tol=1e-6, abs_tol=1e-10):
                raise ValueError(f"weight_total_squared does not close in {path} entry {entry_index}")
            if not math.isfinite(pt) or pt <= 0.0 or not math.isfinite(eta):
                raise ValueError(f"invalid direct truth b kinematics in {path} entry {entry_index}")

            side = int(tree.parton_truth_lep_b_side_NOSYS)
            if side not in (0, 1):
                raise ValueError(f"invalid direct leptonic-top side in {path} entry {entry_index}: {side}")
            counts = vector(tree, "parton_truth_match_counts_NOSYS")
            if len(counts) != 6:
                raise ValueError(f"top-pair truth-match counts are not six-role in {path} entry {entry_index}")
            match_count = int(counts[0] if side == 0 else counts[3])
            truth_index = int(tree.parton_truth_lep_b_match_index_NOSYS)
            if match_count < 0:
                raise ValueError(f"negative truth match count in {path} entry {entry_index}")
            if (match_count == 1) != (truth_index >= 0):
                raise ValueError(
                    f"unique-match index/count inconsistency in {path} entry {entry_index}: "
                    f"count={match_count}, index={truth_index}"
                )
            if match_count > 1 and truth_index != -1:
                raise ValueError(f"non-unique truth match retained an index in {path} entry {entry_index}")

            candidate_index = int(tree.bLep_indexHyPER_NOSYS)
            correct_assignment = match_count == 1 and candidate_index == truth_index
            legacy_truth_index = int(tree.parton_truth_lep_b_index_NOSYS)
            if candidate_index < -1:
                raise ValueError(f"invalid HyPER bLep index in {path} entry {entry_index}: {candidate_index}")
            n_jets = int(tree.nJets_good_NOSYS)
            key_base = (pt_bin(pt),)
            keys = [("inclusive", "all", *key_base)]
            keys.extend((axis, axis_bin, *key_base) for axis, axis_bin in strata(abs(eta), n_jets)[1:])

            pretag_e = (
                bool(tree.Electron_pass_basic_NOSYS)
                and bool(tree.Electron_pass_transverseMass_NOSYS)
                and bool(tree.Common_pass_met_NOSYS)
                and bool(tree.Electron_pass_pt_NOSYS)
                and bool(tree.Common_pass_hyper_NOSYS)
            )
            pretag_mu = (
                bool(tree.Muon_pass_basic_NOSYS)
                and bool(tree.Muon_pass_transverseMass_NOSYS)
                and bool(tree.Common_pass_met_NOSYS)
                and bool(tree.Muon_pass_pt_NOSYS)
                and bool(tree.Common_pass_hyper_NOSYS)
            )
            selected_e = pretag_e and bool(tree.Electron_pass_bhadtag_HyPER_NOSYS)
            selected_mu = pretag_mu and bool(tree.Muon_pass_bhadtag_HyPER_NOSYS)
            if selected_e and selected_mu:
                raise ValueError(f"event passes both e and mu bLep selections in {path} entry {entry_index}")
            selected_probe = (selected_e or selected_mu) and candidate_index >= 0
            truth_flavour = int(tree.jet_bLep_HyPER_Flavour_NOSYS)
            fit_flavour = int(tree.jet_bLep_HyPER_fit_flavour_NOSYS)
            mapped_fit_flavour = 2 if truth_flavour == 5 else 1 if truth_flavour == 4 else 0
            if candidate_index >= 0 and fit_flavour != mapped_fit_flavour:
                raise ValueError(
                    f"raw and fit bLep flavour labels disagree in {path} entry {entry_index}: "
                    f"truth={truth_flavour}, fit={fit_flavour}"
                )
            if selected_probe and fit_flavour not in (0, 1, 2):
                raise ValueError(f"invalid selected bLep fit flavour in {path} entry {entry_index}: {fit_flavour}")

            active = {"parent"}
            if truth_index >= 0 and legacy_truth_index < 0:
                active.add("legacy_lep_b_index_direct_only")
            elif truth_index < 0 and legacy_truth_index >= 0:
                active.add("legacy_lep_b_index_old_only")
            elif truth_index >= 0 and legacy_truth_index >= 0 and truth_index != legacy_truth_index:
                active.add("legacy_lep_b_index_valid_disagreement")
            if pt >= 20.0 and abs(eta) < 2.5:
                active.add("truth_b_fiducial")
                if match_count > 0:
                    active.add("truth_b_reco_matched")
                if match_count == 1:
                    active.add("truth_b_unique_match")
                    if correct_assignment:
                        active.add("correct_blep_assignment")
            if selected_probe:
                active.add("selected_blep_probe")
                if correct_assignment:
                    active.add("selected_correct_blep_probe")
                legacy_origin_correct = int(tree.jet_bLep_top_origin_NOSYS) == 0
                if legacy_origin_correct and not correct_assignment:
                    active.add("selected_probe_legacy_origin_false_positive")
                if correct_assignment and not legacy_origin_correct:
                    active.add("selected_probe_legacy_origin_false_negative")
                active.add({0: "selected_probe_truth_l", 4: "selected_probe_truth_c",
                            5: "selected_probe_truth_b"}.get(
                                truth_flavour, "selected_probe_truth_other"))
            weight_pair = (weight, weight2)
            for key in keys:
                target = moments[key]
                for stage in active:
                    add_moment(target[stage], *weight_pair)
        return moments, int(tree.GetEntries())
    finally:
        root_file.Close()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    sources = read_manifest(args.manifest)
    by_generator = {}
    input_events = {}
    for source in sources:
        moments, entries = source_moments(source)
        by_generator[source["generator"]] = moments
        input_events[source["generator"]] = entries

    keys = sorted(set().union(*(moments.keys() for moments in by_generator.values())))
    rows = []
    for key in keys:
        for stage in STAGES:
            for generator in ("pp8", "herwig", "sherpa"):
                sample = by_generator.get(generator, {}).get(key)
                sample = sample or {name: {"entries": 0, "sumw": 0.0, "sumw2": 0.0} for name in STAGES}
                raw = sample[stage]
                den = sample[DENOMINATOR_STAGE[stage]]
                parent = sample["parent"]
                conditional, conditional_error = ratio_with_error(raw, den)
                cumulative, cumulative_error = ratio_with_error(raw, parent)
                neff = raw["sumw"] ** 2 / raw["sumw2"] if raw["sumw2"] > 0.0 else ""

                reference_fraction = ""
                reference_error = ""
                reference_conditional = ""
                reference_conditional_error = ""
                if generator != "pp8" and key in by_generator.get("pp8", {}):
                    reference = by_generator["pp8"][key]
                    reference_fraction, reference_error = ratio_with_error(
                        reference[stage], reference["parent"]
                    )
                    reference_conditional, reference_conditional_error = ratio_with_error(
                        reference[stage], reference[DENOMINATOR_STAGE[stage]]
                    )
                transfer, transfer_error = independent_ratio_with_error(
                    (cumulative, cumulative_error), (reference_fraction, reference_error)
                )
                conditional_transfer, conditional_transfer_error = independent_ratio_with_error(
                    (conditional, conditional_error),
                    (reference_conditional, reference_conditional_error),
                )
                rows.append({
                    "generator": generator,
                    "input_events": input_events.get(generator, 0),
                    "axis": key[0], "axis_bin": key[1], "truth_pt_bin_GeV": key[2],
                    "stage": stage, "denominator_stage": DENOMINATOR_STAGE[stage],
                    "entries": raw["entries"], "sumw": raw["sumw"],
                    "sumw2": raw["sumw2"], "effective_events": neff,
                    "fraction_from_denominator": conditional,
                    "fraction_from_denominator_stat_error": conditional_error,
                    "fraction_of_parent": cumulative,
                    "fraction_of_parent_stat_error": cumulative_error,
                    "fraction_of_parent_over_Pythia": transfer,
                    "fraction_of_parent_over_Pythia_stat_error": transfer_error,
                    "fraction_from_denominator_over_Pythia": conditional_transfer,
                    "fraction_from_denominator_over_Pythia_stat_error": conditional_transfer_error,
                    "source_provenance": next(
                        row["source_provenance"] for row in sources if row["generator"] == generator
                    ) if generator in input_events else "",
                    "definition": (
                        "truth_b_fiducial: after-FSR truth b pT>=20 GeV and |eta|<2.5; "
                        "reco_matched: at least one truth-matched reco jet; unique_match: exactly one; "
                        "correct assignment: HyPER bLep index equals the unique truth match; "
                        "selected probe: e or mu pretag selection plus bHad 65 tag and valid bLep index"
                    ),
                })

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else []
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} stage rows to {args.output}")
    for generator in ("pp8", "herwig", "sherpa"):
        if generator in input_events:
            print(f"{generator}: {input_events[generator]} input events")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
