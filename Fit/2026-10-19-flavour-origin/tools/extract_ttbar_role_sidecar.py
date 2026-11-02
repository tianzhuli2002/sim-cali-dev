#!/usr/bin/env python3
"""Recover the six top-pair truth-role matches for the selected ttbar probes.

The compact W-probe and electron bLep ntuples were produced with a frame
build that only filled jet_top_role_mask_NOSYS for Run-3 Sherpa; every other
sample carries the frame's "no truth input" state (mask 0, status 0). The
upstream MCMC files contain the TopCPToolkit PartonMatch scalars
(jet_dRmatched_to_Ttbar_MC_<role>, n_jet_matched_to_Ttbar_MC_<role>) and the
W-daughter PDG IDs for every sample. This tool copies those scalars for the
events present in the compact shards and aligns them entry-by-entry with each
compact shard. Role semantics are applied later, in
build_ttbar_hard_origin_tables.py, exactly as in the frame.

Steps (run in order):
  keys     read (DSID, run, event, nJets) from every compact shard
  extract  read the upstream role scalars for those events only
  align    write one entry-aligned sidecar per compact shard
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

CAMPAIGN = Path(__file__).resolve().parents[1]
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/hard_role")
UPSTREAM_INPUTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/inputs")
MANIFESTS = {
    "tt_mu_wprobe": Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/manifests/validated_ntuple_sources/SOURCE_MANIFEST.csv"),
    "tt_e_blep": CAMPAIGN / "SOURCE_MANIFEST_ELECTRON_NTUPLES.csv",
}
# Frame bit order (TtbarSingleLeptonCalibrationFrame topPairMatchIndexColumns).
ROLES = (
    "b_afterFSR_from_t",
    "Wdecay1_afterFSR_from_t",
    "Wdecay2_afterFSR_from_t",
    "bbar_afterFSR_from_tbar",
    "Wdecay1_afterFSR_from_tbar",
    "Wdecay2_afterFSR_from_tbar",
)
INDEX_BRANCHES = tuple(f"jet_dRmatched_to_Ttbar_MC_{role}" for role in ROLES)
COUNT_BRANCHES = tuple(f"n_jet_matched_to_Ttbar_MC_{role}" for role in ROLES)
# W-daughter PDG IDs in the order (t W1, t W2, tbar W1, tbar W2) = roles 1,2,4,5.
PDG_BRANCHES = (
    "Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId",
    "Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId",
    "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId",
    "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId",
)
ID_BRANCHES = ("mcChannelNumber", "runNumber", "eventNumber")


def save_npz(path: Path, **arrays) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", suffix=".npz", delete=False) as stream:
        np.savez(stream, **arrays)
        temp = Path(stream.name)
    os.replace(temp, path)


def compact_sources() -> list[dict]:
    sources = []
    for population, manifest in MANIFESTS.items():
        with manifest.open(newline="") as stream:
            for row in csv.DictReader(stream):
                path = Path(row["ntuple_root"].strip())
                if not path.is_file():
                    raise FileNotFoundError(f"missing compact shard: {path}")
                sources.append({
                    "population": population, "period": row["period"].strip(),
                    "generator": row["generator"].strip().lower(), "dsid": int(row["dsid"]),
                    "campaign": row["campaign"].strip(), "ntuple_root": path,
                })
    return sources


def keys_path(source: dict) -> Path:
    return OUTPUT / "keys" / source["population"] / (source["ntuple_root"].stem + ".npz")


def aligned_path(population: str, ntuple_root: Path) -> Path:
    return OUTPUT / "aligned" / population / (ntuple_root.stem + ".npz")


def step_keys() -> None:
    import uproot

    wanted = defaultdict(list)
    for number, source in enumerate(compact_sources(), 1):
        tree = uproot.open(source["ntuple_root"])["reco"]
        arrays = tree.arrays([*ID_BRANCHES, "jet_pt_NOSYS"], library="np")
        dsid = arrays["mcChannelNumber"].astype(np.int64)
        if np.any(dsid != source["dsid"]):
            raise ValueError(f"DSID mismatch in {source['ntuple_root']}")
        n_jets = np.array([len(v) for v in arrays["jet_pt_NOSYS"]], dtype=np.int16)
        run = arrays["runNumber"].astype(np.int64)
        event = arrays["eventNumber"].astype(np.uint64)
        save_npz(keys_path(source), run=run, event=event, n_jets=n_jets)
        wanted[source["dsid"]].append(event)
        if number % 100 == 0:
            print(f"keys: {number} compact shards", flush=True)
    for dsid, events in wanted.items():
        save_npz(OUTPUT / "keys" / f"wanted_{dsid}.npz", event=np.unique(np.concatenate(events)))
        print(f"keys: DSID {dsid}: {sum(len(e) for e in events)} compact events", flush=True)


def upstream_rows() -> list[tuple[str, int, str, str, int]]:
    rows = []
    # Run-3 Sherpa first: its saved frame masks validate the role rebuild.
    order = ("Run3_sherpa", "Run3_pp8", "Run3_herwig", "Run2_sherpa", "Run2_pp8", "Run2_herwig")
    if sorted(order) != sorted(path.name for path in UPSTREAM_INPUTS.iterdir()):
        raise ValueError(f"unexpected upstream input groups in {UPSTREAM_INPUTS}")
    for directory in (UPSTREAM_INPUTS / name for name in order):
        filelist = directory / "filelist.txt"
        with filelist.open() as stream:
            for line_no, line in enumerate(stream):
                fields = line.split()
                if not fields:
                    continue
                if len(fields) != 4:
                    raise ValueError(f"unexpected filelist line in {filelist}: {line!r}")
                rows.append((directory.name, int(fields[0]), fields[1], fields[3], line_no))
    return rows


def upstream_path(group: str, dsid: int, campaign: str, line_no: int) -> Path:
    return OUTPUT / "upstream" / group / f"{dsid}_{campaign}_{line_no:05d}.npz"


_WANTED = {}


def _extract_one(row: tuple[str, int, str, str, int]) -> tuple[str, int, int]:
    group, dsid, campaign, pfn, line_no = row
    out = upstream_path(group, dsid, campaign, line_no)
    if out.is_file():
        with np.load(out) as done:
            return pfn, int(done["n_input"]), len(done["event"])
    import ROOT

    ROOT.gROOT.SetBatch(True)
    if dsid not in _WANTED:
        with np.load(OUTPUT / "keys" / f"wanted_{dsid}.npz") as wanted:
            _WANTED[dsid] = wanted["event"]
    root_file = ROOT.TFile.Open(pfn, "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open upstream file {pfn}")
    tree = root_file.Get("reco")
    if not tree:
        raise TypeError(f"missing reco tree in {pfn}")
    columns = [*ID_BRANCHES, *INDEX_BRANCHES, *COUNT_BRANCHES, *PDG_BRANCHES]
    missing = [name for name in [*columns, "jet_pt_NOSYS"] if not tree.GetBranch(name)]
    if missing:
        raise ValueError(f"upstream file lacks role branches {missing}: {pfn}")
    tree.SetBranchStatus("*", 0)
    for name in [*columns, "jet_pt_NOSYS"]:
        tree.SetBranchStatus(name, 1)
    data = ROOT.RDataFrame(tree).Define("n_jets_upstream", "(int)jet_pt_NOSYS.size()").AsNumpy([*columns, "n_jets_upstream"])
    n_input = int(tree.GetEntries())
    root_file.Close()
    if np.any(data["mcChannelNumber"].astype(np.int64) != dsid):
        raise ValueError(f"DSID mismatch in upstream file {pfn}")
    # The wanted array is sorted and unique, so a binary search replaces the
    # much slower np.isin over millions of compact events.
    events, wanted = data["eventNumber"].astype(np.uint64), _WANTED[dsid]
    position = np.minimum(np.searchsorted(wanted, events), len(wanted) - 1)
    keep = wanted[position] == events
    save_npz(
        out,
        n_input=np.int64(n_input),
        run=data["runNumber"][keep].astype(np.int64),
        event=data["eventNumber"][keep].astype(np.uint64),
        index=np.stack([data[name][keep] for name in INDEX_BRANCHES], axis=1).astype(np.int16),
        count=np.stack([data[name][keep] for name in COUNT_BRANCHES], axis=1).astype(np.int16),
        pdg=np.stack([data[name][keep] for name in PDG_BRANCHES], axis=1).astype(np.int16),
        n_jets=data["n_jets_upstream"][keep].astype(np.int16),
    )
    return pfn, n_input, int(keep.sum())


def step_extract(workers: int, limit: int | None, chunk: int | None, n_chunks: int | None) -> None:
    import multiprocessing

    rows = upstream_rows()
    if limit:
        rows = rows[:limit]
    if n_chunks:
        # One HTCondor job per chunk; a single process reuses the RDataFrame JIT.
        chunk_rows = rows[chunk::n_chunks]
        for row in chunk_rows:
            _extract_one(row)
        print(f"extract: chunk {chunk}/{n_chunks} done ({len(chunk_rows)} files)", flush=True)
        return
    context = multiprocessing.get_context("spawn")
    with context.Pool(workers) as pool:
        for number, (pfn, n_input, n_kept) in enumerate(pool.imap_unordered(_extract_one, rows), 1):
            if number % 100 == 0 or number == len(rows):
                print(f"extract: {number}/{len(rows)} upstream files", flush=True)


def step_align(dsids: list[int] | None) -> None:
    by_dsid = defaultdict(list)
    for group, dsid, campaign, _pfn, line_no in upstream_rows():
        if dsids and dsid not in dsids:
            continue
        path = upstream_path(group, dsid, campaign, line_no)
        if not path.is_file():
            raise FileNotFoundError(f"missing extracted upstream file: {path}")
        by_dsid[dsid].append(path)
    sources_by_dsid = defaultdict(list)
    for source in compact_sources():
        if not dsids or source["dsid"] in dsids:
            sources_by_dsid[source["dsid"]].append(source)
    if set(by_dsid) != set(sources_by_dsid):
        raise ValueError(f"upstream/compact DSID sets differ: {sorted(by_dsid)} vs {sorted(sources_by_dsid)}")
    summary = []
    for dsid in sorted(by_dsid):
        parts = defaultdict(list)
        for path in by_dsid[dsid]:
            with np.load(path) as data:
                for name in ("run", "event", "index", "count", "pdg", "n_jets"):
                    parts[name].append(data[name])
        up = {name: np.concatenate(values) for name, values in parts.items()}
        order = np.lexsort((up["event"], up["run"]))
        up = {name: values[order] for name, values in up.items()}
        same = (up["run"][1:] == up["run"][:-1]) & (up["event"][1:] == up["event"][:-1])
        if np.any(same):
            raise ValueError(f"duplicate upstream (run, event) keys for DSID {dsid}: {int(same.sum())}")
        aligned_events = 0
        for source in sources_by_dsid[dsid]:
            with np.load(keys_path(source)) as keys:
                run, event, n_jets = keys["run"], keys["event"], keys["n_jets"]
            # Locate each compact (run, event) in the sorted upstream keys.
            lo = np.searchsorted(up["run"], run, side="left")
            hi = np.searchsorted(up["run"], run, side="right")
            position = np.empty(len(run), dtype=np.int64)
            for r in np.unique(run):
                sel = run == r
                start, stop = lo[sel][0], hi[sel][0]
                found = start + np.searchsorted(up["event"][start:stop], event[sel])
                position[sel] = found
            valid = position < len(up["run"])
            valid[valid] &= (up["run"][position[valid]] == run[valid]) & (up["event"][position[valid]] == event[valid])
            if not np.all(valid):
                raise ValueError(f"{int((~valid).sum())} compact events absent upstream in {source['ntuple_root']}")
            if np.any(up["n_jets"][position] != n_jets):
                raise ValueError(f"upstream/compact jet multiplicity differs in {source['ntuple_root']}")
            save_npz(
                aligned_path(source["population"], source["ntuple_root"]),
                run=run, event=event, n_jets=n_jets,
                index=up["index"][position], count=up["count"][position], pdg=up["pdg"][position],
            )
            aligned_events += len(run)
        summary.append({"dsid": dsid, "upstream_files": len(by_dsid[dsid]), "upstream_kept_events": len(up["run"]),
                        "compact_shards": len(sources_by_dsid[dsid]), "aligned_compact_events": aligned_events})
        print(f"align: DSID {dsid}: {aligned_events} compact events aligned", flush=True)
    name = "ALIGNMENT_SUMMARY.csv" if not dsids else f"ALIGNMENT_SUMMARY_{'_'.join(map(str, dsids))}.csv"
    with (OUTPUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=("keys", "extract", "align"))
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--limit", type=int, help="extract only the first N upstream files (smoke test)")
    parser.add_argument("--chunk", type=int, help="HTCondor chunk index (with --n-chunks)")
    parser.add_argument("--n-chunks", type=int)
    parser.add_argument("--dsid", type=int, action="append", help="align only these DSIDs (validation before the full set)")
    args = parser.parse_args()
    if args.step == "keys":
        step_keys()
    elif args.step == "extract":
        step_extract(args.workers, args.limit, args.chunk, args.n_chunks)
    else:
        step_align(args.dsid)


if __name__ == "__main__":
    sys.exit(main())
