#!/usr/bin/env python3
"""Validate the complete ttbar shard set and write exact adapter manifests."""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
import sys
import tempfile
from collections import Counter
from pathlib import Path

import uproot


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar")
DEFAULT_GROUPS = DEFAULT_OUTPUT / "manifests" / "metadata_snapshots" / "METADATA_GROUPS.csv"
SPLIT_JOBS = 20

sys.path.insert(0, str(CAMPAIGN / "tools"))
from prepare_ttbar_qg_fastframes import (  # noqa: E402
    EXPECTED_ETAGS,
    PERIOD_CAMPAIGNS,
    PERIOD_GENERATOR_DSIDS,
    validate_xsections,
)

OUTPUT_BRANCHES = (
    "runNumber", "eventNumber", "mcChannelNumber",
    "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
    "jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta",
    "jet_TruthFlavour", "jet_PartonTruthLabelID",
    "jet_is_good_fiducial_NOSYS",
    "jet_GN2v01_Continuous_quantile_double_NOSYS",
    "jet_W1_HyPER_PCBT_rank_NOSYS", "jet_W2_HyPER_PCBT_rank_NOSYS",
    "jet_W1_HyPER_SV_mass_NOSYS", "jet_W2_HyPER_SV_mass_NOSYS",
    "probe_W1_HyPER_GN2_probability_status_NOSYS",
    "probe_W2_HyPER_GN2_probability_status_NOSYS",
    "nJets_good_NOSYS", "jet_top_role_mask_NOSYS",
    "jet_top_assoc_status_NOSYS", "wprobe_W_daughter_match_count_NOSYS",
    "wprobe_top_side_match_state_NOSYS", "wprobe_nonunique_truth_match_NOSYS",
    "weight_mc_NOSYS", "ttbar_triggerEffSF_NOSYS",
    "weight_jvt_effSF_NOSYS", "weight_pileup_NOSYS",
    "weight_leptonSF_tight_NOSYS", "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
)


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing CSV input: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"empty CSV input: {path}")
    return rows


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_filelist(path: Path) -> tuple[list[tuple[int, str, str, str]], dict]:
    rows = []
    groups = Counter()
    seen_pfns = set()
    for number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 4:
            raise ValueError(f"malformed row {number} in {path}: {line}")
        dsid, campaign, simulation, pfn = int(fields[0]), fields[1], fields[2], fields[3]
        if simulation != "fullsim" or "*" in pfn or "?" in pfn:
            raise ValueError(f"non-exact fullsim source row in {path}:{number}: {line}")
        if pfn in seen_pfns:
            raise ValueError(f"duplicate PFN in {path}: {pfn}")
        seen_pfns.add(pfn)
        rows.append((dsid, campaign, simulation, pfn))
        groups[(dsid, campaign, simulation)] += 1
    if not rows:
        raise ValueError(f"no exact PFNs in {path}")
    return rows, groups


def parse_sumweights(path: Path) -> dict[tuple[int, str, str, str], str]:
    result = {}
    for number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 5:
            raise ValueError(f"malformed row {number} in {path}: {line}")
        key = (int(fields[0]), fields[1], fields[2], fields[3])
        value = float(fields[4])
        if not math.isfinite(value) or value == 0 or key in result:
            raise ValueError(f"invalid or duplicate sumweight row in {path}:{number}: {line}")
        result[key] = fields[4]
    if not result:
        raise ValueError(f"no sumweight rows in {path}")
    return result


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write an empty manifest: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", newline="", dir=path.parent, prefix=f".{path.name}.", delete=False
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        temporary = Path(stream.name)
    os.replace(temporary, path)


def expected_groups() -> set[tuple[str, str, int, str]]:
    return {
        (period, generator, dsid, campaign)
        for period, generator_map in PERIOD_GENERATOR_DSIDS.items()
        for generator, dsids in generator_map.items()
        for dsid in dsids
        for campaign in PERIOD_CAMPAIGNS[period]
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--metadata-groups", type=Path, default=DEFAULT_GROUPS)
    parser.add_argument("--split-jobs", type=int, default=SPLIT_JOBS)
    args = parser.parse_args()
    if args.split_jobs != SPLIT_JOBS:
        raise ValueError(f"this production uses exactly {SPLIT_JOBS} split jobs, got {args.split_jobs}")

    metadata_rows = read_csv(args.metadata_groups)
    metadata_by_key = {}
    for row in metadata_rows:
        key = (row["metadata_chunk"], int(row["dsid"]), row["campaign"])
        if key in metadata_by_key:
            raise ValueError(f"duplicate metadata group: {key}")
        metadata_by_key[key] = row
    if len(metadata_by_key) != 24:
        raise ValueError(f"expected 24 metadata groups, found {len(metadata_by_key)}")

    source_dir = args.output_dir / "manifests"
    production_rows = []
    groups_seen = set()
    expected_input_by_chunk = {"partial": set(), "remaining": set()}
    validated_filelists = set()
    for manifest_path in sorted(source_dir.glob("SOURCE_Run*_*.csv")):
        for row in read_csv(manifest_path):
            period = row["period"]
            generator = row["generator"]
            dsid = int(row["dsid"])
            campaign = row["campaign"]
            key = (period, generator, dsid, campaign)
            group_key = (row["metadata_chunk"], dsid, campaign)
            if key in groups_seen:
                raise ValueError(f"duplicate production source group: {key}")
            groups_seen.add(key)
            expected_generator = next(
                gen for gen, dsids in PERIOD_GENERATOR_DSIDS[period].items() if dsid in dsids
            )
            if generator != expected_generator or group_key not in metadata_by_key:
                raise ValueError(f"unexpected production source group in {manifest_path}: {row}")
            metadata = metadata_by_key[group_key]
            for field in ("pfn_count", "sumweight_systematic", "sumweight"):
                if row[field] != metadata[field]:
                    raise ValueError(f"metadata group mismatch for {key}, field {field}: {row[field]} vs {metadata[field]}")
            filelist = Path(row["metadata_snapshot_filelist"])
            sumweights = Path(row["metadata_snapshot_sumweights"])
            if sha256(filelist) != row["metadata_snapshot_filelist_sha256"]:
                raise ValueError(f"production filelist checksum mismatch: {filelist}")
            if sha256(sumweights) != row["metadata_snapshot_sumweights_sha256"]:
                raise ValueError(f"production sumweights checksum mismatch: {sumweights}")
            if filelist.stat().st_mode & 0o222 or sumweights.stat().st_mode & 0o222:
                raise PermissionError(f"production inputs are writable: {filelist}, {sumweights}")
            file_rows, counts = parse_filelist(filelist)
            weights = parse_sumweights(sumweights)
            group_counts = {k: v for k, v in counts.items()}
            expected_keys = {
                (int(source["dsid"]), source["campaign"], source["data_type"])
                for source in read_csv(manifest_path)
            }
            if set(group_counts) != expected_keys:
                raise ValueError(f"filelist groups differ from {manifest_path}: {set(group_counts)} vs {expected_keys}")
            expected_weight_keys = {
                (d, c, t, "NOSYS") for d, c, t in expected_keys
            }
            if set(weights) != expected_weight_keys:
                raise ValueError(f"sumweight keys differ from {manifest_path}: {set(weights)} vs {expected_weight_keys}")
            if weights[(dsid, campaign, row["data_type"], "NOSYS")] != row["sumweight"]:
                raise ValueError(f"source sumweight differs from immutable metadata for {key}")
            if counts[(dsid, campaign, row["data_type"])] != int(row["pfn_count"]):
                raise ValueError(f"source PFN count differs from immutable metadata for {key}")
            if filelist not in validated_filelists:
                for _, _, _, pfn in file_rows:
                    if pfn in expected_input_by_chunk[row["metadata_chunk"]]:
                        raise ValueError(f"duplicate PFN within metadata chunk {row['metadata_chunk']}: {pfn}")
                    expected_input_by_chunk[row["metadata_chunk"]].add(pfn)
                validated_filelists.add(filelist)

            etag = EXPECTED_ETAGS[dsid]
            if row["xsection_e_tag"] != etag:
                raise ValueError(f"wrong xsection e-tag for DSID {dsid}: {row['xsection_e_tag']} vs {etag}")
            validate_xsections(Path(row["xsection_file"]), (dsid,))

            sample_name = f"ttbar_qg_18_10_{period.lower()}_{generator}_{dsid}"
            output_dir = args.output_dir / row["metadata_chunk"] / period / generator / "ntuples"
            group_entries = 0
            for job_index in range(args.split_jobs):
                filename = (
                    f"{sample_name}_{dsid}_{campaign}_{row['data_type']}"
                    f"_Njobs_{args.split_jobs}_jobIndex_{job_index}.root"
                )
                ntuple = output_dir / filename
                if not ntuple.is_file():
                    raise FileNotFoundError(
                        f"missing expected ttbar shard {ntuple} for {period}/{generator}/{dsid}/{campaign}"
                    )
                with uproot.open(ntuple) as root_file:
                    if "reco" not in root_file:
                        raise ValueError(f"missing reco tree in {ntuple}")
                    tree = root_file["reco"]
                    missing = sorted(set(OUTPUT_BRANCHES) - set(tree.keys()))
                    if missing:
                        raise ValueError(f"missing branches in {ntuple}: {missing}")
                    entries = int(tree.num_entries)
                group_entries += entries
                provenance = (
                    f"metadata_chunk={row['metadata_chunk']}; DSID={dsid}; campaign={campaign}; "
                    f"metadata_snapshot_filelist={filelist}; "
                    f"metadata_snapshot_filelist_sha256={row['metadata_snapshot_filelist_sha256']}; "
                    f"metadata_snapshot_sumweights={sumweights}; "
                    f"metadata_snapshot_sumweights_sha256={row['metadata_snapshot_sumweights_sha256']}; "
                    f"NOSYS_sumweight={row['sumweight']}; xsection_file={row['xsection_file']}; "
                    f"xsection_e_tag={etag}; split_job={job_index}/{args.split_jobs}"
                )
                production_rows.append({
                    "period": period,
                    "topology": "ttbar",
                    "generator": generator,
                    "metadata_chunk": row["metadata_chunk"],
                    "dsid": dsid,
                    "campaign": campaign,
                    "job_index": job_index,
                    "split_jobs": args.split_jobs,
                    "ntuple_root": str(ntuple),
                    "entries": entries,
                    "size_bytes": ntuple.stat().st_size,
                    "sample_provenance_key": row["sample_provenance_key"],
                    "source_provenance": provenance,
                })
            if group_entries <= 0:
                raise ValueError(f"zero selected events across all shards for {key}")
            print(f"{period}/{generator}/{dsid}/{campaign}: {args.split_jobs} shards, {group_entries} selected events")

    expected = expected_groups()
    if groups_seen != expected:
        raise ValueError(f"24-group source coverage mismatch: missing={sorted(expected-groups_seen)}, unexpected={sorted(groups_seen-expected)}")
    partial, remaining = expected_input_by_chunk["partial"], expected_input_by_chunk["remaining"]
    overlap = partial & remaining
    if overlap:
        raise ValueError(f"PFNs overlap between metadata chunks: {sorted(overlap)[:5]}")
    if len(partial) + len(remaining) != sum(int(row["pfn_count"]) for row in metadata_rows):
        raise ValueError("PFN total across immutable snapshots does not match the 24-group manifest")

    for chunk in ("partial", "remaining"):
        for period in PERIOD_CAMPAIGNS:
            for generator in PERIOD_GENERATOR_DSIDS[period]:
                out_dir = args.output_dir / chunk / period / generator / "ntuples"
                expected_paths = {
                    Path(row["ntuple_root"])
                    for row in production_rows
                    if row["metadata_chunk"] == chunk and row["period"] == period and row["generator"] == generator
                }
                actual_paths = set(out_dir.glob("*.root")) if out_dir.exists() else set()
                if actual_paths != expected_paths:
                    raise ValueError(
                        f"unexpected/missing ROOT outputs in {out_dir}: "
                        f"missing={sorted(map(str, expected_paths-actual_paths))[:5]}, "
                        f"extra={sorted(map(str, actual_paths-expected_paths))[:5]}"
                    )

    output_dir = args.output_dir / "manifests" / "validated_ntuple_sources"
    output_dir.mkdir(parents=True, exist_ok=True)
    shard_path = output_dir / "TTBAR_NTUPLE_SHARDS.csv"
    write_csv(shard_path, production_rows)
    for period in PERIOD_CAMPAIGNS:
        rows = [row for row in production_rows if row["period"] == period]
        manifest = [
            {key: row[key] for key in (
                "period", "topology", "generator", "dsid", "campaign", "ntuple_root",
                "sample_provenance_key", "source_provenance", "metadata_chunk", "job_index", "split_jobs",
            )}
            for row in rows
        ]
        write_csv(output_dir / f"ttbar_qg_ntuple_sources_{period}.csv", manifest)
    write_csv(output_dir / "SOURCE_MANIFEST.csv", production_rows)
    print(f"Validated {len(production_rows)} ttbar shards / {len(groups_seen)} DSID×campaign groups.")
    print(f"Shard audit: {shard_path}")


if __name__ == "__main__":
    main()
