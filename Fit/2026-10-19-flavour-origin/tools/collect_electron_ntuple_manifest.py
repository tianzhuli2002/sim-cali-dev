#!/usr/bin/env python3
"""Freeze exact completed FastFrames electron bLep shards into a manifest."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_GROUPS = CAMPAIGN / "SOURCE_MANIFEST_ELECTRON.csv"
DEFAULT_OUTPUT_ROOT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/ntuples/tt_e_blep")
DEFAULT_MANIFEST = CAMPAIGN / "SOURCE_MANIFEST_ELECTRON_NTUPLES.csv"
EXPECTED_SPLITS = 20


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--groups", type=Path, default=DEFAULT_GROUPS)
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--output", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--expected-splits", type=int, default=EXPECTED_SPLITS)
    args = parser.parse_args()
    with args.groups.open(newline="") as stream:
        groups = list(csv.DictReader(stream))
    if not groups:
        raise ValueError(f"empty electron source groups: {args.groups}")
    rows = []
    seen = set()
    for group in groups:
        identity = (group["period"], group["generator"], int(group["dsid"]), group["campaign"])
        if identity in seen:
            raise ValueError(f"duplicate electron DSID×campaign group: {identity}")
        seen.add(identity)
        directory = args.output_root / group["period"] / group["generator"]
        pattern = (
            f"ttbar_flavour_origin_{group['period'].lower()}_{group['generator']}_"
            f"{group['dsid']}_{group['dsid']}_{group['campaign']}_fullsim_"
            f"Njobs_{args.expected_splits}_jobIndex_*.root"
        )
        files = list(directory.glob(pattern))
        files.sort(key=lambda path: int(path.stem.rsplit("jobIndex_", 1)[1]))
        indices = []
        for path in files:
            try:
                indices.append(int(path.stem.rsplit("jobIndex_", 1)[1]))
            except (IndexError, ValueError) as error:
                raise ValueError(f"cannot parse split index from {path}") from error
        expected = list(range(args.expected_splits))
        if indices != expected:
            raise FileNotFoundError(
                f"incomplete electron output for {identity}: found indices {indices}, expected {expected}; pattern={directory / pattern}"
            )
        for index, path in zip(indices, files):
            rows.append({
                "period": group["period"],
                "topology": "ttbar",
                "probe_population": "tt_e_blep",
                "generator": group["generator"],
                "dsid": group["dsid"],
                "campaign": group["campaign"],
                "job_index": index,
                "split_jobs": args.expected_splits,
                "ntuple_root": str(path),
                "entries": "",
                "size_bytes": path.stat().st_size,
                "sample_provenance_key": group["sample_provenance_key"],
                "source_provenance": (
                    f"{group['source_provenance']}; input_filelist_sha256={group['input_filelist_sha256']}; "
                    f"sumweights_sha256={group['input_sumweights_sha256']}; config={group['config']}"
                ),
                "selection_provenance": group["selection"],
            })
    if len(seen) != 24:
        raise ValueError(f"expected 24 validated DSID×campaign groups, found {len(seen)}")
    if args.output.exists():
        raise FileExistsError(f"refusing to overwrite existing electron ntuple manifest: {args.output}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} exact electron ntuple shards for {len(seen)} DSID×campaign groups: {args.output}")


if __name__ == "__main__":
    main()
