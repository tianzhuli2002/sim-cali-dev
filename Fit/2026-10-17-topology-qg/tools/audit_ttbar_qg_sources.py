#!/usr/bin/env python3
"""Record the current closure state of the exact ttbar q/g MCMC DIDs."""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
from pathlib import Path


DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_source_status.csv")
CAMPAIGNS = {
    "mc23a": ("s4159", "r15530"),
    "mc23d": ("s4162", "r15540"),
    "mc23e": ("s4369", "r16083"),
}
SAMPLES = {
    601229: ("pp8", "PhPy8EG", "e8514"),
    601414: ("herwig", "PhH7EG", "e8514"),
    700809: ("sherpa", "Sh", "e8562"),
    700810: ("sherpa", "Sh", "e8562"),
}


def exact_did(dsid: int, campaign: str) -> tuple[str, str]:
    generator, process, etag = SAMPLES[dsid]
    simtag, reco = CAMPAIGNS[campaign]
    name = (
        f"user.leet.{dsid}.{process}.DAOD_PHYS.{etag}_{simtag}_{reco}_p7017."
        "CNF_1LS_MCMC_7d7cf1c_output"
    )
    return generator, f"user.leet:{name}"


def read_metadata(did: str) -> dict[str, str]:
    result = subprocess.run(
        ["rucio", "get-metadata", did],
        check=False,
        text=True,
        capture_output=True,
    )
    if result.returncode:
        raise RuntimeError(f"rucio get-metadata failed for {did}: {result.stderr.strip()}")
    metadata = dict(re.findall(r"^([a-z_]+):\s+(.*?)\s*$", result.stdout, re.MULTILINE))
    required = ("is_open", "length", "updated_at", "availability", "did_type")
    missing = [key for key in required if not metadata.get(key)]
    if missing:
        raise ValueError(f"Rucio metadata lacks {missing} for {did}: {result.stdout}")
    return metadata


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    rows = []
    for dsid, (generator, _process, _etag) in SAMPLES.items():
        for campaign in CAMPAIGNS:
            expected_generator, did = exact_did(dsid, campaign)
            if generator != expected_generator:
                raise AssertionError(f"internal source mapping mismatch for DSID {dsid}")
            metadata = read_metadata(did)
            if metadata["did_type"] != "CONTAINER":
                raise ValueError(f"expected source container DID, got {metadata['did_type']} for {did}")
            rows.append({
                "topology": "ttbar",
                "generator": generator,
                "dsid": dsid,
                "campaign": campaign,
                "did": did,
                "is_open": metadata["is_open"],
                "child_count": metadata["length"],
                "availability": metadata["availability"],
                "updated_at": metadata["updated_at"],
            })

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    open_count = sum(row["is_open"].lower() == "true" for row in rows)
    print(f"Wrote {len(rows)} exact MCMC source statuses to {args.output}; open={open_count}")


if __name__ == "__main__":
    main()
