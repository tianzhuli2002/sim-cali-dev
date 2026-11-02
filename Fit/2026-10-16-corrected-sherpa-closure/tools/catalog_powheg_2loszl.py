#!/usr/bin/env python3
"""Record the exact available Rucio files for the Powheg+Pythia Zll source."""
from __future__ import annotations

import csv
import json
import re
import subprocess
from collections import Counter
from pathlib import Path


CAMPAIGN = Path(__file__).resolve().parents[1]
OUTPUT_DIR = CAMPAIGN / "inputs" / "powheg_2loszl"
RSE_DOMAIN = "wan"
HOST_PRIORITY = (
    "ftp1.ndgf.org:1094",
    "xrootd.esc.qmul.ac.uk:1094",
    "fax.mwt2.org:1094",
    "xrootd.lcg.triumf.ca:1094",
    "eosatlas.cern.ch:1094",
    "xrootd.echo.stfc.ac.uk:1094",
    "griddc03.ft.uam.es:1094",
    "atlas.dcache.nikhef.nl:1094",
    "meitner.tier2.hep.manchester.ac.uk:1094",
    "atlasdcache-kit.gridka.de:1094",
    "xrootd.aglt2.org:1094",
)
DIDS = (
    "user.leet:user.leet.601189.PhPy8EG_AZNLO_Zee.DAOD_PHYS.e8514_s4159_r15530_p7266.CNF_2LOSZ_L_6759322_output",
    "user.leet:user.leet.601189.PhPy8EG_AZNLO_Zee.DAOD_PHYS.e8514_s4162_r15540_p7266.CNF_2LOSZ_L_6759322_output",
    "user.leet:user.leet.601189.PhPy8EG_AZNLO_Zee.DAOD_PHYS.e8514_s4369_r16083_p7266.CNF_2LOSZ_L_6759322_output",
    "user.leet:user.leet.601190.PhPy8EG_AZNLO_Zmumu.DAOD_PHYS.e8514_s4159_r15530_p7266.CNF_2LOSZ_L_6759322_output",
    "user.leet:user.leet.601190.PhPy8EG_AZNLO_Zmumu.DAOD_PHYS.e8514_s4162_r15540_p7266.CNF_2LOSZ_L_6759322_output",
    "user.leet:user.leet.601190.PhPy8EG_AZNLO_Zmumu.DAOD_PHYS.e8514_s4369_r16083_p7266.CNF_2LOSZ_L_6759322_output",
)
CAMPAIGNS = {"4159": "mc23a", "4162": "mc23d", "4369": "mc23e"}


def _run(*args: str) -> str:
    return subprocess.run(args, check=True, text=True, capture_output=True).stdout


def _host(pfn: str) -> str:
    if "//root://" in pfn:
        return pfn.split("//root://", 1)[1].split("/", 1)[0]
    return pfn.split("/")[2]


def _direct_pfn(pfn: str) -> str:
    """Remove the local FAX wrapper while keeping the exact RSE PFN."""
    if "//root://" in pfn:
        return "root://" + pfn.split("//root://", 1)[1]
    return pfn


def _catalog_did(did: str) -> list[dict[str, str | int]]:
    files: list[dict[str, str | int]] = []
    listing = _run("rucio", "list-files", "--csv", did)
    for fields in csv.reader(listing.splitlines()):
        if not fields or len(fields) < 5:
            continue
        scoped_name, guid, adler32, size_text, event_count = fields[:5]
        dsid = did.split(":", 1)[1].split(".")[2]
        campaign_tag = re.search(r"_s(4159|4162|4369)_", did)
        if campaign_tag is None:
            raise RuntimeError(f"cannot determine campaign tag from {did}")
        files.append(
            {
                "did": did,
                "dsid": dsid,
                "channel": {"601189": "ee", "601190": "mumu"}[dsid],
                "campaign": CAMPAIGNS[campaign_tag.group(1)],
                "file_name": scoped_name.split(":", 1)[-1],
                "guid": guid,
                "adler32": adler32,
                "size_text": size_text,
                "catalog_event_count": int(event_count),
            }
        )

    replica_output = _run(
        "rucio",
        "list-file-replicas",
        "--pfns",
        "--protocols",
        "root",
        "--domain",
        RSE_DOMAIN,
        did,
    )
    by_name: dict[str, list[str]] = {}
    for line in replica_output.splitlines():
        pfn = line.strip()
        if pfn.startswith("root://"):
            by_name.setdefault(pfn.rsplit("/", 1)[-1], []).append(pfn)

    listed_names = {str(row["file_name"]) for row in files}
    if listed_names != set(by_name):
        missing = sorted(listed_names - set(by_name))
        unlisted = sorted(set(by_name) - listed_names)
        raise RuntimeError(
            f"{did}: file/replica mismatch; no PFN for {missing[:10]}, "
            f"unlisted PFNs {unlisted[:10]}"
        )

    for row in files:
        name = str(row["file_name"])
        replicas = by_name[name]
        preferred = sorted(
            replicas,
            key=lambda pfn: (
                10_000
                if "dcgftp.usatlas.bnl.gov" in _host(pfn)
                else
                HOST_PRIORITY.index(_host(pfn))
                if _host(pfn) in HOST_PRIORITY
                else len(HOST_PRIORITY)
            ),
        )
        row["replica_count"] = len(replicas)
        row["selected_pfn"] = _direct_pfn(preferred[0])
        row["selected_host"] = _host(str(row["selected_pfn"]))
        row["all_pfns"] = ";".join(replicas)
        row["all_direct_pfns"] = ";".join(_direct_pfn(pfn) for pfn in replicas)
    return files


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = [row for did in DIDS for row in _catalog_did(did)]
    file_names = [str(row["file_name"]) for row in rows]
    selected_pfns = [str(row["selected_pfn"]) for row in rows]
    if len(set(file_names)) != len(rows):
        raise RuntimeError("duplicate file names across the configured DIDs")
    if len(set(selected_pfns)) != len(rows):
        raise RuntimeError("duplicate selected PFNs across the configured DIDs")

    fields = list(rows[0])
    with (OUTPUT_DIR / "files.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    input_lines = [
        f"{row['dsid']} {row['campaign']} fullsim {row['selected_pfn']}"
        for row in rows
    ]
    (OUTPUT_DIR / "filelist.txt").write_text("\n".join(input_lines) + "\n")
    (OUTPUT_DIR / "pfns.txt").write_text("\n".join(selected_pfns) + "\n")

    datasets = []
    for did in DIDS:
        subset = [row for row in rows if row["did"] == did]
        size_mb = sum(float(str(row["size_text"]).split()[0]) for row in subset)
        datasets.append(
            {
                "did": did,
                "dsid": subset[0]["dsid"],
                "channel": subset[0]["channel"],
                "campaign": subset[0]["campaign"],
                "files": len(subset),
                "catalog_event_count": sum(
                    int(row["catalog_event_count"]) for row in subset
                ),
                "replicas": sum(int(row["replica_count"]) for row in subset),
                "approx_gb_from_rounded_rucio_sizes": round(size_mb / 1000, 3),
            }
        )
    summary = {
        "replica_command": "rucio list-file-replicas --pfns --protocols root --domain wan",
        "selected_host_preference": list(HOST_PRIORITY),
        "selected_pfn_policy": "strip FAX wrapper from the first preferred available host",
        "datasets": datasets,
        "total_files": len(rows),
        "catalog_event_count": sum(int(row["catalog_event_count"]) for row in rows),
        "approx_gb_from_rounded_rucio_sizes": round(
            sum(float(str(row["size_text"]).split()[0]) for row in rows) / 1000, 3
        ),
        "selected_hosts": dict(Counter(str(row["selected_host"]) for row in rows)),
    }
    (OUTPUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
