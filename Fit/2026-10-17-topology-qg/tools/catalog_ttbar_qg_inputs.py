#!/usr/bin/env python3
"""Build the exact closed-source ttbar catalog, filelist, and NOSYS sums."""

from __future__ import annotations

import argparse
import csv
import math
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

from catalog_zll_qg_inputs import HOST_PRIORITY, direct_pfn, pfn_host
from prepare_ttbar_qg_fastframes import CAMPAIGNS, REPO


DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10")
AUDIT_SCRIPT = Path(__file__).with_name("audit_ttbar_qg_sources.py")
SUMWEIGHTS_SCRIPT = REPO.parent / "fastframes" / "python" / "produce_sum_weights_file.py"
EXPECTED_CELLS = {
    (dsid, campaign)
    for dsid in (601229, 601414, 700809, 700810)
    for campaign in CAMPAIGNS
}
CATALOG_FIELDS = (
    "topology", "generator", "dsid", "campaign", "parent_did", "child_did",
    "file_did", "guid", "bytes", "events", "adler32", "replica_count",
    "selected_pfn", "selected_host", "all_pfns",
)


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=CATALOG_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def parse_cell(did: str, row: dict[str, str]) -> tuple[int, str]:
    cell = (int(row["dsid"]), row["campaign"])
    if row["topology"] != "ttbar" or row["generator"] not in ("pp8", "herwig", "sherpa"):
        raise ValueError(f"unexpected topology/generator in {did}: {row}")
    if cell not in EXPECTED_CELLS:
        raise ValueError(f"unexpected DSID×campaign in {did}: {cell}")
    expected_generator = {
        601229: "pp8", 601414: "herwig", 700809: "sherpa", 700810: "sherpa"
    }[cell[0]]
    if row["generator"] != expected_generator:
        raise ValueError(f"DSID/generator mismatch in {did}: {row}")
    if "CNF_1LS_MCMC_7d7cf1c_output" not in did:
        raise ValueError(f"source DID is not the exact MCMC chain: {did}")
    return cell


def preferred_pfn(pfns: dict[str, dict]) -> str:
    available = []
    for pfn in pfns:
        host = pfn_host(pfn)
        priority = (
            10_000 if "dcgftp.usatlas.bnl.gov" in host
            else HOST_PRIORITY.index(host) if host in HOST_PRIORITY
            else len(HOST_PRIORITY)
        )
        available.append((priority, pfn))
    if not available:
        raise ValueError("Rucio has no available WAN ROOT replica for an input file")
    return direct_pfn(sorted(available)[0][1])


def validate_nosys_sumweights(path: Path) -> dict[tuple[int, str], float]:
    values: dict[tuple[int, str], float] = {}
    for line_number, line in enumerate(path.read_text().splitlines(), 1):
        fields = line.split()
        if len(fields) < 5 or not fields[0].isdigit():
            continue
        dsid, campaign, simulation_type, variation = int(fields[0]), fields[1], fields[2], fields[3]
        if simulation_type != "fullsim" or variation != "NOSYS":
            continue
        cell = (dsid, campaign)
        try:
            value = float(fields[4])
        except ValueError as error:
            raise ValueError(f"malformed NOSYS sumweight on line {line_number} in {path}: {line}") from error
        if cell not in EXPECTED_CELLS or cell in values:
            raise ValueError(f"unexpected or duplicate NOSYS sumweight cell {cell} in {path}")
        if not math.isfinite(value) or value == 0.0:
            raise ValueError(f"invalid NOSYS sumweight for {cell} in {path}: {value}")
        values[cell] = value
    if set(values) != EXPECTED_CELLS:
        raise ValueError(
            f"NOSYS sumweights do not cover all ttbar sources in {path}: "
            f"missing={sorted(EXPECTED_CELLS - set(values))}"
        )
    return values


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    output = args.output_dir.resolve()
    audit_dir, inputs_dir = output / "audit", output / "inputs"
    audit_dir.mkdir(parents=True, exist_ok=True)
    inputs_dir.mkdir(parents=True, exist_ok=True)

    status_path = audit_dir / "ttbar_source_status.csv"
    subprocess.run(
        [sys.executable, str(AUDIT_SCRIPT), "--output", str(status_path)],
        check=True,
    )
    with status_path.open(newline="") as stream:
        status_rows = list(csv.DictReader(stream))
    by_cell = {}
    for row in status_rows:
        cell = parse_cell(row["did"], row)
        if cell in by_cell:
            raise ValueError(f"duplicate source-status cell {cell}: {row['did']}")
        by_cell[cell] = row
    if set(by_cell) != EXPECTED_CELLS:
        raise ValueError(
            f"source audit does not cover exact ttbar cells: "
            f"missing={sorted(EXPECTED_CELLS - set(by_cell))}, "
            f"unexpected={sorted(set(by_cell) - EXPECTED_CELLS)}"
        )
    open_dids = [row["did"] for row in by_cell.values() if row["is_open"].strip().lower() != "false"]
    if open_dids:
        raise RuntimeError(
            "refusing to build a production catalog from open ttbar MCMC containers; "
            f"latest audit is {status_path}; open={open_dids}"
        )

    try:
        from rucio.client import Client
    except ImportError as error:
        raise RuntimeError(
            "Rucio Python client is unavailable; source ATLASLocalRootBase and run lsetup rucio first"
        ) from error

    client = Client()
    file_rows: list[dict] = []
    replica_requests = []
    file_index: dict[str, dict] = {}
    cell_counts: Counter[tuple[int, str]] = Counter()
    for cell in sorted(EXPECTED_CELLS):
        status = by_cell[cell]
        parent_did = status["did"]
        parent_scope, parent_name = parent_did.split(":", 1)
        children = list(client.list_content(parent_scope, parent_name))
        if not children:
            raise ValueError(f"closed ttbar source has no child datasets: {parent_did}")
        if int(status["child_count"]) != len(children):
            raise ValueError(
                f"Rucio child count changed after status audit for {parent_did}: "
                f"audit={status['child_count']}, catalog={len(children)}"
            )
        for child in children:
            if child.get("type") != "DATASET":
                raise ValueError(f"unexpected child DID type in {parent_did}: {child}")
            child_did = f"{child['scope']}:{child['name']}"
            child_files = list(client.list_files(child["scope"], child["name"]))
            if not child_files:
                raise ValueError(f"empty child dataset in closed ttbar source: {child_did}")
            for item in child_files:
                file_name = item["name"]
                file_did = f"{item['scope']}:{file_name}"
                if not file_name.endswith(".output.root"):
                    raise ValueError(f"unexpected file in exact ttbar MCMC child {child_did}: {file_did}")
                if file_did in file_index:
                    raise ValueError(f"duplicate file in closed ttbar sources: {file_did}")
                row = {
                    "topology": "ttbar",
                    "generator": status["generator"],
                    "dsid": cell[0],
                    "campaign": cell[1],
                    "parent_did": parent_did,
                    "child_did": child_did,
                    "file_did": file_did,
                    "guid": item["guid"],
                    "bytes": int(item["bytes"]),
                    "events": int(item["events"]),
                    "adler32": item["adler32"],
                }
                file_rows.append(row)
                file_index[file_did] = row
                replica_requests.append({"scope": item["scope"], "name": file_name})
                cell_counts[cell] += 1
    if not file_rows or any(cell_counts[cell] == 0 for cell in EXPECTED_CELLS):
        raise ValueError(f"one or more exact ttbar source cells have no ROOT files: {dict(cell_counts)}")

    replicas_by_did = {}
    for start in range(0, len(replica_requests), 500):
        batch = replica_requests[start:start + 500]
        for replica in client.list_replicas(
            batch, schemes=["root"], domain="wan", ignore_availability=False
        ):
            did = f"{replica['scope']}:{replica['name']}"
            if did in replicas_by_did:
                raise ValueError(f"duplicate Rucio replica result for {did}")
            pfns = replica.get("pfns", {})
            chosen = preferred_pfn(pfns)
            row = file_index.get(did)
            if row is None:
                raise ValueError(f"Rucio returned a replica for unlisted ttbar input {did}")
            row["replica_count"] = len(pfns)
            row["selected_pfn"] = chosen
            row["selected_host"] = pfn_host(chosen)
            row["all_pfns"] = ";".join(sorted(direct_pfn(pfn) for pfn in pfns))
            replicas_by_did[did] = True
    if set(replicas_by_did) != set(file_index):
        missing = sorted(set(file_index) - set(replicas_by_did))
        raise ValueError(f"closed ttbar inputs lack available WAN ROOT replicas: {missing[:10]}")

    file_rows.sort(key=lambda row: (row["dsid"], row["campaign"], row["file_did"]))
    catalog_path = audit_dir / "ttbar_files.csv"
    filelist_path = inputs_dir / "ttbar_filelist.txt"
    sumweights_path = inputs_dir / "ttbar_sum_of_weights.txt"
    staged_catalog = catalog_path.with_suffix(".csv.tmp")
    staged_filelist = filelist_path.with_suffix(".txt.tmp")
    staged_sumweights = sumweights_path.with_suffix(".txt.tmp")
    try:
        write_csv(staged_catalog, file_rows)
        staged_filelist.write_text("".join(
            f"{row['dsid']} {row['campaign']} fullsim {row['selected_pfn']}\n"
            for row in file_rows
        ))
        subprocess.run(
            [
                sys.executable, str(SUMWEIGHTS_SCRIPT),
                "--filelist_path", str(staged_filelist),
                "--output_path", str(staged_sumweights),
                "--exit_on_failure",
            ],
            check=True,
        )
        nosys = validate_nosys_sumweights(staged_sumweights)
        if sum(cell_counts.values()) != len(file_rows):
            raise AssertionError("ttbar source cell counts do not close to the file catalog")
        os.replace(staged_catalog, catalog_path)
        os.replace(staged_filelist, filelist_path)
        os.replace(staged_sumweights, sumweights_path)
    finally:
        for staged in (staged_catalog, staged_filelist, staged_sumweights):
            staged.unlink(missing_ok=True)

    print(f"Wrote {len(file_rows)} exact ttbar ROOT files to {catalog_path}")
    print(f"Wrote {len(file_rows)} exact PFNs to {filelist_path}")
    print(f"Wrote finite nonzero NOSYS sums for {len(nosys)} DSID×campaign cells to {sumweights_path}")


if __name__ == "__main__":
    main()
