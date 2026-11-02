#!/usr/bin/env python3
"""Freeze the exact current Zll Sherpa and MadGraph Rucio sources."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
from collections import Counter
from pathlib import Path
from urllib.parse import urlparse


DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10")
CAMPAIGN = Path(__file__).resolve().parents[1]
SUMWEIGHTS_A = Path("/home/leet/FF/metadata_sim_cali_Z_jets_2_8/sum_of_weights.txt")
SUMWEIGHTS_B = Path("/home/leet/FF/metadata_sim_cali_Z_jets_run3_2_8/sum_of_weights.txt")
PMG_XSECTIONS = Path(
    "/cvmfs/atlas.cern.ch/repo/sw/database/GroupData/dev/PMGTools/2026-10-16/PMGxsecDB_mc23.txt"
)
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
CAMPAIGNS = {"4159": "mc23a", "4162": "mc23d", "4369": "mc23e"}
TARGET_DSIDS = {
    "sherpa": set(range(700786, 700792)),
    "madgraph": set(range(558480, 558510)),
    "powheg": {601189, 601190},
}
ETAGS = {"sherpa": "e8514", "madgraph": "e8575", "powheg": "e8514"}
SAMPLE_NAMES = {
    "sherpa": "Zll_QG_Sherpa",
    "madgraph": "Zll_QG_MadGraphPythia8",
    "powheg": "Zll_QG_PowhegPythia8",
}


def run(*args: str) -> str:
    return subprocess.run(args, check=True, text=True, capture_output=True).stdout


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def pfn_host(pfn: str) -> str:
    if "//root://" in pfn:
        return pfn.split("//root://", 1)[1].split("/", 1)[0]
    return urlparse(pfn).netloc


def direct_pfn(pfn: str) -> str:
    if "//root://" in pfn:
        return "root://" + pfn.split("//root://", 1)[1]
    return pfn


def task_dids_to_parent_dids(path: Path, generator: str) -> list[str]:
    tasks = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if len(tasks) != len(set(tasks)):
        raise RuntimeError(f"duplicate task-level DIDs in {path}")
    parents = sorted({".".join(did.rsplit(".", 2)[0].split(".")) for did in tasks})
    if len(parents) != len(TARGET_DSIDS[generator]) * len(CAMPAIGNS):
        raise RuntimeError(
            f"{generator}: expected {len(TARGET_DSIDS[generator]) * len(CAMPAIGNS)} "
            f"DSID×campaign parent DIDs, found {len(parents)}"
        )
    observed: set[tuple[int, str]] = set()
    for did in parents:
        scoped = did.split(":", 1)[1]
        pieces = scoped.split(".")
        dsid = int(pieces[2])
        if dsid not in TARGET_DSIDS[generator]:
            raise RuntimeError(f"unexpected {generator} DSID in source DID: {did}")
        etag = re.search(r"\.(e\d+)_", did)
        selection = "CNF_2LOSZ_L_6759322_output" in did
        s_tag = re.search(r"_s(\d+)_", did)
        if not etag or etag.group(1) != ETAGS[generator] or not selection or not s_tag:
            raise RuntimeError(f"unexpected production/selection tag in source DID: {did}")
        campaign = CAMPAIGNS.get(s_tag.group(1))
        if campaign is None:
            raise RuntimeError(f"unsupported simulation campaign in source DID: {did}")
        key = (dsid, campaign)
        if key in observed:
            raise RuntimeError(f"duplicate {generator} DSID×campaign DID: {key}")
        observed.add(key)
    expected = {(dsid, campaign) for dsid in TARGET_DSIDS[generator] for campaign in CAMPAIGNS.values()}
    if observed != expected:
        raise RuntimeError(
            f"{generator} source coverage differs: missing={sorted(expected-observed)}, "
            f"unexpected={sorted(observed-expected)}"
        )
    return parents


def catalog_parent_did(did: str, generator: str) -> list[dict[str, object]]:
    output = run("rucio", "list-files", "--csv", did)
    rows: list[dict[str, object]] = []
    for fields in csv.reader(output.splitlines()):
        if not fields or len(fields) < 5:
            continue
        scoped_name, guid, adler32, size_text, event_count = fields[:5]
        rows.append(
            {
                "did": did,
                "generator": generator,
                "sample_name": SAMPLE_NAMES[generator],
                "dsid": int(did.split(":", 1)[1].split(".")[2]),
                "campaign": CAMPAIGNS[
                    re.search(r"_s(4159|4162|4369)_", did).group(1)
                ],
                "etag": ETAGS[generator],
                "file_name": scoped_name.split(":", 1)[-1],
                "guid": guid,
                "adler32": adler32,
                "size_text": size_text,
                "catalog_event_count": int(event_count),
            }
        )
    if not rows:
        raise RuntimeError(f"Rucio returned no files for parent DID {did}")

    replica_output = run(
        "rucio",
        "list-file-replicas",
        "--pfns",
        "--protocols",
        "root",
        "--domain",
        "wan",
        did,
    )
    by_name: dict[str, list[str]] = {}
    for line in replica_output.splitlines():
        pfn = line.strip()
        if pfn.startswith("root://"):
            by_name.setdefault(pfn.rsplit("/", 1)[-1], []).append(pfn)
    file_names = {str(row["file_name"]) for row in rows}
    if file_names != set(by_name):
        missing = sorted(file_names - set(by_name))
        extra = sorted(set(by_name) - file_names)
        raise RuntimeError(
            f"{did}: file/replica mismatch; no PFN for {missing[:8]}, "
            f"unlisted PFNs {extra[:8]}"
        )

    for row in rows:
        replicas = by_name[str(row["file_name"])]
        preferred = sorted(
            replicas,
            key=lambda pfn: (
                10_000
                if "dcgftp.usatlas.bnl.gov" in pfn_host(pfn)
                else HOST_PRIORITY.index(pfn_host(pfn))
                if pfn_host(pfn) in HOST_PRIORITY
                else len(HOST_PRIORITY)
            ),
        )
        row["replica_count"] = len(replicas)
        row["selected_pfn"] = direct_pfn(preferred[0])
        row["selected_host"] = pfn_host(str(row["selected_pfn"]))
        row["all_pfns"] = ";".join(replicas)
        row["all_direct_pfns"] = ";".join(direct_pfn(pfn) for pfn in replicas)
    return rows


def read_sumweights(path: Path, dsids: set[int]) -> dict[tuple[int, str], str]:
    output: dict[tuple[int, str], str] = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) < 5 or not fields[0].isdigit():
            continue
        dsid = int(fields[0])
        if dsid not in dsids or fields[2] != "fullsim" or fields[3] != "NOSYS":
            continue
        key = (dsid, fields[1])
        if key in output:
            raise RuntimeError(f"duplicate NOSYS sumweight row for {key} in {path}")
        value = fields[4]
        if float(value) == 0.0:
            raise RuntimeError(f"zero NOSYS sumweight for {key} in {path}")
        output[key] = value
    return output


def read_pmg_xsections(path: Path) -> tuple[str, dict[tuple[int, str], tuple[list[str], str]]]:
    lines = path.read_text().splitlines()
    header = next((line for line in lines if line.startswith("dataset_number/I")), None)
    if header is None:
        raise RuntimeError(f"missing PMG column header in {path}")
    found: dict[tuple[int, str], tuple[list[str], str]] = {}
    for line in lines:
        fields = line.split()
        if len(fields) < 9 or not fields[0].isdigit():
            continue
        key = (int(fields[0]), fields[8])
        if key in found:
            raise RuntimeError(f"duplicate PMG row for DSID/e-tag {key} in {path}")
        found[key] = (fields, line)
    return header, found


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write empty catalogue: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    inputs = args.output_root / "inputs"
    audit = args.output_root / "audit"
    inputs.mkdir(parents=True, exist_ok=True)
    audit.mkdir(parents=True, exist_ok=True)
    outputs = [
        inputs / name
        for name in (
            "sherpa_files.csv",
            "madgraph_files.csv",
            "filelist.txt",
            "sherpa_filelist.txt",
            "madgraph_filelist.txt",
            "sum_of_weights.txt",
            "PMGxsecDB_mc23_qg.txt",
            "source_datasets.csv",
        )
    ]
    existing = [path for path in outputs if path.exists()]
    if existing and not args.overwrite:
        raise FileExistsError(
            "catalogue outputs already exist; pass --overwrite only after reviewing them: "
            + ", ".join(str(path) for path in existing)
        )

    task_files = {
        "sherpa": CAMPAIGN / "inputs" / "sherpa_task_dids.txt",
        "madgraph": CAMPAIGN / "inputs" / "madgraph_task_dids.txt",
    }
    dids = {
        generator: task_dids_to_parent_dids(path, generator)
        for generator, path in task_files.items()
    }
    all_rows: dict[str, list[dict[str, object]]] = {"sherpa": [], "madgraph": []}
    dataset_rows: list[dict[str, object]] = []
    for generator in ("sherpa", "madgraph"):
        for index, did in enumerate(dids[generator], start=1):
            rows = catalog_parent_did(did, generator)
            all_rows[generator].extend(rows)
            dataset_rows.append(
                {
                    "generator": generator,
                    "sample_name": SAMPLE_NAMES[generator],
                    "did": did,
                    "dsid": rows[0]["dsid"],
                    "campaign": rows[0]["campaign"],
                    "etag": rows[0]["etag"],
                    "files": len(rows),
                    "catalog_event_count": sum(int(row["catalog_event_count"]) for row in rows),
                    "replica_count": sum(int(row["replica_count"]) for row in rows),
                    "size_mb_approx": round(
                        sum(float(str(row["size_text"]).split()[0]) for row in rows), 3
                    ),
                }
            )
            print(
                f"catalogued {generator} parent {index}/{len(dids[generator])}: "
                f"{did} ({len(rows)} files)",
                flush=True,
            )

    for generator, rows in all_rows.items():
        names = [str(row["file_name"]) for row in rows]
        pfns = [str(row["selected_pfn"]) for row in rows]
        if len(names) != len(set(names)) or len(pfns) != len(set(pfns)):
            raise RuntimeError(f"duplicate file names or selected PFNs in {generator} catalog")
        write_csv(inputs / f"{generator}_files.csv", rows)
        (inputs / f"{generator}_filelist.txt").write_text(
            "".join(
                f"{row['dsid']} {row['campaign']} fullsim {row['selected_pfn']}\n"
                for row in sorted(rows, key=lambda row: (int(row["dsid"]), str(row["campaign"]), str(row["file_name"])))
            )
        )

    sumweights_a = read_sumweights(SUMWEIGHTS_A, TARGET_DSIDS["sherpa"] | TARGET_DSIDS["madgraph"])
    sumweights_b = read_sumweights(SUMWEIGHTS_B, TARGET_DSIDS["sherpa"] | TARGET_DSIDS["madgraph"])
    if sumweights_a != sumweights_b:
        raise RuntimeError("legacy and Run-3 metadata sumweight rows differ for the selected DSIDs")
    powheg_rows = read_sumweights(inputs / "powheg_sum_of_weights.txt", TARGET_DSIDS["powheg"])
    all_sumweights = {**sumweights_b, **powheg_rows}
    expected_sumkeys = {
        (dsid, campaign)
        for dsids in TARGET_DSIDS.values()
        for dsid in dsids
        for campaign in CAMPAIGNS.values()
    }
    if set(all_sumweights) != expected_sumkeys:
        raise RuntimeError(
            f"NOSYS sumweight coverage differs: missing={sorted(expected_sumkeys-set(all_sumweights))}, "
            f"unexpected={sorted(set(all_sumweights)-expected_sumkeys)}"
        )
    with (inputs / "sum_of_weights.txt").open("w") as stream:
        for dsid, campaign in sorted(all_sumweights, key=lambda item: (item[0], item[1])):
            stream.write(f"{dsid} {campaign} fullsim NOSYS {all_sumweights[(dsid, campaign)]}\n")

    header, pmg_rows = read_pmg_xsections(PMG_XSECTIONS)
    selected_xsec_lines = [header]
    xsec_manifest: dict[tuple[int, str], list[str]] = {}
    for generator, dsids in TARGET_DSIDS.items():
        etag = ETAGS[generator]
        for dsid in sorted(dsids):
            key = (dsid, etag)
            if key not in pmg_rows:
                raise RuntimeError(f"missing exact PMG x-section row for {key}")
            fields, line = pmg_rows[key]
            selected_xsec_lines.append(line)
            xsec_manifest[key] = fields
    (inputs / "PMGxsecDB_mc23_qg.txt").write_text("\n".join(selected_xsec_lines) + "\n")

    powheg_filelist = inputs / "powheg_filelist.txt"
    if not powheg_filelist.is_file():
        raise FileNotFoundError(f"missing reused Powheg filelist: {powheg_filelist}")
    sherpa_lines = (inputs / "sherpa_filelist.txt").read_text().splitlines()
    madgraph_lines = (inputs / "madgraph_filelist.txt").read_text().splitlines()
    powheg_lines = [line for line in powheg_filelist.read_text().splitlines() if line.strip()]
    combined = sherpa_lines + madgraph_lines + powheg_lines
    if len(combined) != len(set(combined)):
        raise RuntimeError("duplicate filelist lines across current Zll source catalogues")
    (inputs / "filelist.txt").write_text("\n".join(combined) + "\n")

    for row in dataset_rows:
        dsid = int(row["dsid"])
        xsec = xsec_manifest[(dsid, str(row["etag"]))]
        row["physics_short"] = xsec[1]
        row["xsec_pb"] = xsec[2]
        row["filter_efficiency"] = xsec[3]
        row["k_factor"] = xsec[4]
        row["generator_name"] = " ".join(xsec[7:-1])
        row["sumw_nosys"] = all_sumweights[(dsid, str(row["campaign"]))]
    write_csv(inputs / "source_datasets.csv", dataset_rows)

    for generator in ("sherpa", "madgraph"):
        rows = all_rows[generator]
        dataset_set = {str(row["did"]) for row in rows}
        expected = len(TARGET_DSIDS[generator]) * len(CAMPAIGNS)
        if len(dataset_set) != expected:
            raise RuntimeError(f"{generator} file catalogue covers {len(dataset_set)} parent DIDs, expected {expected}")

    summary = {
        "selection": "2LOSZ_L; Zll_pass_calibration_NOSYS",
        "catalog_method": "rucio list-files --csv and list-file-replicas --pfns --protocols root --domain wan",
        "task_did_files": {key: str(path) for key, path in task_files.items()},
        "task_did_counts": {
            key: len([line for line in path.read_text().splitlines() if line.strip()])
            for key, path in task_files.items()
        },
        "dataset_counts": {key: len(value) for key, value in dids.items()},
        "file_counts": {key: len(value) for key, value in all_rows.items()},
        "catalog_events": {
            key: sum(int(row["catalog_event_count"]) for row in value)
            for key, value in all_rows.items()
        },
        "filelist_counts": {"powheg_reused": len(powheg_lines), "combined": len(combined)},
        "selected_replica_hosts": {
            key: dict(Counter(str(row["selected_host"]) for row in value))
            for key, value in all_rows.items()
        },
        "sumweights_sources": {
            "sherpa_madgraph": str(SUMWEIGHTS_B),
            "legacy_crosscheck": str(SUMWEIGHTS_A),
            "powheg": str(inputs / "powheg_sum_of_weights.txt"),
        },
        "pmg_xsection_source": str(PMG_XSECTIONS),
        "pmg_xsection_sha256": sha256(PMG_XSECTIONS),
        "outputs": [str(path) for path in outputs],
    }
    (audit / "catalog_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
