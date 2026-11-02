#!/usr/bin/env python3
"""Join the supplied dataset list, PFN filelist, and Rucio parent-DID audit."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


DEFAULT_DATASET_LIST = Path("/data/leet/ntuples/sim_cali_ttbarSL_Zjets/datasets.txt")
DEFAULT_FILELIST = Path("/data/leet/ntuples/sim_cali_ttbarSL_Zjets/filelist.txt")
DEFAULT_PARENT_MAP = Path(
    "/data/leet/ntuples/sim_cali_ttbarSL_Zjets/filelist_parent_map.csv"
)
DEFAULT_OUT_DIR = Path(
    "/data/leet/FF/campaign_outputs/sim_cali_truthid_16_10/audit"
)

GENERATOR_MAP = {
    "PowhegPythia8EvtGen": (
        "Powheg+Pythia8",
        "Powheg",
        "Pythia8",
        "powheg_pythia8",
    ),
    "PhPy8EG_AZNLO_Zee": (
        "Powheg+Pythia8",
        "Powheg",
        "Pythia8",
        "powheg_pythia8",
    ),
    "PhPy8EG_AZNLO_Zmumu": (
        "Powheg+Pythia8",
        "Powheg",
        "Pythia8",
        "powheg_pythia8",
    ),
    "PhH7EG": ("Powheg+Herwig7", "Powheg", "Herwig7", "powheg_herwig7"),
    "MGPy8EG": ("MadGraph+Pythia8", "MadGraph", "Pythia8", "madgraph_pythia8"),
    "Sh": ("Sherpa", "Sherpa", "Sherpa", "sherpa"),
}

# Physics-process identity comes from the exact DSIDs. Selection regions such as
# 2LOSZ_L and 2LOSZ_X can also contain ttbar background samples.
TTBAR_DSIDS = {
    361106,
    361107,
    601414,
    601415,
    700661,
    700662,
    700809,
    700810,
}
ZLL_DSIDS = (
    {601189, 601190}
    | set(range(700320, 700326))
    | set(range(700786, 700792))
    | set(range(506193, 506199))
    | set(range(512198, 512201))
    | set(range(558480, 558510))
)

EXPECTED_CHAINS = (
    ("ttbar", "1LS_X", "Powheg+Pythia8", "Powheg", "Pythia8", "ttbar_powheg_pythia8"),
    ("ttbar", "1LS_X", "Powheg+Herwig7", "Powheg", "Herwig7", "ttbar_powheg_herwig7"),
    ("ttbar", "1LS_X", "Sherpa", "Sherpa", "Sherpa", "ttbar_sherpa"),
    ("Zll", "2LOSZ_L", "Sherpa", "Sherpa", "Sherpa", "zll_sherpa"),
    ("Zll", "2LOSZ_L", "Powheg+Pythia8", "Powheg", "Pythia8", "zll_powheg_pythia8"),
    ("Zll", "2LOSZ_L", "MadGraph+Pythia8", "MadGraph", "Pythia8", "zll_madgraph_pythia8"),
)


def read_dataset_rows(path: Path) -> list[dict[str, str]]:
    names = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if len(names) != len(set(names)):
        raise ValueError(f"duplicate dataset names in {path}")

    rows = []
    for name in names:
        match = re.fullmatch(
            r"user\.leet\.(?P<dsid>\d{6})\.(?P<generator>[^.]+)\.DAOD_PHYS\."
            r"(?P<production_tag>[^.]+)\.(?P<selection_tag>CNF_[^.]+)_output",
            name,
        )
        if not match:
            raise ValueError(f"cannot parse exact dataset DID: {name}")
        fields = match.groupdict()
        if fields["generator"] not in GENERATOR_MAP:
            raise ValueError(
                f"unmapped generator token {fields['generator']!r} in {name}"
            )

        selection_parts = fields["selection_tag"].split("_")
        if len(selection_parts) < 4 or selection_parts[0] != "CNF":
            raise ValueError(f"cannot parse selection tag in {name}")
        selection_region = "_".join(selection_parts[1:3])
        dsid = int(fields["dsid"])
        if dsid in TTBAR_DSIDS:
            topology = "ttbar"
        elif dsid in ZLL_DSIDS:
            topology = "Zll"
        else:
            raise ValueError(f"DSID {dsid} has no explicit physics-process mapping: {name}")

        if topology == "ttbar" and selection_region not in {"1LS_X", "2LOSZ_L", "2LOSZ_X"}:
            raise ValueError(f"unexpected selection region {selection_region!r} in {name}")
        if topology == "Zll" and selection_region not in {"2LOSZ_L", "2LOSZ_X"}:
            raise ValueError(f"unexpected selection region {selection_region!r} in {name}")

        label, hard_process, shower, generator_key = GENERATOR_MAP[fields["generator"]]
        rows.append(
            {
                "topology": topology,
                "sample_key": f"{topology.lower()}_{generator_key}",
                "generator_label": label,
                "hard_process_generator": hard_process,
                "shower_generator": shower,
                "DSID": fields["dsid"],
                "dataset_name": name,
                "production_tag": fields["production_tag"],
                "selection_region": selection_region,
                "selection_tag": fields["selection_tag"],
            }
        )
    return rows


def read_filelist(path: Path) -> tuple[list[str], Counter[str]]:
    pfns = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if len(pfns) != len(set(pfns)):
        duplicates = len(pfns) - len(set(pfns))
        raise ValueError(f"{duplicates} duplicate PFNs in {path}")
    task_counts: Counter[str] = Counter()
    for pfn in pfns:
        match = re.search(r"user\.leet\.(\d+)\._\d+\.output\.root$", pfn)
        if not match:
            raise ValueError(f"cannot extract task ID from PFN: {pfn}")
        task_counts[match.group(1)] += 1
    return pfns, task_counts


def join_parent_map(
    path: Path, dataset_names: set[str], filelist_task_counts: Counter[str]
) -> dict[str, dict[str, int]]:
    by_dataset: dict[str, dict[str, int]] = defaultdict(
        lambda: {"number_of_files": 0, "number_of_parent_dids": 0}
    )
    seen_tasks: set[str] = set()
    with path.open(newline="") as stream:
        for parent in csv.DictReader(stream):
            task_id = parent["task_id"]
            if task_id in seen_tasks:
                raise ValueError(f"duplicate task ID {task_id} in {path}")
            seen_tasks.add(task_id)
            if parent["query_status"] != "OK" or not parent["parent_name"]:
                raise ValueError(
                    f"parent-DID lookup is incomplete for task {task_id}: {parent}"
                )
            if int(parent["filelist_count"]) != filelist_task_counts.get(task_id, 0):
                raise ValueError(
                    f"task {task_id} count differs between PFN list and parent map"
                )

            matches = [
                name
                for name in dataset_names
                if parent["parent_name"].startswith(name + ".")
            ]
            if len(matches) != 1:
                raise ValueError(
                    f"task {task_id} parent DID maps to {len(matches)} exact dataset-list entries"
                )
            entry = by_dataset[matches[0]]
            entry["number_of_files"] += int(parent["filelist_count"])
            entry["number_of_parent_dids"] += 1

    if seen_tasks != set(filelist_task_counts):
        raise ValueError(
            "task IDs differ between PFN list and parent map: "
            f"only in PFN list={sorted(set(filelist_task_counts) - seen_tasks)}, "
            f"only in parent map={sorted(seen_tasks - set(filelist_task_counts))}"
        )
    return by_dataset


def write_csv(path: Path, rows: list[dict[str, object]], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset-list", type=Path, default=DEFAULT_DATASET_LIST)
    parser.add_argument("--filelist", type=Path, default=DEFAULT_FILELIST)
    parser.add_argument("--parent-map", type=Path, default=DEFAULT_PARENT_MAP)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args()

    manifest = read_dataset_rows(args.dataset_list)
    pfns, task_counts = read_filelist(args.filelist)
    file_counts = join_parent_map(
        args.parent_map,
        {row["dataset_name"] for row in manifest},
        task_counts,
    )

    for row in manifest:
        counts = file_counts.get(
            row["dataset_name"], {"number_of_files": 0, "number_of_parent_dids": 0}
        )
        row["number_of_files"] = counts["number_of_files"]
        row["number_of_parent_dids"] = counts["number_of_parent_dids"]
        row["filelist_source"] = str(args.filelist)
        row["dataset_list_source"] = str(args.dataset_list)
        row["coverage_status"] = (
            "PRESENT_IN_SUPPLIED_FILELIST"
            if counts["number_of_files"]
            else "IN_DATASET_LIST_NOT_IN_SUPPLIED_FILELIST"
        )
        row["notes"] = (
            "file count is from the supplied PFN list only; it is not a complete Rucio catalog count"
            if counts["number_of_files"]
            else "listed as an intended dataset, but no matching parent DID occurs in the supplied PFN list"
        )

    manifest_columns = [
        "topology",
        "sample_key",
        "generator_label",
        "hard_process_generator",
        "shower_generator",
        "DSID",
        "dataset_name",
        "production_tag",
        "number_of_files",
        "filelist_source",
        "selection_region",
        "selection_tag",
        "number_of_parent_dids",
        "dataset_list_source",
        "coverage_status",
        "notes",
    ]
    write_csv(args.dataset_list.parent / "sample_manifest.csv", manifest, manifest_columns)
    write_csv(args.out_dir / "sample_manifest.csv", manifest, manifest_columns)

    coverage = []
    for topology, selection_region, label, hard_process, shower, sample_key in EXPECTED_CHAINS:
        rows = [
            row
            for row in manifest
            if row["sample_key"] == sample_key
            and row["selection_region"] == selection_region
        ]
        file_rows = [row for row in rows if int(row["number_of_files"]) > 0]
        dsids = sorted({row["DSID"] for row in rows}, key=int)
        dataset_names = sorted(row["dataset_name"] for row in rows)
        production_tags = sorted({row["production_tag"] for row in rows})
        n_files = sum(int(row["number_of_files"]) for row in rows)
        if not rows:
            status = "MISSING_FROM_DATASET_LIST_AND_FILELIST"
        elif n_files == 0:
            status = "MISSING_FROM_SUPPLIED_FILELIST"
        elif len(file_rows) < len(rows):
            status = "PARTIAL_DATASET_LIST_COVERAGE"
        else:
            status = "PRESENT_IN_SUPPLIED_FILELIST_COMPLETENESS_UNVERIFIED"
        coverage.append(
            {
                "topology": topology,
                "selection_region": selection_region,
                "sample_key": sample_key,
                "generator_label": label,
                "hard_process_generator": hard_process,
                "shower_generator": shower,
                "dataset_count_in_manifest": len(rows),
                "dataset_rows_with_files": len(file_rows),
                "DSIDs_in_manifest": ";".join(dsids),
                "production_tags": ";".join(production_tags),
                "number_of_files_in_supplied_filelist": n_files,
                "dataset_names": ";".join(dataset_names),
                "coverage_status": status,
                "notes": (
                    "Counts describe only the supplied one-column PFN list."
                    if rows
                    else "No dataset row with this topology/generator combination exists in datasets.txt."
                ),
            }
        )

    coverage_columns = [
        "topology",
        "selection_region",
        "sample_key",
        "generator_label",
        "hard_process_generator",
        "shower_generator",
        "dataset_count_in_manifest",
        "dataset_rows_with_files",
        "DSIDs_in_manifest",
        "production_tags",
        "number_of_files_in_supplied_filelist",
        "dataset_names",
        "coverage_status",
        "notes",
    ]
    write_csv(args.out_dir / "sample_chain_coverage.csv", coverage, coverage_columns)

    print(f"PFNs: {len(pfns)} unique files across {len(task_counts)} task IDs")
    print(
        f"Manifest: {args.dataset_list.parent / 'sample_manifest.csv'} "
        f"({len(manifest)} dataset rows)"
    )
    print(f"Coverage: {args.out_dir / 'sample_chain_coverage.csv'} ({len(coverage)} expected chains)")


if __name__ == "__main__":
    main()
