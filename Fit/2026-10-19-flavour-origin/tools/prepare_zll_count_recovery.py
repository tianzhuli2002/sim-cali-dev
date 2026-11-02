#!/usr/bin/env python3
"""Prepare an isolated FastFrames rerun for missing Run-3 Zll count shards."""

from __future__ import annotations

import csv
import argparse
from pathlib import Path

import yaml


REPO = Path(__file__).resolve().parents[3]
CAMPAIGN = Path(__file__).resolve().parents[1]
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10")
OLD_CAMPAIGN = REPO / "Fit/2026-10-17-topology-qg"
OLD_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10")
COUNT_CONFIG = CAMPAIGN / "configs/ZllQGTruthSummaryCounts_SherpaRecovery.yml"
BATCH_CONFIG = CAMPAIGN / "configs/batch_zll_qg_counts_sherpa_recovery.yml"
SOURCE_MANIFEST = CAMPAIGN / "ZLL_SOURCE_MANIFEST.csv"
SHARD_MANIFEST = CAMPAIGN / "ZLL_COUNT_RECOVERY_SHARDS.csv"
GENERATORS = {
    "powheg": "Zll_QG_PowhegPythia8",
    "sherpa": "Zll_QG_Sherpa",
    "madgraph": "Zll_QG_MadGraphPythia8",
}
EXPECTED_JOBS = 200


def shard_path(directory: Path, sample: str, index: int) -> Path:
    return directory / f"{sample}_Njobs_{EXPECTED_JOBS}_jobIndex_{index}.root"


def existing_indices(directory: Path, sample: str) -> set[int]:
    indices: set[int] = set()
    for path in directory.glob(f"{sample}_Njobs_{EXPECTED_JOBS}_jobIndex_*.root"):
        try:
            index = int(path.stem.rsplit("_", 1)[1])
        except ValueError as error:
            raise ValueError(f"cannot decode exact job index from {path}") from error
        if index in indices:
            raise ValueError(f"duplicate {sample} count shard index {index} in {directory}")
        if path.stat().st_size == 0:
            raise ValueError(f"zero-byte existing count shard: {path}")
        indices.add(index)
    return indices


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--extra-sherpa-index",
        type=int,
        action="append",
        default=[],
        help="rerun an existing Sherpa count shard whose entry count fails weighted-shard closure",
    )
    args = parser.parse_args()
    old_count_dir = OLD_OUTPUT / "histograms_unweighted"
    recovery_shard_dir = OUTPUT / "zll_count_recovery/shards"
    recovery_shard_dir.mkdir(parents=True, exist_ok=True)
    expected = set(range(EXPECTED_JOBS))

    inventories = {}
    for generator, sample in GENERATORS.items():
        found = existing_indices(old_count_dir, sample)
        inventories[generator] = found
        if generator != "sherpa" and found != expected:
            missing = sorted(expected - found)
            extra = sorted(found - expected)
            raise ValueError(
                f"{generator} count shards are not complete: missing={missing}, extra={extra}"
            )

    missing_sherpa = sorted(expected - inventories["sherpa"])
    if any(index < 0 or index >= EXPECTED_JOBS for index in args.extra_sherpa_index):
        raise ValueError(f"extra Sherpa recovery indices must be within 0–{EXPECTED_JOBS - 1}")
    extra_sherpa = sorted(set(args.extra_sherpa_index) - set(missing_sherpa))
    unexpected_sherpa = sorted(inventories["sherpa"] - expected)
    if unexpected_sherpa:
        raise ValueError(f"unexpected Sherpa count shard indices: {unexpected_sherpa}")
    recover_sherpa = sorted(set(missing_sherpa) | set(args.extra_sherpa_index))
    if not recover_sherpa:
        raise ValueError("Sherpa count shards are already complete; no recovery is needed")

    base = yaml.safe_load(
        (OLD_CAMPAIGN / "configs/ZllQGTruthSummaryCounts.yml").read_text()
    )
    base["general"]["output_path_histograms"] = str(recovery_shard_dir)
    # The count pass is unweighted by construction in this existing config.
    COUNT_CONFIG.parent.mkdir(parents=True, exist_ok=True)
    COUNT_CONFIG.write_text(yaml.safe_dump(base, sort_keys=False, width=120))

    BATCH_CONFIG.write_text(
        yaml.safe_dump(
            {
                "general": {
                    "fastframes_path": "/home/leet/FF",
                    "fastframes_config": str(COUNT_CONFIG),
                    "custom_class_path": str(OLD_OUTPUT / "custom_class"),
                    "samples_to_run": "Zll_QG_Sherpa",
                    "split_n_jobs": 1,
                    "step": "h",
                    "system": "condor",
                    "timestamp": True,
                    "statanalysis_version": "0.8.0",
                    "dry_run": True,
                },
                "condor": {"chicago": True, "flavour": "long", "memory": "16GB"},
                "rucio": {"setup": True},
                "kerberos": {"remote_eos_access": False},
                "samples": [{"name": "Zll_QG_Sherpa", "split_n_jobs": EXPECTED_JOBS}],
            },
            sort_keys=False,
            width=120,
        )
    )

    weighted_sources = list(csv.DictReader((OLD_CAMPAIGN / "inputs/zll_full_sources.csv").open(newline="")))
    with SOURCE_MANIFEST.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=weighted_sources[0].keys())
        writer.writeheader()
        for source in weighted_sources:
            sample = GENERATORS[source["generator"]]
            source["count_root"] = str(OUTPUT / "histograms/zll_counts" / f"{sample}.root")
            writer.writerow(source)

    with SHARD_MANIFEST.open("w", newline="") as stream:
        fields = ["generator", "job_index", "shard_status", "count_shard_root"]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for generator, sample in GENERATORS.items():
            for index in range(EXPECTED_JOBS):
                recovered = generator == "sherpa" and index in recover_sherpa
                status = "EXISTING_VALIDATED"
                if generator == "sherpa" and index in missing_sherpa:
                    status = "RECOVERY_REQUIRED"
                elif generator == "sherpa" and index in recover_sherpa:
                    status = "RECOVERY_REQUIRED_ENTRY_MISMATCH"
                writer.writerow(
                    {
                        "generator": generator,
                        "job_index": index,
                        "shard_status": status,
                        "count_shard_root": str(
                            shard_path(recovery_shard_dir, sample, index)
                            if recovered
                            else shard_path(old_count_dir, sample, index)
                        ),
                    }
                )

    print(f"missing Sherpa count indices: {','.join(map(str, missing_sherpa))}")
    print(f"additional Sherpa count indices to repair: {','.join(map(str, extra_sherpa))}")
    print(f"Sherpa recovery indices: {','.join(map(str, recover_sherpa))}")
    print(f"count config: {COUNT_CONFIG}")
    print(f"batch config: {BATCH_CONFIG}")
    print(f"source manifest: {SOURCE_MANIFEST}")
    print(f"shard manifest: {SHARD_MANIFEST}")


if __name__ == "__main__":
    main()
