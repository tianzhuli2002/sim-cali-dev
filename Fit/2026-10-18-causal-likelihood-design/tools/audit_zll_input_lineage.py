#!/usr/bin/env python3
"""Audit configured Zll generator inputs against staged fit ROOT files."""

from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

import yaml


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
REPO = Path(__file__).resolve().parents[3]
METADATA = Path("/home/leet/FF/metadata_sim_cali_Z_jets_2_8")
POWHEG_CAMPAIGN = REPO / "Fit/2026-10-16-corrected-sherpa-closure"
POWHEG_INPUTS = POWHEG_CAMPAIGN / "inputs/powheg_2loszl"
POWHEG_RESULTS = POWHEG_CAMPAIGN / "results"
POSTPROCESS = REPO / "Postprocess/configs/postprocess_16_10.yml"
FASTFRAMES = REPO / "FastFramesConfig/ZllCalibration.yml"
POWHEG_FASTFRAMES = (
    POWHEG_CAMPAIGN / "configs/ZllCalibrationGN2NominalPowheg.yml"
)
PROVENANCE = RESULTS / "ZLL_PROVENANCE_AUDIT.csv"
LINEAGE = RESULTS / "ZLL_INPUT_LINEAGE.csv"

GENERATOR_RULES = {
    "Sherpa": ("Zll_Z_jets_Sherpa_", "Sherpa", "e8514/p7017"),
    "MadGraph": ("Zll_Z_jets_MadGraph_", "MadGraph+Pythia8", "e8575/p7017"),
    "Powheg": ("Zll_Z_jets_Powheg_Pythia", "Powheg+Pythia8", "e8514/p7266"),
}
RUN3_CAMPAIGNS = {"mc23a", "mc23d", "mc23e"}
PROVENANCE_FIELDS = (
    "fastframes_config",
    "fastframes_input_filelist",
    "fastframes_output_path",
    "configured_dsids",
    "configured_campaigns",
    "configured_selection",
    "per_file_sumweights_audit",
    "per_file_sumweights_rows",
    "sumweights_scope",
    "postprocess_expected_output_root",
    "fit_histo_path",
    "lineage_status",
    "prior_fit_baseline_input_path",
    "prior_fit_baseline_bytes",
    "prior_fit_baseline_sha256",
    "prior_fit_baseline_match",
)


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_csv_atomic(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def file_metadata(path: Path) -> tuple[str, str, str]:
    if not path.exists():
        return "MISSING", "", ""
    stat = path.stat()
    return (
        str(stat.st_size),
        str(int(stat.st_mtime)),
        str(path.resolve()),
    )


def load_metadata_summary(dsids: set[str]) -> tuple[int, int, float]:
    file_pfns: list[str] = []
    for line in (METADATA / "filelist.txt").open(errors="replace"):
        fields = line.split()
        if len(fields) >= 4 and fields[0] in dsids and fields[1] in RUN3_CAMPAIGNS:
            if fields[2] != "fullsim":
                raise RuntimeError(f"Unexpected simulation type in {line.rstrip()}")
            file_pfns.append(fields[3])
    if len(set(file_pfns)) != len(file_pfns):
        raise RuntimeError("Duplicate PFNs in filtered Sherpa/MadGraph filelist")

    sum_rows = 0
    sum_nosys = 0.0
    for line in (METADATA / "sum_of_weights.txt").open(errors="replace"):
        fields = line.split()
        if (len(fields) >= 5 and fields[0] in dsids and fields[1] in RUN3_CAMPAIGNS
                and fields[3] == "NOSYS"):
            value = float(fields[4])
            if not math.isfinite(value):
                raise RuntimeError(f"Non-finite NOSYS sum of weights: {line.rstrip()}")
            sum_rows += 1
            sum_nosys += value
    return len(file_pfns), sum_rows, sum_nosys


def run3_shards(output_root: Path, generator: str) -> tuple[str, str]:
    prefix = "Zll_Z_jets_Sherpa_" if generator == "Sherpa" else "Zll_Z_jets_MadGraph_"
    by_year: dict[str, list[tuple[int, int]]] = defaultdict(list)
    pattern = re.compile(r"(2022|2023|2024)_Njobs_(\d+)_jobIndex_(\d+)\.root$")
    for path in output_root.glob(prefix + "*_Njobs_*_jobIndex_*.root"):
        match = pattern.search(path.name)
        if match:
            year, jobs, index = match.groups()
            by_year[year].append((int(jobs), int(index)))
    if set(by_year) != {"2022", "2023", "2024"}:
        raise RuntimeError(f"Incomplete {generator} Run-3 shard years: {sorted(by_year)}")
    details = []
    total = 0
    for year in ("2022", "2023", "2024"):
        jobs = {entry[0] for entry in by_year[year]}
        indices = sorted(entry[1] for entry in by_year[year])
        if jobs != {200} or indices != list(range(200)):
            raise RuntimeError(
                f"Incomplete {generator} {year} FastFrames shard family: "
                f"jobs={sorted(jobs)}, shard_count={len(indices)}"
            )
        details.append(f"{year}:0–199 (200)")
        total += len(indices)
    return str(total), "; ".join(details)


def load_powheg_summary() -> dict[str, str]:
    filelist = POWHEG_INPUTS / "filelist.txt"
    files_csv = POWHEG_INPUTS / "files.csv"
    sums = POWHEG_INPUTS / "sum_of_weights.txt"
    per_file_path = POWHEG_RESULTS / "POWHEG_NOSYS_PER_FILE.csv"
    shard_audit = POWHEG_RESULTS / "POWHEG_FINAL_SHARD_AUDIT.csv"

    filelist_rows = [line.split() for line in filelist.open() if line.strip()]
    if any(len(row) < 4 or row[2] != "fullsim" for row in filelist_rows):
        raise RuntimeError("Powheg FastFrames filelist contains malformed or non-fullsim entries")
    pfns = [row[3] for row in filelist_rows]
    catalog = read_csv(files_csv)
    per_file = read_csv(per_file_path)
    aggregate_rows = [line.split() for line in sums.open() if line.strip()]
    if not (len(pfns) == len(catalog) == len(per_file) == 6090):
        raise RuntimeError(
            f"Powheg file lineage row mismatch: filelist={len(pfns)}, "
            f"files.csv={len(catalog)}, per-file NOSYS={len(per_file)}"
        )
    if len(set(pfns)) != 6090:
        raise RuntimeError("Powheg FastFrames filelist contains duplicate PFNs")
    if set(pfns) != {row["selected_pfn"] for row in catalog}:
        raise RuntimeError("Powheg filelist PFNs differ from the selected Rucio catalog PFNs")
    if set(pfns) != {row["pfn"] for row in per_file}:
        raise RuntimeError("Powheg filelist PFNs differ from the per-file NOSYS audit")
    dids = sorted({row["did"] for row in catalog})
    channels = sorted({row["channel"] for row in catalog})
    if {row["dsid"] for row in catalog} != {"601189", "601190"}:
        raise RuntimeError("Powheg Rucio catalog DSIDs differ from the configured sample")
    if {row["campaign"] for row in catalog} != RUN3_CAMPAIGNS:
        raise RuntimeError("Powheg Rucio catalog campaigns differ from the configured sample")
    if len(dids) != 6 or channels != ["ee", "mumu"]:
        raise RuntimeError(f"Unexpected Powheg DID/channel inventory: {len(dids)} {channels}")
    if not all("CNF_2LOSZ_L_" in did for did in dids):
        raise RuntimeError("Powheg catalog includes a DID outside the 2LOSZ_L selection")
    if len(aggregate_rows) != 6 or any(row[3] != "NOSYS" for row in aggregate_rows):
        raise RuntimeError("Powheg sum_of_weights.txt is not six aggregate NOSYS rows")

    per_file_sum = sum(float(row["nosys"]) for row in per_file)
    aggregate_sum = sum(float(row[4]) for row in aggregate_rows)
    if not math.isclose(per_file_sum, aggregate_sum, rel_tol=1e-12, abs_tol=1e-6):
        raise RuntimeError(
            f"Powheg per-file/aggregate NOSYS sums do not close: "
            f"{per_file_sum} vs {aggregate_sum}"
        )
    per_file_groups: dict[tuple[str, str], float] = defaultdict(float)
    for row in per_file:
        per_file_groups[(row["dsid"], row["campaign"])] += float(row["nosys"])
    for row in aggregate_rows:
        key = (row[0], row[1])
        if key not in per_file_groups or not math.isclose(
            per_file_groups[key], float(row[4]), rel_tol=1e-12, abs_tol=1e-6
        ):
            raise RuntimeError(f"Powheg per-file NOSYS does not close for {key}")
    if len(per_file_groups) != 6:
        raise RuntimeError(f"Unexpected Powheg per-file DSID×campaign groups: {len(per_file_groups)}")

    chunks = read_csv(shard_audit)
    indices = sorted(int(row["index"]) for row in chunks)
    if indices != list(range(200)):
        raise RuntimeError(f"Powheg shard audit is incomplete: {indices[:3]}…{indices[-3:]}")

    did_tags = sorted({
        match.group(0)
        for row in catalog
        for match in [re.search(r"e\d+_s\d+_r\d+_p\d+", row["did"])]
        if match
    })
    return {
        "filelist": str(filelist),
        "filelist_rows": str(len(pfns)),
        "did_count": str(len(dids)),
        "dids": " | ".join(dids),
        "channels": ",".join(channels),
        "campaigns": ",".join(sorted({row["campaign"] for row in catalog})),
        "tags": ",".join(did_tags),
        "sumweights": str(sums),
        "sumweights_rows": str(len(aggregate_rows)),
        "sumweights_total": f"{aggregate_sum:.17g}",
        "sumweights_scope": "six aggregate NOSYS rows by DSID×campaign; per-file values audited separately",
        "per_file_audit": str(per_file_path),
        "per_file_rows": str(len(per_file)),
        "shard_audit": str(shard_audit),
        "shard_count": str(len(chunks)),
        "shard_indices": "0–199",
        "did_status": "6,090 selected PFNs map exactly to six Rucio DIDs; ee and mumu; 2LOSZ_L in the DID names",
        "sumweights_status": "6,090 per-file NOSYS values close to the six aggregate FastFrames input rows",
        "merge_status": "200 FastFrames shards are present and shard-audited; no archived manifest/hash closure links these shards to the merged all and splitByPt ROOTs",
    }


def main() -> None:
    provenance = read_csv(PROVENANCE)
    ff = yaml.safe_load(FASTFRAMES.read_text())
    powheg_ff = yaml.safe_load(POWHEG_FASTFRAMES.read_text())
    post = yaml.safe_load(POSTPROCESS.read_text())
    post_root = Path(post["output_root"])
    merge_cfg = post["jobs"]["merge"]["zll"]
    fit_config = Path(
        "/data/leet/FF/campaign_outputs/sim_cali_fit_18_10_causal/"
        "zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_0p75/trex/configs/"
        "config_SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_0p75.config"
    )
    match = re.search(r"^\s*HistoPath:\s*(.+?)\s*$", fit_config.read_text(), re.MULTILINE)
    if not match:
        raise RuntimeError(f"HistoPath is missing from generated fit config: {fit_config}")
    fit_histo_path = match.group(1)

    powheg = load_powheg_summary()
    configured_samples = ff["samples"]
    configs: dict[str, dict] = {}
    root_rows = []
    for generator, (prefix, label, tags) in GENERATOR_RULES.items():
        if generator == "Powheg":
            cfg = powheg_ff
            configured_dsids = {str(value) for value in cfg["samples"][0]["dsids"]}
            configured_campaigns = set(cfg["samples"][0]["campaigns"])
            selection = cfg["samples"][0]["selection_suffix"]
            filelist_rows = int(powheg["filelist_rows"])
            sum_rows = int(powheg["sumweights_rows"])
            sum_total = float(powheg["sumweights_total"])
            input_filelist = Path(powheg["filelist"])
            sumweights = Path(powheg["sumweights"])
            file_count = filelist_rows
            sum_scope = powheg["sumweights_scope"]
            per_file_audit = powheg["per_file_audit"]
            per_file_rows = powheg["per_file_rows"]
            did_status = powheg["did_status"]
            sum_status = powheg["sumweights_status"]
            fastframes_output = Path(cfg["general"]["output_path_histograms"])
            configured_campaigns_text = ",".join(sorted(configured_campaigns))
            configured_dsids_text = ",".join(sorted(configured_dsids, key=int))
            catalog_dids = powheg["dids"]
            catalog_tags = powheg["tags"]
        else:
            samples = [
                sample for sample in configured_samples
                if sample.get("name", "").startswith(prefix)
                and sample.get("campaigns", [""])[0] in RUN3_CAMPAIGNS
            ]
            if len(samples) != 3:
                raise RuntimeError(f"Expected three Run-3 FastFrames samples for {generator}")
            configured_dsids = {
                str(dsid) for sample in samples for dsid in sample.get("dsids", [])
            }
            configured_campaigns = {
                camp for sample in samples for camp in sample.get("campaigns", [])
            }
            selections = {sample.get("selection_suffix", "") for sample in samples}
            if len(selections) != 1:
                raise RuntimeError(f"Inconsistent {generator} selection suffixes")
            selection = next(iter(selections))
            file_count, sum_rows, sum_total = load_metadata_summary(configured_dsids)
            input_filelist = Path(ff["general"]["input_filelist_path"])
            sumweights = Path(ff["general"]["input_sumweights_path"])
            sum_scope = "filtered aggregate NOSYS rows by DSID×campaign; no per-file audit"
            per_file_audit = ""
            per_file_rows = ""
            did_status = (
                "filtered PFNs retain DSID/campaign/fullsim but no DID; exact DIDs are not linked to the merged ROOT"
            )
            sum_status = (
                "filtered metadata sum-of-weights groups are available; no recorded manifest links them to this merge"
            )
            fastframes_output = Path(ff["general"]["output_path_histograms"])
            shard_count, shard_indices = run3_shards(fastframes_output, generator)
            configured_campaigns_text = ",".join(sorted(configured_campaigns))
            configured_dsids_text = ",".join(sorted(configured_dsids, key=int))
            catalog_dids = "not retained in the metadata filelist"
            catalog_tags = tags
        configs[generator] = {
            "prefix": prefix,
            "label": label,
            "tags": tags,
            "dsids": configured_dsids,
            "campaigns": configured_campaigns,
            "selection": selection,
        }

        sample_file = {
            "Sherpa": "Zll_Z_jets_Sherpa_run3.root",
            "MadGraph": "Zll_Z_jets_MadGraph_run3.root",
            "Powheg": "Zll_Z_jets_Powheg_Pythia_run3.root",
        }[generator]
        by_stage = {
            row["input_stage"]: row for row in provenance
            if row["sample_file"] == sample_file
        }
        if set(by_stage) != {"all", "splitByPt"}:
            raise RuntimeError(f"Expected all/splitByPt provenance rows for {generator}")
        all_path = Path(by_stage["all"]["exact_source_path"])
        split_path = Path(by_stage["splitByPt"]["exact_source_path"])
        all_size, all_mtime, all_resolved = file_metadata(all_path)
        split_size, split_mtime, split_resolved = file_metadata(split_path)
        if "source_dir" not in merge_cfg:
            raise RuntimeError("Postprocess Zll merge source_dir is missing")
        powheg_override = merge_cfg["outputs"][sample_file].get("source_dir")
        expected_merge_source = Path(powheg_override or merge_cfg["source_dir"])

        if generator == "Powheg":
            lineage_status = (
                "Partial: exact 2LOSZ_L PFN→DID and per-file sumw audit closes; 200 shards are audited, "
                "but no archived shard→merged-ROOT manifest/hash closure is available."
            )
            catalog_file_count = powheg["filelist_rows"]
            catalog_group_count = powheg["sumweights_rows"]
            catalog_sum = powheg["sumweights_total"]
            metadata_filelist = str(input_filelist)
            metadata_sumweights = str(sumweights)
            input_selection_channel = "2LOSZ_L; configured ee/mumu event selection"
            exact_lineage = powheg["merge_status"]
            sum_provenance = (
                "six aggregate DSID×campaign NOSYS rows; 6,090 per-file NOSYS values are in "
                "POWHEG_NOSYS_PER_FILE.csv and close to the aggregate"
            )
        else:
            catalog_file_count = str(file_count)
            catalog_group_count = str(sum_rows)
            catalog_sum = f"{sum_total:.17g}"
            metadata_filelist = str(input_filelist)
            metadata_sumweights = str(sumweights)
            input_selection_channel = "configured ee/mumu selection; exact input DIDs are not retained"
            exact_lineage = (
                f"Postprocess config expects output_root={post_root}; the fit overlay's all ROOT resolves to "
                f"{all_resolved}, while splitByPt resolves to {split_resolved}. No manifest links the "
                "declared FastFrames shards/all parent to this split ROOT."
            )
            sum_provenance = (
                "filtered aggregate NOSYS DSID×campaign rows from broad FastFrames metadata; "
                "not an exact per-file or merged-ROOT lineage"
            )
            lineage_status = (
                "Partial: current config and source metadata identify the configured DSIDs, campaigns and "
                "selection; the staged all-root aliases resolve to 1_10 and split ROOTs to 16_10, "
                "with no archived all→split input manifest."
            )

        for stage, path, size, mtime, resolved in (
            ("all", all_path, all_size, all_mtime, all_resolved),
            ("splitByPt", split_path, split_size, split_mtime, split_resolved),
        ):
            existing_row = by_stage[stage]
            root_rows.append({
                "generator": generator,
                "fit_role": "nominal" if generator == "Sherpa" else "alternative",
                "sample_file": sample_file,
                "input_stage": stage,
                "selection_channel": input_selection_channel,
                "dsids": configured_dsids_text,
                "campaigns": configured_campaigns_text,
                "production_tags": catalog_tags,
                "exact_dids": catalog_dids,
                "fastframes_config": str(POWHEG_FASTFRAMES if generator == "Powheg" else FASTFRAMES),
                "fastframes_filelist": str(input_filelist),
                "fastframes_filelist_rows": str(file_count),
                "sumweights_file": str(sumweights),
                "sumweights_rows": str(sum_rows),
                "sumweights_scope": sum_scope,
                "sumweights_total_NOSYS": f"{sum_total:.17g}",
                "per_file_sumweights_audit": per_file_audit,
                "per_file_sumweights_rows": per_file_rows,
                "fastframes_output_root": str(fastframes_output),
                "fastframes_shard_count": powheg["shard_count"] if generator == "Powheg" else shard_count,
                "fastframes_shard_indices": powheg["shard_indices"] if generator == "Powheg" else shard_indices,
                "postprocess_config": str(POSTPROCESS),
                "postprocess_expected_output_root": str(post_root),
                "postprocess_merge_source_dir": str(expected_merge_source),
                "postprocess_merge_input_name": sample_file,
                "staged_root_path": str(path),
                "staged_root_resolved_path": resolved,
                "staged_root_bytes": size,
                "staged_root_mtime_epoch": mtime,
                "staged_root_sha256_recorded": existing_row["sha256_split_only"],
                "staged_root_sha256_evidence": (
                    "existing ZLL_PROVENANCE_AUDIT.csv value; not recomputed in this audit"
                    if existing_row["sha256_split_only"] else "not recorded"
                ),
                "fit_histo_path": fit_histo_path,
                "did_status": did_status,
                "sumweights_status": sum_status,
                "merge_manifest_status": exact_lineage,
                "lineage_status": lineage_status,
            })

        for row in provenance:
            if row["sample_file"] != sample_file:
                continue
            stage = row["input_stage"]
            row.update({
                "production_note": f"{label}; DSIDs {configured_dsids_text}; {configured_campaigns_text}; {catalog_tags}",
                "sumweights_provenance": sum_provenance,
                "catalog_dsids": configured_dsids_text,
                "catalog_campaigns": configured_campaigns_text,
                "production_tags": catalog_tags,
                "catalog_file_count": catalog_file_count,
                "catalog_nosys_group_count": catalog_group_count,
                "catalog_nosys_sum_of_weights": catalog_sum,
                "metadata_filelist": metadata_filelist,
                "metadata_sum_of_weights": metadata_sumweights,
                "did_linkage_status": did_status,
                "merged_root_provenance_status": exact_lineage,
                "fastframes_config": str(POWHEG_FASTFRAMES if generator == "Powheg" else FASTFRAMES),
                "fastframes_input_filelist": str(input_filelist),
                "fastframes_output_path": str(fastframes_output),
                "configured_dsids": configured_dsids_text,
                "configured_campaigns": configured_campaigns_text,
                "configured_selection": selection,
                "per_file_sumweights_audit": per_file_audit,
                "per_file_sumweights_rows": per_file_rows,
                "sumweights_scope": sum_scope,
                "postprocess_expected_output_root": str(post_root),
                "fit_histo_path": fit_histo_path,
                "lineage_status": lineage_status,
            })

    if len(configs["Sherpa"]["dsids"]) != 12:
        raise RuntimeError("Sherpa FastFrames sample inventory is not the configured 12 DSIDs")
    if len(configs["MadGraph"]["dsids"]) != 30:
        raise RuntimeError("MadGraph FastFrames sample inventory is not the configured 30 DSIDs")

    baseline_path = POWHEG_RESULTS / "POWHEG_FIT_BASELINE_INPUTS.csv"
    baseline = {row["sample_file"]: row for row in read_csv(baseline_path)}
    for row in provenance:
        reference = baseline.get(row["sample_file"]) if row["input_stage"] == "splitByPt" else None
        if reference is None:
            row.update({
                "prior_fit_baseline_input_path": "",
                "prior_fit_baseline_bytes": "",
                "prior_fit_baseline_sha256": "",
                "prior_fit_baseline_match": "no baseline entry",
            })
            continue
        path_match = row["exact_source_path"] == reference["source"]
        bytes_match = row["source_bytes"] == reference["size_bytes"]
        hash_match = row["sha256_split_only"] == reference["sha256"]
        row.update({
            "prior_fit_baseline_input_path": reference["source"],
            "prior_fit_baseline_bytes": reference["size_bytes"],
            "prior_fit_baseline_sha256": reference["sha256"],
            "prior_fit_baseline_match": (
                "path+bytes+recorded SHA256 match" if path_match and bytes_match and hash_match
                else f"mismatch:path={path_match},bytes={bytes_match},sha256={hash_match}"
            ),
        })

    provenance_fields = list(provenance[0])
    for field in PROVENANCE_FIELDS:
        if field not in provenance_fields:
            provenance_fields.append(field)
    write_csv_atomic(PROVENANCE, provenance_fields, provenance)

    # One row per generator and ROOT stage makes the lineage auditable without
    # reading or rewriting ROOT payloads.
    lineage_fields = list(root_rows[0])
    write_csv_atomic(LINEAGE, lineage_fields, root_rows)
    print(f"Updated {PROVENANCE}")
    print(f"Wrote {LINEAGE} ({len(root_rows)} observed generator/stage rows)")
    print("Powheg PFN/DID and per-file/aggregate NOSYS checks passed.")


if __name__ == "__main__":
    main()
