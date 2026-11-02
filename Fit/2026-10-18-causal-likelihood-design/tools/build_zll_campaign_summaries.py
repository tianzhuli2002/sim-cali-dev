#!/usr/bin/env python3
"""Build compact Zll source-yield and provenance summaries from audited tables."""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
METADATA = Path("/home/leet/FF/metadata_sim_cali_Z_jets_2_8")
POWHEG_INPUTS = Path(
    "/home/leet/FF/sim_cali_test/Fit/2026-10-16-corrected-sherpa-closure/inputs/powheg_2loszl"
)
PROVENANCE = RESULTS / "ZLL_PROVENANCE_AUDIT.csv"
COUNTERFACTUAL = RESULTS / "ZLL_BCL_COUNTERFACTUAL.csv"
RESIDUAL = RESULTS / "ZLL_RESIDUAL_AT_TRUTH.csv"
OUTPUTS = (
    RESULTS / "ZLL_BCL_COUNTERFACTUAL_ALL_PT.csv",
    RESULTS / "ZLL_SYMMETRIC_YIELD_AUDIT.csv",
)
GENERATOR_METADATA = {
    "Sherpa": {
        "dsids": ",".join(str(value) for value in range(700786, 700798)),
        "campaigns": "mc23a,mc23d,mc23e",
        "production_tags": "e8514/p7017",
        "metadata_dsids": {str(value) for value in range(700786, 700798)},
    },
    "MadGraph": {
        "dsids": ",".join(str(value) for value in range(558480, 558510)),
        "campaigns": "mc23a,mc23d,mc23e",
        "production_tags": "e8575/p7017",
        "metadata_dsids": {str(value) for value in range(558480, 558510)},
    },
    "Powheg": {
        "dsids": "601189,601190",
        "campaigns": "mc23a,mc23d,mc23e",
        "production_tags": "e8514/p7266",
        "metadata_dsids": {"601189", "601190"},
        "metadata_filelist": POWHEG_INPUTS / "filelist.txt",
        "metadata_sum_of_weights": POWHEG_INPUTS / "sum_of_weights.txt",
    },
}


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required audited table is missing: {path}")
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Required audited table is empty: {path}")
    return rows


def write_new(path: Path, rows: list[dict]) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite campaign summary: {path}")
    if not rows:
        raise RuntimeError(f"Refusing to write empty campaign summary: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def catalog_summary(generator: str) -> tuple[int, int, float]:
    item = GENERATOR_METADATA[generator]
    dsids = item["metadata_dsids"]
    campaigns = set(item["campaigns"].split(","))
    filelist = item.get("metadata_filelist", METADATA / "filelist.txt")
    sumweights = item.get("metadata_sum_of_weights", METADATA / "sum_of_weights.txt")
    file_count = 0
    if filelist.is_file():
        with filelist.open(errors="replace") as stream:
            for line in stream:
                fields = line.split()
                if len(fields) >= 3 and fields[0] in dsids and fields[1] in campaigns:
                    file_count += 1
    nosys_count = 0
    nosys_sum = 0.0
    if sumweights.is_file():
        with sumweights.open(errors="replace") as stream:
            for line in stream:
                fields = line.split()
                if (len(fields) >= 5 and fields[0] in dsids and fields[1] in campaigns
                        and fields[3] == "NOSYS"):
                    value = float(fields[4])
                    if not math.isfinite(value):
                        raise RuntimeError(f"Non-finite NOSYS sum of weights row: {line.rstrip()}")
                    nosys_count += 1
                    nosys_sum += value
    return file_count, nosys_count, nosys_sum


def enrich_provenance() -> None:
    rows = read_csv(PROVENANCE)
    old_fields = list(rows[0])
    new_fields = [
        "catalog_dsids", "catalog_campaigns", "production_tags", "catalog_file_count",
        "catalog_nosys_group_count", "catalog_nosys_sum_of_weights",
        "metadata_filelist", "metadata_sum_of_weights", "did_linkage_status",
        "merged_root_provenance_status",
    ]
    if set(new_fields) & set(old_fields):
        raise FileExistsError(f"Provenance table already contains enriched fields: {PROVENANCE}")
    summaries = {name: catalog_summary(name) for name in GENERATOR_METADATA}
    updated = []
    for row in rows:
        name = Path(row["sample_file"]).name
        generator = None
        if "Zll_Z_jets_Sherpa" in name:
            generator = "Sherpa"
        elif "Zll_Z_jets_MadGraph" in name:
            generator = "MadGraph"
        elif "Zll_Z_jets_Powheg_Pythia" in name:
            generator = "Powheg"
        if generator is None:
            updated.append({**row, **{field: "not a primary Z+jets generator input" for field in new_fields}})
            continue
        meta = GENERATOR_METADATA[generator]
        file_count, nosys_count, nosys_sum = summaries[generator]
        filelist = meta.get("metadata_filelist", METADATA / "filelist.txt")
        sumweights = meta.get("metadata_sum_of_weights", METADATA / "sum_of_weights.txt")
        did_status = (
            "selected 6,090 PFNs map to six exact DIDs in files.csv; per-file NOSYS audit is recorded separately"
            if generator == "Powheg" else
            "dataset IDs are not stored in the filelist; DIDs are not linked to this merged ROOT path"
        )
        updated.append({
            **row,
            "catalog_dsids": meta["dsids"],
            "catalog_campaigns": meta["campaigns"],
            "production_tags": meta["production_tags"],
            "catalog_file_count": file_count,
            "catalog_nosys_group_count": nosys_count,
            "catalog_nosys_sum_of_weights": f"{nosys_sum:.17g}" if nosys_count else "",
            "metadata_filelist": str(filelist),
            "metadata_sum_of_weights": str(sumweights),
            "did_linkage_status": did_status,
            "merged_root_provenance_status": (
                "merged ROOT source is recorded in exact_source_path; catalog PFN/sumw rows are reference metadata only, "
                "not proven to be the exact inputs of this ROOT file"
            ),
        })
    temporary = PROVENANCE.with_suffix(".csv.tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=old_fields + new_fields)
        writer.writeheader()
        writer.writerows(updated)
    temporary.replace(PROVENANCE)


def counterfactual_all_pt() -> list[dict]:
    rows = read_csv(COUNTERFACTUAL)
    summary = defaultdict(lambda: {"baseline": 0.0, "matched": 0.0, "bins": 0})
    for row in rows:
        item = summary[row["generator"]]
        item["baseline"] += float(row["baseline_direct_truth_chi2_profiled"])
        item["matched"] += float(row["composition_matched_chi2_profiled"])
        item["bins"] += int(row["fit_bin_count"])
    output = []
    for generator, item in sorted(summary.items()):
        output.append({
            "generator": generator, "pT_scope_GeV": "20-400, four common pT bins summed",
            "baseline_profiled_diagonal_chi2": item["baseline"],
            "composition_matched_profiled_diagonal_chi2": item["matched"],
            "fraction_removed_after_profile": 1.0 - item["matched"] / item["baseline"],
            "fit_bin_count": item["bins"],
            "scope": "sum of four independently profiled pT-bin source-level diagonal Sumw2 screens; not a TREx profile fit",
        })
    return output


def yield_audit() -> list[dict]:
    residual_rows = read_csv(RESIDUAL)
    groups = defaultdict(lambda: {
        "pseudo": 0.0, "pseudo_var": 0.0, "truth_model": 0.0, "model_var": 0.0,
        "residual": 0.0, "bins": 0,
    })
    group_fields = ("generator", "region_kind", "pcbt_interval", "pcbt_parameter", "pt_low_GeV", "pt_high_GeV", "child")
    for row in residual_rows:
        key = tuple(row[field] for field in group_fields)
        item = groups[key]
        item["pseudo"] += float(row["alternative_sumw"])
        item["pseudo_var"] += float(row["alternative_sumw2"])
        item["truth_model"] += float(row["model_sumw_at_truth"])
        item["model_var"] += float(row["model_sumw2_at_truth"])
        item["residual"] += float(row["residual_alt_minus_truth_model"])
        item["bins"] += 1
    output = []
    for key, item in sorted(groups.items()):
        generator, region_kind, interval, parameter, low, high, child = key
        variance = item["pseudo_var"] + item["model_var"]
        output.append({
            "generator": generator, "region_kind": region_kind, "pcbt_interval": interval,
            "pcbt_parameter": parameter, "pt_low_GeV": low, "pt_high_GeV": high, "child": child,
            "pseudo_data_yield": item["pseudo"], "truth_model_yield_after_Norm_Zll_profile": item["truth_model"],
            "residual_alt_minus_truth_model": item["residual"],
            "diagonal_sumw2_pull": item["residual"] / math.sqrt(variance) if variance > 0.0 else "",
            "mSV_bins_times_flavours": item["bins"],
            "scope": "prefit source-level sum of primary Z+jets plus common backgrounds; direct truth SF and accepted per-pT Norm_Zll profile; fixed diagonal Sumw2, no TREx gamma-stat covariance",
        })
    return output


def main() -> None:
    existing = [str(path) for path in OUTPUTS if path.exists()]
    if existing:
        raise FileExistsError(f"Refusing to overwrite Zll summary tables: {existing}")
    write_new(OUTPUTS[0], counterfactual_all_pt())
    write_new(OUTPUTS[1], yield_audit())
    enrich_provenance()
    print(f"Wrote {OUTPUTS[0]} and {OUTPUTS[1]}; enriched {PROVENANCE}")


if __name__ == "__main__":
    main()
