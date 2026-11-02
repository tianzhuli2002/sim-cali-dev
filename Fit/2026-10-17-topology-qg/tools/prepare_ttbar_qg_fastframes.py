#!/usr/bin/env python3
"""Prepare the minimal ttbar W-probe ntuple configs for the q/g study.

Full mode accepts only the exact 601229/601414/700809/700810 MCMC source
families and refuses to write production configs until all DSID×campaign cells
are present and the caller has freshly verified the source DIDs are closed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import subprocess
import sys
from collections import Counter
from pathlib import Path

import yaml


REPO = Path(__file__).resolve().parents[3]
CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10")
DEFAULT_OUTPUT_18_10 = Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar")
DEFAULT_SMOKE_MANIFEST = CAMPAIGN / "inputs" / "ttbar_qg_smoke_sources.csv"
DEFAULT_XSECTION_FILE = CAMPAIGN / "inputs" / "PMGxsecDB_mc23_ttbar_qg.txt"
DEFAULT_XSECTION_MC20_FILE = CAMPAIGN / "inputs" / "PMGxsecDB_mc20_ttbar_qg.txt"
DEFAULT_SOURCE_MANIFEST = DEFAULT_OUTPUT / "audit" / "ttbar_files.csv"
DEFAULT_SOURCE_STATUS = DEFAULT_OUTPUT / "audit" / "ttbar_source_status.csv"
DEFAULT_METADATA_GROUPS = DEFAULT_OUTPUT_18_10 / "manifests" / "metadata_snapshots" / "METADATA_GROUPS.csv"
BASE_CONFIG = REPO / "FastFramesConfig" / "TtbarSingleLeptonCalibration.yml"
SUMWEIGHTS_SCRIPT = REPO.parent / "fastframes" / "python" / "produce_sum_weights_file.py"

CAMPAIGNS = ("mc23a", "mc23d", "mc23e")
PERIOD_CAMPAIGNS = {
    "Run2": ("mc20a", "mc20d", "mc20e"),
    "Run3": ("mc23a", "mc23d", "mc23e"),
}
PERIOD_GENERATOR_DSIDS = {
    "Run2": {"pp8": (410470,), "herwig": (600666,), "sherpa": (700661, 700662)},
    "Run3": {"pp8": (601229,), "herwig": (601414,), "sherpa": (700809, 700810)},
}
EXPECTED_ETAGS = {
    410470: "e6337", 600666: "e8312", 700661: "e8461", 700662: "e8461",
    601229: "e8514", 601414: "e8514", 700809: "e8562", 700810: "e8562",
}
PERIOD_BY_CAMPAIGN = {
    campaign: period
    for period, campaigns in PERIOD_CAMPAIGNS.items()
    for campaign in campaigns
}
EXPECTED_CELLS = {
    (dsid, campaign)
    for dsid in (601229, 601414, 700809, 700810)
    for campaign in CAMPAIGNS
}
GENERATOR_SAMPLES = {
    "pp8": {"name": "ttbar_qg_pp8", "dsids": [601229]},
    "herwig": {"name": "ttbar_qg_herwig", "dsids": [601414]},
    "sherpa": {"name": "ttbar_qg_sherpa", "dsids": [700809, 700810]},
}
EVENT_WEIGHTS = (
    "weight_mc_NOSYS * ttbar_triggerEffSF_NOSYS * weight_jvt_effSF_NOSYS "
    "* weight_pileup_NOSYS * weight_leptonSF_tight_NOSYS"
)
NTUPLE_BRANCHES = [
    "runNumber",
    "eventNumber",
    "mcChannelNumber",
    "W1_indexHyPER_NOSYS",
    "W2_indexHyPER_NOSYS",
    "jet_is_selected_W_probe_NOSYS",
    "jet_pt_NOSYS",
    "jet_eta",
    "jet_TruthFlavour",
    "jet_PartonTruthLabelID",
    "jet_is_good_fiducial_NOSYS",
    "jet_GN2v01_Continuous_quantile_double_NOSYS",
    "jet_W1_HyPER_PCBT_rank_NOSYS",
    "jet_W2_HyPER_PCBT_rank_NOSYS",
    "jet_W1_HyPER_SV_mass_NOSYS",
    "jet_W2_HyPER_SV_mass_NOSYS",
    "probe_W1_HyPER_GN2_probability_status_NOSYS",
    "probe_W2_HyPER_GN2_probability_status_NOSYS",
    "nJets_good_NOSYS",
    "jet_top_role_mask_NOSYS",
    "jet_top_assoc_status_NOSYS",
    "wprobe_W_daughter_match_count_NOSYS",
    "wprobe_top_side_match_state_NOSYS",
    "wprobe_nonunique_truth_match_NOSYS",
    "weight_mc_NOSYS",
    "ttbar_triggerEffSF_NOSYS",
    "weight_jvt_effSF_NOSYS",
    "weight_pileup_NOSYS",
    "weight_leptonSF_tight_NOSYS",
    "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
]


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing ttbar q/g source manifest: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"empty ttbar q/g source manifest: {path}")
    return rows


def parse_filelist(path: Path) -> list[tuple[int, str, str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing FastFrames filelist: {path}")
    rows = []
    for line_number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 4:
            raise ValueError(f"malformed row {line_number} in {path}: {line}")
        dsid, campaign, simulation_type, pfn = fields
        rows.append((int(dsid), campaign, simulation_type, pfn))
    if not rows:
        raise ValueError(f"FastFrames filelist has no rows: {path}")
    return rows


def validate_xsections(
    path: Path,
    expected_dsids: tuple[int, ...] = (601229, 601414, 700809, 700810),
) -> None:
    if not path.is_file():
        raise FileNotFoundError(f"missing exact ttbar PMG xsection rows: {path}")
    rows = {}
    for line in path.read_text().splitlines()[1:]:
        fields = line.split()
        if fields:
            rows[int(fields[0])] = fields
    for dsid in expected_dsids:
        if dsid not in rows:
            raise ValueError(f"missing DSID {dsid} from {path}")
    for dsid in expected_dsids:
        etag = EXPECTED_ETAGS[dsid]
        if rows[dsid][-1] != etag:
            raise ValueError(f"wrong PMG e-tag for DSID {dsid}: found {rows[dsid][-1]}, expected {etag}")
        for column in (2, 3, 4):
            value = float(rows[dsid][column])
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"invalid PMG normalization field {column} for DSID {dsid} in {path}")


def validate_full_sources(source_manifest: Path, filelist_path: Path) -> None:
    source_rows = read_csv(source_manifest)
    required = {"topology", "generator", "dsid", "campaign", "parent_did", "child_did", "file_did"}
    if not required <= set(source_rows[0]):
        raise ValueError(f"{source_manifest} must contain columns {sorted(required)}")
    source_counts: Counter[tuple[int, str]] = Counter()
    for row in source_rows:
        if row["topology"] != "ttbar":
            continue
        if "CNF_1LS_MCMC_7d7cf1c_output" not in row["parent_did"]:
            raise ValueError(f"source row is not from the required MCMC task: {row['parent_did']}")
        cell = (int(row["dsid"]), row["campaign"])
        if cell not in EXPECTED_CELLS:
            raise ValueError(f"unexpected DSID×campaign in ttbar source manifest: {cell}")
        expected_generator = {601229: "pp8", 601414: "herwig", 700809: "sherpa", 700810: "sherpa"}[cell[0]]
        if row["generator"].strip().lower() != expected_generator:
            raise ValueError(f"DSID/generator mismatch in ttbar source manifest: {row}")
        source_counts[cell] += 1
    missing_cells = sorted(EXPECTED_CELLS - set(source_counts))
    if missing_cells:
        raise ValueError(f"ttbar source manifest lacks required DSID×campaign cells: {missing_cells}")

    file_rows = parse_filelist(filelist_path)
    file_counts: Counter[tuple[int, str]] = Counter()
    seen_pfns = set()
    for dsid, campaign, simulation_type, pfn in file_rows:
        cell = (dsid, campaign)
        if cell not in EXPECTED_CELLS:
            raise ValueError(f"unexpected DSID×campaign in FastFrames filelist: {cell}, {pfn}")
        if simulation_type != "fullsim":
            raise ValueError(f"ttbar q/g input must be fullsim: {pfn}")
        if "*" in pfn or "?" in pfn:
            raise ValueError(f"FastFrames input PFNs must be exact files, not patterns: {pfn}")
        if pfn in seen_pfns:
            raise ValueError(f"duplicate PFN in ttbar q/g FastFrames filelist: {pfn}")
        seen_pfns.add(pfn)
        file_counts[cell] += 1
    if file_counts != source_counts:
        differences = {
            cell: (source_counts[cell], file_counts[cell])
            for cell in sorted(EXPECTED_CELLS)
            if source_counts[cell] != file_counts[cell]
        }
        raise ValueError(
            "FastFrames filelist rows do not match the exact Rucio source-file catalog "
            f"(catalog,filelist): {differences}"
        )


def validate_source_status(path: Path) -> None:
    rows = read_csv(path)
    required = {"topology", "generator", "dsid", "campaign", "did", "is_open", "child_count", "updated_at"}
    if not required <= set(rows[0]):
        raise ValueError(f"{path} must contain columns {sorted(required)}")
    by_cell = {}
    for row in rows:
        cell = (int(row["dsid"]), row["campaign"])
        if cell not in EXPECTED_CELLS:
            raise ValueError(f"unexpected DID in source-status table: {row}")
        if cell in by_cell:
            raise ValueError(f"duplicate DSID×campaign in source-status table: {cell}")
        expected_generator = {601229: "pp8", 601414: "herwig", 700809: "sherpa", 700810: "sherpa"}[cell[0]]
        if row["topology"] != "ttbar" or row["generator"].strip().lower() != expected_generator:
            raise ValueError(f"source-status identity mismatch: {row}")
        if "CNF_1LS_MCMC_7d7cf1c_output" not in row["did"]:
            raise ValueError(f"source-status DID is not the exact MCMC chain: {row['did']}")
        by_cell[cell] = row
    if set(by_cell) != EXPECTED_CELLS:
        raise ValueError(f"source-status table does not cover all expected DSID×campaigns: {sorted(EXPECTED_CELLS - set(by_cell))}")
    open_cells = sorted(cell for cell, row in by_cell.items() if row["is_open"].strip().lower() != "false")
    if open_cells:
        details = [(cell, by_cell[cell]["did"], by_cell[cell]["is_open"]) for cell in open_cells]
        raise ValueError(f"ttbar MCMC source DIDs are still open; full configs are blocked: {details}")
    if any(int(row["child_count"]) <= 0 for row in by_cell.values()):
        raise ValueError("one or more closed ttbar MCMC source DIDs have no child datasets")


def make_config(
    *,
    base: dict,
    input_filelist: Path,
    sumweights: Path,
    output_dir: Path,
    xsection_file: Path,
    samples: list[dict],
    campaigns: tuple[str, ...] = CAMPAIGNS,
) -> dict:
    data = yaml.safe_load(yaml.safe_dump(base, sort_keys=False))
    general = data["general"]
    general["input_filelist_path"] = str(input_filelist)
    general["input_sumweights_path"] = str(sumweights)
    general["xsection_files"] = [{"files": [str(xsection_file)], "campaigns": list(campaigns)}]
    general["output_path_histograms"] = str(output_dir / "histograms")
    general["output_path_ntuples"] = str(output_dir / "ntuples")
    general["default_sumweights"] = "NOSYS"
    general["default_event_weights"] = EVENT_WEIGHTS
    general["normalise_to_luminosity"] = True
    general["nominal_only"] = True
    general["number_of_cpus"] = 1
    data["samples"] = samples
    # The q/g production is an ntuple-only job.  Keep one empty selection region
    # because FastFrames requires a region or passed selection in every config;
    # the full calibration histogram suite is not part of this product.
    data["regions"] = [{
        "name": "TtbarQGProbeSelection",
        "selection": "pass_ttbar_calibration_NOSYS",
        "variables": [],
    }]
    data["ntuples"] = {"selection": "pass_ttbar_calibration_NOSYS", "branches": NTUPLE_BRANCHES}
    return data


def write_smoke_configs(
    manifest: Path,
    output_dir: Path,
    xsection_file: Path,
    xsection_mc20: Path = DEFAULT_XSECTION_MC20_FILE,
    xsection_mc23: Path | None = None,
) -> None:
    rows = read_csv(manifest)
    required = {
        "topology", "generator", "dsid", "campaign", "simulation_type",
        "input_root", "file_did", "sample_provenance_key", "source_provenance",
    }
    if not required <= set(rows[0]):
        raise ValueError(f"{manifest} must contain columns {sorted(required)}")
    base = yaml.safe_load(BASE_CONFIG.read_text())
    smokes = {}
    for row in rows:
        generator = row["generator"].lower()
        if generator not in ("pp8", "herwig", "sherpa"):
            raise ValueError(f"unsupported ttbar generator in smoke manifest: {generator}")
        input_root = row["input_root"].strip()
        if not input_root.startswith("root://") and not Path(input_root).is_file():
            raise FileNotFoundError(f"missing exact ttbar smoke input {row['file_did']}: {input_root}")
        dsid = int(row["dsid"])
        campaign = row["campaign"].strip()
        period = row.get("period", "").strip() or PERIOD_BY_CAMPAIGN.get(campaign, "")
        if period not in PERIOD_CAMPAIGNS or campaign not in PERIOD_CAMPAIGNS[period]:
            raise ValueError(f"invalid smoke source identity: {row}")
        if dsid not in PERIOD_GENERATOR_DSIDS[period][generator]:
            raise ValueError(f"DSID/generator mismatch in smoke manifest: {row}")
        if row["topology"].strip().lower() != "ttbar":
            raise ValueError(f"non-ttbar source in smoke manifest: {row}")
        if row["simulation_type"].strip().lower() != "fullsim":
            raise ValueError(f"ttbar truth-transfer smoke requires fullsim: {row}")
        key = (period, generator)
        smokes.setdefault(key, []).append(row)

    for (period, generator), source_rows in sorted(smokes.items()):
        xsection_file_for_period = xsection_mc20 if period == "Run2" else (xsection_mc23 or xsection_file)
        xsection_dsids = tuple(sorted({int(row["dsid"]) for row in source_rows}))
        validate_xsections(xsection_file_for_period, xsection_dsids)
        identities = [(int(row["dsid"]), row["campaign"]) for row in source_rows]
        if len(identities) != len(set(identities)):
            raise ValueError(f"duplicate DSID×campaign smoke source for {period}/{generator}: {identities}")
        source_dir = output_dir / "smoke" / period / generator
        source_dir.mkdir(parents=True, exist_ok=True)
        filelist = source_dir / "filelist.txt"
        filelist_content = "".join(
            f"{int(row['dsid'])} {row['campaign']} {row['simulation_type']} {row['input_root'].strip()}\n"
            for row in sorted(source_rows, key=lambda item:(int(item["dsid"]),item["campaign"]))
        )
        write_once(filelist, filelist_content, readonly=True)
        sumweights = source_dir / "sum_of_weights.txt"
        if sumweights.exists():
            raise FileExistsError(f"refusing to overwrite existing smoke sumweights: {sumweights}")
        subprocess.run([
            sys.executable, str(SUMWEIGHTS_SCRIPT),
            "--filelist_path", str(filelist), "--output_path", str(sumweights),
            "--exit_on_failure",
        ], check=True)
        sumweights.chmod(0o444)
        samples = []
        for dsid in xsection_dsids:
            campaigns = sorted({row["campaign"] for row in source_rows if int(row["dsid"]) == dsid})
            samples.append({
                "name": f"ttbar_qg_{period.lower()}_{generator}_{dsid}_smoke",
                "dsids": [dsid],
                "campaigns": campaigns,
                "simulation_type": "fullsim",
                "event_weights": EVENT_WEIGHTS,
            })
        config = make_config(
            base=base,
            input_filelist=filelist,
            sumweights=sumweights,
            output_dir=source_dir,
            xsection_file=xsection_file_for_period,
            samples=samples,
            campaigns=PERIOD_CAMPAIGNS[period],
        )
        config_path = CAMPAIGN / "configs" / "ttbar_18_10" / f"smoke_TtbarQGTruthSummary_{period}_{generator}.yml"
        write_once(config_path, yaml.safe_dump(config, sort_keys=False, width=120))
        print(f"{period}/{generator}: DSIDs {list(xsection_dsids)}; source files {len(source_rows)}")
        print(f"  FastFrames config: {config_path}")
        print(f"  output: {source_dir / 'ntuples'}")


def write_full_configs(
    *,
    source_manifest: Path,
    source_status: Path,
    input_filelist: Path,
    sumweights: Path,
    output_dir: Path,
    xsection_file: Path,
    jobs: int,
) -> None:
    if not sumweights.is_file():
        raise FileNotFoundError(f"missing exact full-sample sumweights: {sumweights}")
    if jobs < 1:
        raise ValueError("split job count must be positive")
    validate_xsections(xsection_file)
    validate_source_status(source_status)
    validate_full_sources(source_manifest, input_filelist)
    base = yaml.safe_load(BASE_CONFIG.read_text())
    batch_dir = CAMPAIGN / "configs"
    for generator, group in GENERATOR_SAMPLES.items():
        sample = {
            "name": group["name"],
            "dsids": group["dsids"],
            "campaigns": list(CAMPAIGNS),
            "simulation_type": "fullsim",
            "event_weights": EVENT_WEIGHTS,
        }
        config = make_config(
            base=base,
            input_filelist=input_filelist,
            sumweights=sumweights,
            output_dir=output_dir / generator,
            xsection_file=xsection_file,
            samples=[sample],
        )
        config_path = batch_dir / f"TtbarQGTruthSummary_{generator}.yml"
        config_path.write_text(yaml.safe_dump(config, sort_keys=False, width=120))
        batch = {
            "general": {
                "fastframes_path": str(REPO.parent),
                "fastframes_config": str(config_path),
                "custom_class_path": str(DEFAULT_OUTPUT / "custom_class"),
                "samples_to_run": group["name"],
                "split_n_jobs": 1,
                "step": "n",
                "system": "condor",
                "timestamp": True,
                "statanalysis_version": "0.8.0",
                "dry_run": False,
            },
            "condor": {"chicago": True, "flavour": "long", "memory": "16GB"},
            "rucio": {"setup": True},
            "kerberos": {"remote_eos_access": False},
            "samples": [{"name": group["name"], "split_n_jobs": jobs}],
        }
        batch_path = batch_dir / f"batch_ttbar_qg_{generator}.yml"
        batch_path.write_text(yaml.safe_dump(batch, sort_keys=False, width=120))
        print(f"{generator}: {config_path}; {batch_path}; {jobs} jobs")


def parse_sumweights(path: Path) -> list[tuple[int, str, str, str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing FastFrames sumweights snapshot: {path}")
    rows = []
    for line_number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 5:
            raise ValueError(f"malformed sumweight row {line_number} in {path}: {line}")
        dsid, campaign, simulation_type, systematic, value = fields
        numeric = float(value)
        if not math.isfinite(numeric) or numeric == 0:
            raise ValueError(f"invalid sumweight row {line_number} in {path}: {line}")
        rows.append((int(dsid), campaign, simulation_type, systematic, value))
    if not rows:
        raise ValueError(f"FastFrames sumweights snapshot has no rows: {path}")
    return rows


def write_once(path: Path, content: str, *, readonly: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.read_text() != content:
            raise FileExistsError(f"refusing to overwrite existing production input/config: {path}")
        return
    path.write_text(content)
    if readonly:
        path.chmod(0o444)


def write_snapshot_configs(
    *,
    metadata_groups: Path,
    period: str,
    chunk: str,
    output_dir: Path,
    xsection_mc20: Path,
    xsection_mc23: Path,
    jobs: int,
) -> None:
    """Prepare weighted ntuple-only jobs from immutable metadata chunk snapshots."""
    if period not in PERIOD_CAMPAIGNS:
        raise ValueError(f"unsupported run period: {period}")
    if chunk not in ("partial", "remaining"):
        raise ValueError(f"metadata chunk must be partial or remaining, got {chunk}")
    if jobs < 1:
        raise ValueError("split job count must be positive")
    rows = read_csv(metadata_groups)
    required = {
        "metadata_chunk", "dsid", "campaign", "data_type", "pfn_count",
        "sumweight_systematic", "sumweight", "snapshot_filelist", "snapshot_sumweights",
        "source_filelist_sha256", "source_sumweights_sha256",
    }
    if not required <= set(rows[0]):
        raise ValueError(f"{metadata_groups} must contain columns {sorted(required)}")

    # Check the complete expected group contract even when preparing one chunk.
    all_groups = set()
    row_by_group = {}
    for row in rows:
        key = (int(row["dsid"]), row["campaign"])
        if key in row_by_group:
            raise ValueError(f"duplicate DSID×campaign in metadata group manifest: {key}")
        if row["campaign"] not in PERIOD_BY_CAMPAIGN:
            raise ValueError(f"unexpected campaign in metadata group manifest: {row}")
        expected_dsids = {
            dsid for period_map in PERIOD_GENERATOR_DSIDS.values()
            for dsids in period_map.values() for dsid in dsids
        }
        if key[0] not in expected_dsids or row["data_type"] != "fullsim":
            raise ValueError(f"unexpected ttbar metadata source group: {row}")
        if row["sumweight_systematic"] != "NOSYS":
            raise ValueError(f"ttbar input must use the NOSYS sumweight: {row}")
        value = float(row["sumweight"])
        if not math.isfinite(value) or value == 0:
            raise ValueError(f"invalid metadata sumweight: {row}")
        row_by_group[key] = row
        all_groups.add(key)
    expected_groups = {
        (dsid, campaign)
        for run_period, generator_map in PERIOD_GENERATOR_DSIDS.items()
        for dsids in generator_map.values()
        for dsid in dsids
        for campaign in PERIOD_CAMPAIGNS[run_period]
    }
    if all_groups != expected_groups:
        raise ValueError(
            f"metadata snapshot coverage mismatch: missing={sorted(expected_groups-all_groups)}, "
            f"unexpected={sorted(all_groups-expected_groups)}"
        )

    selected_manifest_rows = [
        row for row in rows
        if row["metadata_chunk"] == chunk and PERIOD_BY_CAMPAIGN[row["campaign"]] == period
    ]
    if not selected_manifest_rows:
        raise ValueError(f"no {period} DSID×campaign groups are ready in chunk {chunk}")
    snapshot_filelist = Path(selected_manifest_rows[0]["snapshot_filelist"])
    snapshot_sumweights = Path(selected_manifest_rows[0]["snapshot_sumweights"])
    if any(Path(row["snapshot_filelist"]) != snapshot_filelist or Path(row["snapshot_sumweights"]) != snapshot_sumweights for row in selected_manifest_rows):
        raise ValueError(f"metadata group manifest points to inconsistent snapshots for {chunk}")
    if not snapshot_filelist.is_file() or not snapshot_sumweights.is_file():
        raise FileNotFoundError(f"missing immutable metadata snapshot for {chunk}: {snapshot_filelist}, {snapshot_sumweights}")
    if snapshot_filelist.stat().st_mode & 0o222 or snapshot_sumweights.stat().st_mode & 0o222:
        raise PermissionError(f"metadata input snapshots must be read-only: {snapshot_filelist}, {snapshot_sumweights}")

    complete_files = parse_filelist(snapshot_filelist)
    complete_weights = parse_sumweights(snapshot_sumweights)
    actual_counts = Counter((dsid, campaign, simulation_type) for dsid,campaign,simulation_type,_ in complete_files)
    actual_weights = {(dsid,campaign,simulation_type,systematic):value for dsid,campaign,simulation_type,systematic,value in complete_weights}
    if len(actual_weights) != len(complete_weights):
        raise ValueError(f"duplicate normalization key in immutable snapshot {snapshot_sumweights}")
    if len({pfn for _,_,_,pfn in complete_files}) != len(complete_files):
        raise ValueError(f"duplicate PFN in immutable snapshot {snapshot_filelist}")

    expected_generator = {
        dsid: generator
        for generator, dsids in PERIOD_GENERATOR_DSIDS[period].items()
        for dsid in dsids
    }
    for row in selected_manifest_rows:
        dsid, campaign, data_type = int(row["dsid"]), row["campaign"], row["data_type"]
        key = (dsid, campaign, data_type)
        if actual_counts.get(key, 0) != int(row["pfn_count"]):
            raise ValueError(
                f"snapshot file count mismatch for {dsid}/{campaign}: "
                f"manifest={row['pfn_count']}, filelist={actual_counts.get(key, 0)}"
            )
        weight_key = (dsid, campaign, data_type, "NOSYS")
        if actual_weights.get(weight_key) != row["sumweight"]:
            raise ValueError(f"snapshot NOSYS sumweight mismatch for {dsid}/{campaign}: {row}")
        if dsid not in expected_generator:
            raise ValueError(f"DSID {dsid} does not belong to {period}: {row}")

    base = yaml.safe_load(BASE_CONFIG.read_text())
    xsection_file = xsection_mc20 if period == "Run2" else xsection_mc23
    for generator, expected_dsids in PERIOD_GENERATOR_DSIDS[period].items():
        generator_rows = [
            row for row in selected_manifest_rows
            if expected_generator.get(int(row["dsid"])) == generator
        ]
        if not generator_rows:
            continue
        dsids = sorted({int(row["dsid"]) for row in generator_rows})
        validate_xsections(xsection_file, tuple(dsids))
        group_keys = {(int(row["dsid"]), row["campaign"], row["data_type"]) for row in generator_rows}
        file_rows = [r for r in complete_files if (r[0],r[1],r[2]) in group_keys]
        weight_rows = [r for r in complete_weights if (r[0],r[1],r[2]) in group_keys]
        expected_keys = {(int(row["dsid"]),row["campaign"],row["data_type"]) for row in generator_rows}
        if {(d,c,t) for d,c,t,_ in file_rows} != expected_keys:
            raise ValueError(f"filelist group coverage mismatch for {period}/{generator}/{chunk}")
        if {(d,c,t) for d,c,t,systematic,_ in weight_rows if systematic == "NOSYS"} != expected_keys or any(systematic != "NOSYS" for _,_,_,systematic,_ in weight_rows):
            raise ValueError(f"sumweight group coverage mismatch for {period}/{generator}/{chunk}")

        output_name = f"{period}_{generator}_{chunk}"
        input_dir = output_dir / "manifests" / "production_inputs" / output_name
        input_dir.mkdir(parents=True, exist_ok=True)
        filelist_path = input_dir / "filelist.txt"
        sumweights_path = input_dir / "sum_of_weights.txt"
        filelist_content = "".join(
            f"{d:<8} {c:<8} {t:<8} {pfn}\n"
            for d,c,t,pfn in sorted(file_rows, key=lambda r:(r[0],r[1],r[2],r[3]))
        )
        sumweight_content = "".join(
            f"{d:<8} {c:<8} {t:<8} {s} {value}\n"
            for d,c,t,s,value in sorted(weight_rows, key=lambda r:(r[0],r[1],r[2],r[3]))
        )
        write_once(filelist_path, filelist_content, readonly=True)
        write_once(sumweights_path, sumweight_content, readonly=True)
        if filelist_path.stat().st_mode & 0o222 or sumweights_path.stat().st_mode & 0o222:
            raise PermissionError(f"production input snapshots must be read-only: {filelist_path}, {sumweights_path}")

        samples = []
        for dsid in dsids:
            campaigns = tuple(sorted({row["campaign"] for row in generator_rows if int(row["dsid"]) == dsid}))
            samples.append({
                "name": f"ttbar_qg_18_10_{period.lower()}_{generator}_{dsid}",
                "dsids": [dsid],
                "campaigns": list(campaigns),
                "simulation_type": "fullsim",
                "event_weights": EVENT_WEIGHTS,
            })
        job_output = output_dir / chunk / period / generator
        config = make_config(
            base=base,
            input_filelist=filelist_path,
            sumweights=sumweights_path,
            output_dir=job_output,
            xsection_file=xsection_file,
            samples=samples,
            campaigns=PERIOD_CAMPAIGNS[period],
        )
        config_dir = CAMPAIGN / "configs" / "ttbar_18_10"
        config_path = config_dir / f"TtbarQGTruthSummary_{output_name}.yml"
        config_content = yaml.safe_dump(config, sort_keys=False, width=120)
        write_once(config_path, config_content)
        sample_names = [sample["name"] for sample in samples]
        batch = {
            "general": {
                "fastframes_path": str(REPO.parent),
                "fastframes_config": str(config_path),
                "custom_class_path": str(DEFAULT_OUTPUT / "custom_class"),
                "samples_to_run": ",".join(sample_names),
                "split_n_jobs": 1,
                "step": "n",
                "system": "condor",
                "timestamp": True,
                "statanalysis_version": "0.8.0",
                "dry_run": False,
            },
            "condor": {"chicago": True, "flavour": "long", "memory": "16GB"},
            "rucio": {"setup": True},
            "kerberos": {"remote_eos_access": False},
            "samples": [{"name": name, "split_n_jobs": jobs} for name in sample_names],
        }
        batch_path = config_dir / f"batch_{output_name}.yml"
        write_once(batch_path, yaml.safe_dump(batch, sort_keys=False, width=120))

        source_manifest_path = output_dir / "manifests" / f"SOURCE_{output_name}.csv"
        source_rows = []
        file_counts = Counter((d,c,t) for d,c,t,_ in file_rows)
        source_checksum = hashlib.sha256(filelist_path.read_bytes()).hexdigest()
        sumweight_checksum = hashlib.sha256(sumweights_path.read_bytes()).hexdigest()
        for row in sorted(generator_rows, key=lambda r:(int(r["dsid"]),r["campaign"])):
            dsid = int(row["dsid"])
            source_rows.append({
                "period": period,
                "topology": "ttbar",
                "probe_definition": "W1 and W2 HyPER jets in pass_ttbar_calibration_NOSYS",
                "generator": generator,
                "metadata_chunk": chunk,
                "dsid": dsid,
                "campaign": row["campaign"],
                "data_type": row["data_type"],
                "pfn_count": file_counts[(dsid,row["campaign"],row["data_type"])],
                "sumweight_systematic": "NOSYS",
                "sumweight": row["sumweight"],
                "sample_provenance_key": f"ttbar_truthid_18_10_{period.lower()}_{generator}_{dsid}_{row['campaign']}",
                "metadata_snapshot_filelist": str(filelist_path),
                "metadata_snapshot_sumweights": str(sumweights_path),
                "metadata_snapshot_filelist_sha256": source_checksum,
                "metadata_snapshot_sumweights_sha256": sumweight_checksum,
                "xsection_file": str(xsection_file),
                "xsection_e_tag": EXPECTED_ETAGS[dsid],
            })
        source_fields = list(source_rows[0])
        from io import StringIO
        stream = StringIO()
        writer = csv.DictWriter(stream, fieldnames=source_fields, lineterminator="\n")
        writer.writeheader(); writer.writerows(source_rows)
        write_once(source_manifest_path, stream.getvalue())
        print(f"{output_name}: {len(file_rows)} exact PFNs, {len(generator_rows)} DSID×campaign groups, {jobs} split jobs/sample")
        print(f"  FastFrames config: {config_path}")
        print(f"  batch config: {batch_path}")
        print(f"  source manifest: {source_manifest_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("smoke", "full", "snapshot"), default="smoke")
    parser.add_argument("--source-manifest", type=Path)
    parser.add_argument("--input-filelist", type=Path)
    parser.add_argument("--sumweights", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--xsection-file", type=Path, default=DEFAULT_XSECTION_FILE)
    parser.add_argument("--xsection-file-mc20", type=Path, default=DEFAULT_XSECTION_MC20_FILE)
    parser.add_argument("--xsection-file-mc23", type=Path, default=DEFAULT_XSECTION_FILE)
    parser.add_argument("--metadata-groups", type=Path, default=DEFAULT_METADATA_GROUPS)
    parser.add_argument("--period", choices=tuple(PERIOD_CAMPAIGNS))
    parser.add_argument("--chunk", choices=("partial", "remaining"))
    parser.add_argument("--jobs", type=int, default=20)
    parser.add_argument("--source-status", type=Path, default=DEFAULT_SOURCE_STATUS)
    args = parser.parse_args()
    output_dir = args.output_dir or (DEFAULT_OUTPUT_18_10 if args.mode == "snapshot" else DEFAULT_OUTPUT)
    if args.mode == "smoke":
        write_smoke_configs(
            args.source_manifest or DEFAULT_SMOKE_MANIFEST,
            output_dir,
            args.xsection_file,
            args.xsection_file_mc20,
            args.xsection_file_mc23,
        )
    elif args.mode == "full":
        if args.input_filelist is None or args.sumweights is None:
            parser.error("full mode requires --input-filelist and --sumweights")
        write_full_configs(
            source_manifest=args.source_manifest or DEFAULT_SOURCE_MANIFEST,
            source_status=args.source_status,
            input_filelist=args.input_filelist,
            sumweights=args.sumweights,
            output_dir=output_dir,
            xsection_file=args.xsection_file,
            jobs=args.jobs,
        )
    else:
        if args.period is None or args.chunk is None:
            parser.error("snapshot mode requires --period and --chunk")
        write_snapshot_configs(
            metadata_groups=args.metadata_groups,
            period=args.period,
            chunk=args.chunk,
            output_dir=output_dir,
            xsection_mc20=args.xsection_file_mc20,
            xsection_mc23=args.xsection_file_mc23,
            jobs=args.jobs,
        )


if __name__ == "__main__":
    main()
