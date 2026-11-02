#!/usr/bin/env python3
"""Prepare the isolated current-selection ttbar electron bLep ntuple pass."""

from __future__ import annotations

import csv
import hashlib
import math
from collections import Counter
from pathlib import Path

import yaml


REPO = Path(__file__).resolve().parents[3]
CAMPAIGN = Path(__file__).resolve().parents[1]
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10")
METADATA_FILELIST = Path("/home/leet/FF/metadata_ttbar_singlelep_truthid_18_10/filelist.txt")
METADATA_SUMWEIGHTS = Path("/home/leet/FF/metadata_ttbar_singlelep_truthid_18_10/sum_of_weights.txt")
CUSTOM_CLASS = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10/custom_class")
BASE_CONFIG = REPO / "FastFramesConfig" / "TtbarSingleLeptonCalibration.yml"
XSECTIONS = {
    "Run2": REPO / "Fit/2026-10-17-topology-qg/inputs/PMGxsecDB_mc20_ttbar_qg.txt",
    "Run3": REPO / "Fit/2026-10-17-topology-qg/inputs/PMGxsecDB_mc23_ttbar_qg.txt",
}
CAMPAIGNS = {
    "Run2": ("mc20a", "mc20d", "mc20e"),
    "Run3": ("mc23a", "mc23d", "mc23e"),
}
PERIOD_DSIDS = {
    "Run2": {"pp8": (410470,), "herwig": (600666,), "sherpa": (700661, 700662)},
    "Run3": {"pp8": (601229,), "herwig": (601414,), "sherpa": (700809, 700810)},
}
EVENT_WEIGHTS = (
    "weight_mc_NOSYS * ttbar_triggerEffSF_NOSYS * weight_jvt_effSF_NOSYS "
    "* weight_pileup_NOSYS * weight_leptonSF_tight_NOSYS"
)
ELECTRON_SELECTION = (
    "Electron_pass_basic_NOSYS && Electron_pass_transverseMass_NOSYS && "
    "Common_pass_met_NOSYS && Electron_pass_pt_NOSYS && "
    "Common_pass_hyper_NOSYS && Electron_pass_bhadtag_HyPER_NOSYS"
)
BRANCHES = [
    "runNumber",
    "eventNumber",
    "mcChannelNumber",
    "bLep_indexHyPER_NOSYS",
    "jet_bLep_HyPER_PCBT_rank_NOSYS",
    "jet_pt_NOSYS",
    "jet_eta",
    "jet_TruthFlavour",
    "jet_PartonTruthLabelID",
    "jet_GN2v01_Continuous_quantile_double_NOSYS",
    "jet_top_role_mask_NOSYS",
    "jet_top_assoc_status_NOSYS",
    "weight_mc_NOSYS",
    "ttbar_triggerEffSF_NOSYS",
    "weight_jvt_effSF_NOSYS",
    "weight_pileup_NOSYS",
    "weight_leptonSF_tight_NOSYS",
    "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
]


def write_once(path: Path, content: str, *, readonly: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.read_text() != content:
            raise FileExistsError(f"refusing to overwrite different production input: {path}")
        return
    path.write_text(content)
    if readonly:
        path.chmod(0o444)


def read_metadata() -> tuple[list[tuple[int, str, str, str]], dict[tuple[int, str], str]]:
    if not METADATA_FILELIST.is_file() or not METADATA_SUMWEIGHTS.is_file():
        raise FileNotFoundError("validated final ttbar truthid metadata is missing")
    files = []
    seen_pfn = set()
    counts: Counter[tuple[int, str]] = Counter()
    for line_no, line in enumerate(METADATA_FILELIST.read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 4:
            raise ValueError(f"malformed final ttbar filelist row {line_no}: {line}")
        dsid, campaign, sim_type, pfn = int(fields[0]), fields[1], fields[2], fields[3]
        if sim_type != "fullsim" or "*" in pfn or "?" in pfn:
            raise ValueError(f"unexpected ttbar source at row {line_no}: {line}")
        if pfn in seen_pfn:
            raise ValueError(f"duplicate PFN in validated final metadata: {pfn}")
        seen_pfn.add(pfn)
        files.append((dsid, campaign, sim_type, pfn))
        counts[(dsid, campaign)] += 1

    weights = {}
    for line_no, line in enumerate(METADATA_SUMWEIGHTS.read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 5:
            raise ValueError(f"malformed final ttbar sumweight row {line_no}: {line}")
        dsid, campaign, sim_type, systematic, value = (
            int(fields[0]), fields[1], fields[2], fields[3], float(fields[4])
        )
        if sim_type != "fullsim" or systematic != "NOSYS" or not math.isfinite(value) or value == 0:
            raise ValueError(f"invalid final ttbar normalization row {line_no}: {line}")
        key = (dsid, campaign)
        if key in weights:
            raise ValueError(f"duplicate final ttbar normalization key {key}")
        weights[key] = fields[4]

    expected = {
        (dsid, campaign)
        for period, mapping in PERIOD_DSIDS.items()
        for dsids in mapping.values()
        for dsid in dsids
        for campaign in CAMPAIGNS[period]
    }
    if set(counts) != expected or set(weights) != expected:
        raise ValueError(
            f"final metadata does not cover expected 24 groups: "
            f"filelist missing={sorted(expected-set(counts))}, extra={sorted(set(counts)-expected)}; "
            f"sumweights missing={sorted(expected-set(weights))}, extra={sorted(set(weights)-expected)}"
        )
    if len(files) != 7990:
        raise ValueError(f"expected the validated 7,990 unique PFN union, found {len(files)}")
    return files, weights


def make_configs() -> list[dict]:
    files, weights = read_metadata()
    base = yaml.safe_load(BASE_CONFIG.read_text())
    source_rows = []
    batch_paths = []
    dsid_generator = {
        dsid: generator
        for groups in PERIOD_DSIDS.values()
        for generator, dsids in groups.items()
        for dsid in dsids
    }
    for period, generator_map in PERIOD_DSIDS.items():
        for generator, dsids in generator_map.items():
            selected_dsids = set(dsids)
            selected_campaigns = set(CAMPAIGNS[period])
            selected_files = [
                row for row in files
                if row[0] in selected_dsids and row[1] in selected_campaigns
            ]
            selected_weight_keys = {
                key: value for key, value in weights.items()
                if key[0] in selected_dsids and key[1] in selected_campaigns
            }
            expected_keys = {
                (dsid, campaign) for dsid in selected_dsids for campaign in selected_campaigns
            }
            if {(row[0], row[1]) for row in selected_files} != expected_keys:
                raise ValueError(f"incomplete source coverage for {period}/{generator}")
            if set(selected_weight_keys) != expected_keys:
                raise ValueError(f"incomplete normalization coverage for {period}/{generator}")

            input_dir = OUTPUT / "inputs" / f"{period}_{generator}"
            filelist_path = input_dir / "filelist.txt"
            sumweights_path = input_dir / "sum_of_weights.txt"
            filelist_content = "".join(
                f"{dsid:<8} {campaign:<8} {sim_type:<8} {pfn}\n"
                for dsid, campaign, sim_type, pfn in sorted(selected_files)
            )
            sumweight_content = "".join(
                f"{dsid:<8} {campaign:<8} fullsim NOSYS {value}\n"
                for (dsid, campaign), value in sorted(selected_weight_keys.items())
            )
            write_once(filelist_path, filelist_content, readonly=True)
            write_once(sumweights_path, sumweight_content, readonly=True)

            sample_names = []
            samples = []
            for dsid in dsids:
                name = f"ttbar_flavour_origin_{period.lower()}_{generator}_{dsid}"
                sample_names.append(name)
                samples.append({
                    "name": name,
                    "dsids": [dsid],
                    "campaigns": list(CAMPAIGNS[period]),
                    "simulation_type": "fullsim",
                    "event_weights": EVENT_WEIGHTS,
                })

            output_dir = OUTPUT / "ntuples" / "tt_e_blep" / period / generator
            config = yaml.safe_load(yaml.safe_dump(base, sort_keys=False))
            general = config["general"]
            general.update({
                "input_filelist_path": str(filelist_path),
                "input_sumweights_path": str(sumweights_path),
                "output_path_histograms": str(OUTPUT / "histograms" / "tt_e_blep" / period / generator),
                "output_path_ntuples": str(output_dir),
                "default_sumweights": "NOSYS",
                "default_event_weights": EVENT_WEIGHTS,
                "xsection_files": [{"files": [str(XSECTIONS[period])], "campaigns": list(CAMPAIGNS[period])}],
                "normalise_to_luminosity": True,
                "nominal_only": True,
                "number_of_cpus": 1,
            })
            config["samples"] = samples
            selected = f"({ELECTRON_SELECTION}) && Common_isMC_NOSYS"
            config["regions"] = [{
                "name": "ElectronCalibrationParent",
                "selection": selected,
                "variables": [],
            }]
            config["ntuples"] = {"selection": selected, "branches": BRANCHES}

            config_path = CAMPAIGN / "configs" / f"TtbarElectronBlep_{period}_{generator}.yml"
            config_content = yaml.safe_dump(config, sort_keys=False, width=120)
            write_once(config_path, config_content)
            batch = {
                "general": {
                    "fastframes_path": "/home/leet/FF",
                    "fastframes_config": str(config_path),
                    "custom_class_path": str(CUSTOM_CLASS),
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
                "samples": [{"name": name, "split_n_jobs": 20} for name in sample_names],
            }
            batch_path = CAMPAIGN / "configs" / f"batch_TtbarElectronBlep_{period}_{generator}.yml"
            write_once(batch_path, yaml.safe_dump(batch, sort_keys=False, width=120))
            batch_paths.append({"period": period, "generator": generator, "batch_config": batch_path})

            filelist_hash = hashlib.sha256(filelist_path.read_bytes()).hexdigest()
            sumweights_hash = hashlib.sha256(sumweights_path.read_bytes()).hexdigest()
            for dsid in dsids:
                for campaign in CAMPAIGNS[period]:
                    source_rows.append({
                        "period": period,
                        "topology": "ttbar",
                        "probe_population": "tt_e_blep",
                        "channel": "electron",
                        "generator": generator,
                        "dsid": dsid,
                        "campaign": campaign,
                        "pfn_count": sum(1 for row in selected_files if row[0] == dsid and row[1] == campaign),
                        "sumweight_systematic": "NOSYS",
                        "sumweight": selected_weight_keys[(dsid, campaign)],
                        "input_filelist": str(filelist_path),
                        "input_sumweights": str(sumweights_path),
                        "input_filelist_sha256": filelist_hash,
                        "input_sumweights_sha256": sumweights_hash,
                        "xsection_file": str(XSECTIONS[period]),
                        "config": str(config_path),
                        "batch_config": str(batch_path),
                        "output_ntuple_dir": str(output_dir),
                        "selection": selected,
                        "sample_provenance_key": f"ttbar_truthid_18_10_{period.lower()}_{generator}_{dsid}_{campaign}",
                        "source_provenance": "validated 7,990-PFN final ttbar single-lepton metadata union; no metadata regenerated",
                    })

    source_path = CAMPAIGN / "SOURCE_MANIFEST_ELECTRON.csv"
    if source_path.exists():
        raise FileExistsError(f"refusing to overwrite existing electron source manifest: {source_path}")
    with source_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(source_rows[0]))
        writer.writeheader()
        writer.writerows(source_rows)
    print(f"validated PFNs: {len(files)}; DSID×campaign groups: 24")
    print(f"wrote {len(source_rows)} electron source rows to {source_path}")
    for row in batch_paths:
        print(f"{row['period']}/{row['generator']}: {row['batch_config']}")
    return batch_paths


if __name__ == "__main__":
    make_configs()
