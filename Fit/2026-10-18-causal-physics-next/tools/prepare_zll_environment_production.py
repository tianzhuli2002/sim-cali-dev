#!/usr/bin/env python3
"""Prepare the isolated three-generator Zll environment production inputs."""

from collections import Counter
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path

import yaml


CAMPAIGNS = ("mc23a", "mc23d", "mc23e")
EXPECTED_FILES = {"MadGraph": 4008, "Sherpa": 22813, "Powheg": 6090}
EXPECTED_SUMWEIGHTS = {"MadGraph": 90, "Sherpa": 36, "Powheg": 6}
PROJECT = Path(__file__).resolve().parents[3]
CAMPAIGN = Path(__file__).resolve().parents[1]
INPUTS = CAMPAIGN / "inputs"
CONFIGS = CAMPAIGN / "configs"
RESULTS = CAMPAIGN / "results"

COMMON_LIST = Path("/home/leet/FF/metadata_sim_cali_Z_jets_2_8/filelist.txt")
COMMON_SUMWEIGHTS = Path("/home/leet/FF/metadata_sim_cali_Z_jets_2_8/sum_of_weights.txt")
POWHEG_DIR = PROJECT / "Fit/2026-10-16-corrected-sherpa-closure/inputs/powheg_2loszl"
POWHEG_LIST = POWHEG_DIR / "filelist.txt"
POWHEG_SUMWEIGHTS = POWHEG_DIR / "sum_of_weights.txt"

PRODUCTION_ROOT = Path("/data/leet/FFTutorial/zll_causal_environment_joint_2026_10_18")
FASTFRAMES_ROOT = Path("/home/leet/FF")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def is_target(dsid: int, campaign: str) -> str | None:
    if campaign not in CAMPAIGNS:
        return None
    if 558480 <= dsid <= 558509:
        return "MadGraph"
    if 700786 <= dsid <= 700797:
        return "Sherpa"
    if dsid in (601189, 601190):
        return "Powheg"
    return None


def read_selected_lines(path: Path, *, sumweights: bool) -> tuple[list[str], Counter]:
    lines = []
    counts = Counter()
    for line in path.read_text().splitlines():
        fields = line.split()
        if sumweights:
            if len(fields) != 5:
                continue
            dsid, campaign, simulation, variation, raw_value = fields
            try:
                generator = is_target(int(dsid), campaign)
            except ValueError:
                continue
            if generator is None or simulation != "fullsim" or variation != "NOSYS":
                continue
            value = float(raw_value)
            if not math.isfinite(value) or value <= 0.0:
                raise RuntimeError(f"Invalid {variation} SumW in {path}: {line}")
            lines.append(line)
            counts[(generator, campaign, int(dsid))] += 1
        else:
            if len(fields) != 4:
                continue
            raw_dsid, campaign, simulation, _pfn = fields
            try:
                dsid = int(raw_dsid)
            except ValueError:
                continue
            generator = is_target(dsid, campaign)
            if generator is None or simulation != "fullsim":
                continue
            lines.append(line)
            counts[(generator, campaign)] += 1
    return lines, counts


def main() -> None:
    for path in (COMMON_LIST, COMMON_SUMWEIGHTS, POWHEG_LIST, POWHEG_SUMWEIGHTS):
        if not path.is_file():
            raise FileNotFoundError(path)

    mg_sherpa_lines, mg_sherpa_counts = read_selected_lines(COMMON_LIST, sumweights=False)
    powheg_lines, powheg_counts = read_selected_lines(POWHEG_LIST, sumweights=False)
    file_lines = mg_sherpa_lines + powheg_lines

    mg_sherpa_sumw, mg_sherpa_sumw_counts = read_selected_lines(COMMON_SUMWEIGHTS, sumweights=True)
    powheg_sumw, powheg_sumw_counts = read_selected_lines(POWHEG_SUMWEIGHTS, sumweights=True)
    sumw_lines = mg_sherpa_sumw + powheg_sumw

    file_counts = Counter()
    for source_counts in (mg_sherpa_counts, powheg_counts):
        file_counts.update(source_counts)
    sumw_counts = Counter()
    for source_counts in (mg_sherpa_sumw_counts, powheg_sumw_counts):
        sumw_counts.update(source_counts)

    for generator, expected in EXPECTED_FILES.items():
        actual = sum(n for (name, _campaign), n in file_counts.items() if name == generator)
        if actual != expected:
            raise RuntimeError(f"{generator} PFN count is {actual}, expected {expected}")
    if len({line.split()[-1] for line in file_lines}) != len(file_lines):
        raise RuntimeError("The selected PFN list contains duplicate paths")

    expected_groups = {
        (generator, campaign, dsid)
        for generator, dsids in (
            ("MadGraph", range(558480, 558510)),
            ("Sherpa", range(700786, 700798)),
            ("Powheg", (601189, 601190)),
        )
        for campaign in CAMPAIGNS
        for dsid in dsids
    }
    if set(sumw_counts) != expected_groups:
        missing = sorted(expected_groups - set(sumw_counts))
        extra = sorted(set(sumw_counts) - expected_groups)
        raise RuntimeError(f"NOSYS SumW groups differ; missing={missing}, extra={extra}")
    if any(n != 1 for n in sumw_counts.values()):
        raise RuntimeError("Expected exactly one NOSYS SumW row per DSID and campaign")
    for generator, expected in EXPECTED_SUMWEIGHTS.items():
        actual = sum(n for (name, _campaign, _dsid), n in sumw_counts.items() if name == generator)
        if actual != expected:
            raise RuntimeError(f"{generator} SumW group count is {actual}, expected {expected}")

    INPUTS.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    PRODUCTION_ROOT.mkdir(parents=True, exist_ok=True)
    filelist_path = INPUTS / "zll_causal_sources_filelist.txt"
    sumweights_path = INPUTS / "zll_causal_sources_sumweights.txt"
    filelist_path.write_text("\n".join(file_lines) + "\n")
    sumweights_path.write_text("\n".join(sumw_lines) + "\n")

    base_config_path = PROJECT / "FastFramesConfig/ZllCalibration.yml"
    base = yaml.safe_load(base_config_path.read_text())
    default_weights = base["general"]["default_event_weights"].replace("\n", " ").strip()
    sample_by_name = {sample["name"]: sample for sample in base["samples"]}
    samples = []
    for year, campaign in (("2022", "mc23a"), ("2023", "mc23d"), ("2024", "mc23e")):
        for generator in ("Sherpa", "MadGraph"):
            name = f"Zll_Z_jets_{generator}_{year}"
            if name not in sample_by_name:
                raise RuntimeError(f"Maintained Zll sample block is missing: {name}")
            sample = deepcopy(sample_by_name[name])
            sample["event_weights"] = "1."
            samples.append(sample)
        samples.append(
            {
                "name": f"Zll_Z_jets_Powheg_Pythia_{year}",
                "dsids": [601189, 601190],
                "campaigns": [campaign],
                "simulation_type": "fullsim",
                "selection_suffix": sample_by_name[f"Zll_Z_jets_Sherpa_{year}"]["selection_suffix"],
                "event_weights": "1.",
            }
        )

    pilot_config_path = CONFIGS / "zll_environment_joint_pilot_mg_558480.yml"
    pilot_config = yaml.safe_load(pilot_config_path.read_text())
    weighted_region = deepcopy(pilot_config["regions"][0])
    sign_definition = f"({default_weights}) > 0. ? 1. : (({default_weights}) < 0. ? -1. : 0.)"
    weighted_region["variables"].append(
        {
            "name": "zll_env_weight_sign",
            "title": "Full nominal event weight sign;sign;Events",
            "definition": sign_definition,
            "type": "double",
            "binning": {"min": -1.5, "max": 1.5, "number_of_bins": 3},
        }
    )
    axes = [variable["name"] for variable in weighted_region["variables"]]
    weighted_region["weight_suffix"] = default_weights
    weighted_region["histograms_nd"] = [{"variables": axes}]

    count_region = deepcopy(weighted_region)
    count_region["name"] = "ZllCalibrationGN2NominalPtTruthWeightCounts"
    count_region["weight_suffix"] = "1.0 / weight_total_NOSYS"

    keep_general = (
        "debug_level",
        "default_reco_tree_name",
        "xsection_files",
        "luminosity",
        "custom_frame_name",
        "custom_options",
        "automatic_systematics",
        "nominal_only",
        "use_region_subfolders",
        "create_tlorentz_vectors_for",
        "skip_empty_files",
    )
    general = {key: deepcopy(base["general"][key]) for key in keep_general if key in base["general"]}
    general.update(
        {
            "input_filelist_path": str(filelist_path.resolve()),
            "input_sumweights_path": str(sumweights_path.resolve()),
            "output_path_histograms": str(PRODUCTION_ROOT / "histograms"),
            "output_path_ntuples": str(PRODUCTION_ROOT / "ntuples"),
            "default_sumweights": "NOSYS",
            "default_event_weights": default_weights,
            "normalise_to_luminosity": True,
            "number_of_cpus": 1,
            "split_processing_per_unique_samples": True,
        }
    )
    fastframes_config = {"general": general, "regions": [weighted_region, count_region], "samples": samples}
    production_config_path = CONFIGS / "zll_environment_joint_full.yml"
    production_config_path.write_text(yaml.safe_dump(fastframes_config, sort_keys=False, default_flow_style=False))

    split_jobs = {"MadGraph": 15, "Sherpa": 80, "Powheg": 30}
    batch_samples = []
    for sample in samples:
        name = sample["name"]
        generator = "Powheg" if "_Powheg_" in name else name.split("_")[3]
        batch_samples.append({"name": name, "split_n_jobs": split_jobs[generator]})
    batch = {
        "general": {
            "fastframes_config": str(production_config_path.resolve()),
            "fastframes_path": str(FASTFRAMES_ROOT),
            "samples_to_run": "all",
            "step": "h",
            "regions": "",
            "system": "condor",
            "statanalysis_version": "0.8.0",
            "timestamp": True,
        },
        "samples": batch_samples,
        "condor": {"chicago": True, "memory": "4GB", "local_data": False},
    }
    batch_config_path = CONFIGS / "zll_environment_joint_full_batch.yml"
    batch_config_path.write_text(yaml.safe_dump(batch, sort_keys=False, default_flow_style=False))

    per_campaign = {}
    for generator in EXPECTED_FILES:
        per_campaign[generator] = {
            campaign: sum(n for (name, camp), n in file_counts.items() if name == generator and camp == campaign)
            for campaign in CAMPAIGNS
        }
    manifest = {
        "campaigns": list(CAMPAIGNS),
        "pfns": {generator: sum(per_campaign[generator].values()) for generator in EXPECTED_FILES},
        "pfns_by_campaign": per_campaign,
        "sumw_groups": dict(EXPECTED_SUMWEIGHTS),
        "total_batch_jobs": sum(split_jobs[name] * 3 for name in split_jobs),
        "source_sha256": {
            str(path): sha256(path)
            for path in (COMMON_LIST, COMMON_SUMWEIGHTS, POWHEG_LIST, POWHEG_SUMWEIGHTS, base_config_path)
        },
        "filtered_sha256": {
            str(filelist_path): sha256(filelist_path),
            str(sumweights_path): sha256(sumweights_path),
            str(production_config_path): sha256(production_config_path),
            str(batch_config_path): sha256(batch_config_path),
        },
        "filtered_filelist_rows": len(file_lines),
        "filtered_sumweights_rows": len(sumw_lines),
    }
    (RESULTS / "ZLL_ENVIRONMENT_INPUT_MANIFEST.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps(manifest, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
