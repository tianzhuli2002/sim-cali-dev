#!/usr/bin/env python3
"""Write the isolated Zll truth-summary and batch configurations."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

import yaml

from qg_binning import PARENT_ETA_EDGES, PARENT_PT_EDGES


REPO = Path(__file__).resolve().parents[3]
CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10")
SAMPLES = {
    "powheg": {
        "name": "Zll_QG_PowhegPythia8",
        "generator": "Powheg+Pythia8",
        "dsids": [601189, 601190],
    },
    "sherpa": {
        "name": "Zll_QG_Sherpa",
        "generator": "Sherpa",
        "dsids": [700786, 700787, 700788, 700789, 700790, 700791],
    },
    "madgraph": {
        "name": "Zll_QG_MadGraphPythia8",
        "generator": "MadGraph+Pythia8",
        "dsids": list(range(558480, 558510)),
    },
}
CAMPAIGNS = ["mc23a", "mc23d", "mc23e"]
SELECTION_SUFFIX = (
    "(pass_ee_NOSYS ==1 || pass_mumu_NOSYS ==1) "
    "&& (ZMass_NOSYS>81 && ZMass_NOSYS<101) "
    "&& (LeadingJet_index_NOSYS !=-1) "
    "&& (leading_jet_pt_NOSYS>=20) && (ZPt_NOSYS>50)"
)


def qg_region() -> dict:
    return {
        "name": "ZllQGTruthSummary",
        "selection": "Zll_pass_calibration_NOSYS",
        "variables": [
            {
                "name": "qg_probe_pt",
                "title": "Zll q/g probe pT;p_{T} [GeV];Events",
                "definition": "jet_Zll_probe_pt_NOSYS",
                "type": "float",
                "binning": {"bin_edges": list(PARENT_PT_EDGES)},
            },
            {
                "name": "qg_probe_abs_eta",
                "title": "Zll q/g probe absolute eta;|#eta|;Events",
                "definition": "jet_Zll_probe_abs_eta_NOSYS",
                "type": "float",
                "binning": {"bin_edges": list(PARENT_ETA_EDGES)},
            },
            {
                "name": "qg_raw_pcbt_rank",
                "title": "Raw Zll probe PCBT rank;rank;Events",
                "definition": "jet_Zll_probe_GN2_pcbt_rank_qg",
                "type": "int",
                "binning": {"min": -1.5, "max": 6.5, "number_of_bins": 8},
            },
            {
                "name": "qg_raw_truth_flavour",
                "title": "Raw Zll probe TruthFlavour;TruthFlavour;Events",
                "definition": "jet_Zll_probe_truth_flavour_raw_NOSYS",
                "type": "int",
                "binning": {"min": -0.5, "max": 25.5, "number_of_bins": 26},
            },
            {
                "name": "qg_raw_parton_label",
                "title": "Raw Zll probe PartonTruthLabelID;PartonTruthLabelID;Events",
                "definition": "jet_Zll_probe_PartonTruthLabelID_NOSYS",
                "type": "int",
                "binning": {"min": -100.5, "max": 100.5, "number_of_bins": 201},
            },
            {
                "name": "qg_gn2_probability_status",
                "title": "GN2v01 probability validity;status;Events",
                "definition": "jet_Zll_probe_GN2_probability_status",
                "type": "int",
                "binning": {"min": -0.5, "max": 5.5, "number_of_bins": 6},
            },
        ],
        "histograms_nd": [
            {
                "variables": [
                    "qg_probe_pt",
                    "qg_probe_abs_eta",
                    "qg_raw_pcbt_rank",
                    "qg_raw_truth_flavour",
                    "qg_raw_parton_label",
                    "qg_gn2_probability_status",
                ]
            }
        ],
    }


def prepare_custom_class(custom_class: Path, install_prefix: Path) -> Path:
    source_lib = install_prefix / "lib"
    required = (
        source_lib / "libCalibrator.so",
        source_lib / "libCalibrator.rootmap",
        source_lib / "libCalibrator_rdict.pcm",
    )
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "isolated custom-class install is incomplete: " + ", ".join(missing)
        )

    lib_dir = custom_class / "install" / "lib"
    build_dir = custom_class / "build"
    lib_dir.mkdir(parents=True, exist_ok=True)
    build_dir.mkdir(parents=True, exist_ok=True)
    for source in required:
        shutil.copy2(source, lib_dir / source.name)

    setup = build_dir / "setup.sh"
    setup.write_text(
        "#!/usr/bin/env bash\n"
        'custom_class_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"\n'
        'export LD_LIBRARY_PATH="${custom_class_root}/install/lib:${LD_LIBRARY_PATH:-}"\n'
    )
    setup.chmod(0o755)
    return custom_class


def write_configs(
    input_dir: Path,
    output_dir: Path,
    custom_class: Path,
    jobs: int,
    install_prefix: Path,
) -> None:
    required = [
        input_dir / "filelist.txt",
        input_dir / "sum_of_weights.txt",
        input_dir / "PMGxsecDB_mc23_qg.txt",
    ]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing exact q/g input metadata: " + ", ".join(missing))
    if jobs < 1:
        raise ValueError("split job count must be positive")
    custom_class = prepare_custom_class(custom_class, install_prefix)

    source = REPO / "FastFramesConfig" / "ZllCalibration.yml"
    data = yaml.safe_load(source.read_text())
    general = data["general"]
    general["input_filelist_path"] = str(input_dir / "filelist.txt")
    general["input_sumweights_path"] = str(input_dir / "sum_of_weights.txt")
    general["xsection_files"] = [
        {
            "files": [str(input_dir / "PMGxsecDB_mc23_qg.txt")],
            "campaigns": CAMPAIGNS,
        }
    ]
    general["output_path_histograms"] = str(output_dir / "histograms")
    general["output_path_ntuples"] = str(output_dir / "ntuples")
    general["default_sumweights"] = "NOSYS"
    general["default_event_weights"] = (
        "weight_mc_NOSYS * weight_pileup_NOSYS * weight_jvt_effSF_NOSYS "
        "* weight_leptonSF_tight_NOSYS * globalTriggerEffSF_NOSYS"
    )
    general["number_of_cpus"] = 4

    data["regions"] = [qg_region()]
    data["samples"] = [
        {
            "name": item["name"],
            "dsids": item["dsids"],
            "campaigns": CAMPAIGNS,
            "simulation_type": "fullsim",
            "selection_suffix": SELECTION_SUFFIX,
        }
        for item in SAMPLES.values()
    ]

    config_path = CAMPAIGN / "configs" / "ZllQGTruthSummary.yml"
    config_path.parent.mkdir(parents=True, exist_ok=True)
    config_path.write_text(yaml.safe_dump(data, sort_keys=False, width=120))

    count_data = yaml.safe_load(yaml.safe_dump(data, sort_keys=False))
    count_data["general"]["output_path_histograms"] = str(
        output_dir / "histograms_unweighted"
    )
    count_data["general"]["default_event_weights"] = "1."
    count_data["general"]["normalise_to_luminosity"] = False
    count_config_path = CAMPAIGN / "configs" / "ZllQGTruthSummaryCounts.yml"
    count_config_path.write_text(yaml.safe_dump(count_data, sort_keys=False, width=120))

    batch_dir = CAMPAIGN / "configs"
    batch_dir.mkdir(parents=True, exist_ok=True)
    for key, item in SAMPLES.items():
        batch = {
            "general": {
                "fastframes_path": "/home/leet/FF",
                "fastframes_config": str(config_path),
                "custom_class_path": str(custom_class),
                "samples_to_run": item["name"],
                "split_n_jobs": 1,
                "step": "h",
                "system": "condor",
                "timestamp": True,
                "statanalysis_version": "0.8.0",
                "dry_run": False,
            },
            "condor": {"chicago": True, "flavour": "long", "memory": "16GB"},
            "rucio": {"setup": True},
            "kerberos": {"remote_eos_access": False},
            "samples": [{"name": item["name"], "split_n_jobs": jobs}],
        }
        (batch_dir / f"batch_zll_qg_{key}.yml").write_text(
            yaml.safe_dump(batch, sort_keys=False, width=120)
        )
        count_batch = yaml.safe_load(yaml.safe_dump(batch, sort_keys=False))
        count_batch["general"]["fastframes_config"] = str(count_config_path)
        (batch_dir / f"batch_zll_qg_counts_{key}.yml").write_text(
            yaml.safe_dump(count_batch, sort_keys=False, width=120)
        )
    print(f"FastFrames config: {config_path}")
    print(f"Unweighted count config: {count_config_path}")
    print(f"Weighted batch configs: {batch_dir}/batch_zll_qg_*.yml")
    print(f"Count batch configs: {batch_dir}/batch_zll_qg_counts_*.yml")


def write_smoke_configs(input_dir: Path, output_dir: Path, custom_class: Path) -> None:
    source_config = CAMPAIGN / "configs" / "ZllQGTruthSummary.yml"
    if not source_config.is_file():
        raise FileNotFoundError(
            f"missing parent FastFrames config {source_config}; prepare the main configs first"
        )
    base = yaml.safe_load(source_config.read_text())
    smoke_root = output_dir / "smoke"

    for key, item in SAMPLES.items():
        source_filelist = input_dir / f"{key}_filelist.txt"
        if not source_filelist.is_file():
            raise FileNotFoundError(f"missing exact {key} filelist {source_filelist}")
        candidates = []
        for line in source_filelist.read_text().splitlines():
            fields = line.split()
            if len(fields) != 4:
                raise ValueError(f"malformed filelist row in {source_filelist}: {line}")
            dsid, campaign, simulation_type, pfn = fields
            if int(dsid) in item["dsids"] and campaign in CAMPAIGNS:
                candidates.append((dsid, campaign, simulation_type, pfn, line))
        if not candidates:
            raise RuntimeError(f"no exact sample rows found for {key} in {source_filelist}")

        dsid, _campaign, _simulation_type, _pfn, row = candidates[0]
        smoke_filelist = smoke_root / f"{key}_filelist.txt"
        smoke_filelist.parent.mkdir(parents=True, exist_ok=True)
        smoke_filelist.write_text(row + "\n")

        data = yaml.safe_load(yaml.safe_dump(base, sort_keys=False))
        data["general"]["input_filelist_path"] = str(smoke_filelist)
        data["general"]["output_path_histograms"] = str(smoke_root / key / "histograms")
        data["general"]["output_path_ntuples"] = str(smoke_root / key / "ntuples")
        data["samples"] = [
            {
                **item_sample,
                "dsids": [int(dsid)],
                "campaigns": CAMPAIGNS,
                "simulation_type": "fullsim",
            }
            for item_sample in base["samples"]
            if item_sample["name"] == item["name"]
        ]
        if len(data["samples"]) != 1:
            raise RuntimeError(f"expected one configured sample for {key}")

        config_path = CAMPAIGN / "configs" / f"smoke_zll_qg_{key}.yml"
        config_path.write_text(yaml.safe_dump(data, sort_keys=False, width=120))
        batch = {
            "general": {
                "fastframes_path": "/home/leet/FF",
                "fastframes_config": str(config_path),
                "custom_class_path": str(custom_class),
                "samples_to_run": item["name"],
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
            "samples": [{"name": item["name"], "split_n_jobs": 1}],
        }
        batch_path = CAMPAIGN / "configs" / f"batch_smoke_zll_qg_{key}.yml"
        batch_path.write_text(yaml.safe_dump(batch, sort_keys=False, width=120))

        count_data = yaml.safe_load(yaml.safe_dump(data, sort_keys=False))
        count_data["general"]["output_path_histograms"] = str(
            smoke_root / key / "counts" / "histograms"
        )
        count_data["general"]["default_event_weights"] = "1."
        count_data["general"]["normalise_to_luminosity"] = False
        count_config_path = CAMPAIGN / "configs" / f"smoke_zll_qg_counts_{key}.yml"
        count_config_path.write_text(yaml.safe_dump(count_data, sort_keys=False, width=120))

        count_batch = yaml.safe_load(yaml.safe_dump(batch, sort_keys=False))
        count_batch["general"]["fastframes_config"] = str(count_config_path)
        count_batch_path = CAMPAIGN / "configs" / f"batch_smoke_zll_qg_counts_{key}.yml"
        count_batch_path.write_text(
            yaml.safe_dump(count_batch, sort_keys=False, width=120)
        )
        print(f"{key} smoke PFN: {pfn}")
        print(f"{key} smoke config: {config_path}")
        print(f"{key} smoke batch: {batch_path}")
        print(f"{key} unweighted smoke config: {count_config_path}")
        print(f"{key} unweighted smoke batch: {count_batch_path}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_OUTPUT / "inputs")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--custom-class", type=Path, default=DEFAULT_OUTPUT / "custom_class")
    parser.add_argument(
        "--install-prefix", type=Path, default=DEFAULT_OUTPUT / "custom_install"
    )
    parser.add_argument("--jobs", type=int, default=200)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    if args.smoke:
        write_smoke_configs(args.input_dir, args.output_dir, args.custom_class)
    else:
        write_configs(
            args.input_dir,
            args.output_dir,
            args.custom_class,
            args.jobs,
            args.install_prefix,
        )


if __name__ == "__main__":
    main()
