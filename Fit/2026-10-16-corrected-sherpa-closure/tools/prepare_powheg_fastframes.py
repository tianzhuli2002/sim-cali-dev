#!/usr/bin/env python3
"""Prepare the GN2v01-only full Powheg+Pythia Zll production inputs."""
from __future__ import annotations

import shutil
from pathlib import Path

import yaml


REPO = Path(__file__).resolve().parents[3]
CAMPAIGN = Path(__file__).resolve().parents[1]
OUTPUT_ROOT = Path("/data/leet/FFTutorial/output_histograms_sim_cali_Zll_Powheg_16_10")
SAMPLE_NAME = "Zll_Z_jets_Powheg_Pythia_run3"
REGION_NAMES = {
    "ZllCalibrationGN2NominalPtTruth",
    "ZllCalibrationGN2NominalPtJointTruth",
}
SUMWEIGHTS_INSTALL = Path("/tmp/sim_cali_powheg_install_fit_env")


def prepare_fastframes_config() -> Path:
    source = REPO / "FastFramesConfig" / "ZllCalibration.yml"
    output = CAMPAIGN / "configs" / "ZllCalibrationGN2NominalPowheg.yml"
    data = yaml.safe_load(source.read_text())

    available_regions = {region["name"] for region in data["regions"]}
    if not REGION_NAMES <= available_regions:
        raise RuntimeError(
            "source FastFrames config is missing required direct parent regions: "
            + ", ".join(sorted(REGION_NAMES - available_regions))
        )
    data["regions"] = [
        region for region in data["regions"] if region["name"] in REGION_NAMES
    ]

    general = data["general"]
    input_dir = CAMPAIGN / "inputs" / "powheg_2loszl"
    general["input_filelist_path"] = str(input_dir / "filelist.txt")
    general["input_sumweights_path"] = str(input_dir / "sum_of_weights.txt")
    general["output_path_histograms"] = str(OUTPUT_ROOT)
    general["output_path_ntuples"] = str(OUTPUT_ROOT / "ntuples")
    general["number_of_cpus"] = 4

    data["samples"] = [
        {
            "name": SAMPLE_NAME,
            "dsids": [601189, 601190],
            "campaigns": ["mc23a", "mc23d", "mc23e"],
            "simulation_type": "fullsim",
            "selection_suffix": (
                "(pass_ee_NOSYS ==1 || pass_mumu_NOSYS ==1) "
                "&& (ZMass_NOSYS>81 && ZMass_NOSYS<101) "
                "&& (LeadingJet_index_NOSYS !=-1) "
                "&& (leading_jet_pt_NOSYS>=20) && (ZPt_NOSYS>50)"
            ),
        }
    ]
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(yaml.safe_dump(data, sort_keys=False, width=120))
    return output


def prepare_custom_class() -> Path:
    source_lib = SUMWEIGHTS_INSTALL / "lib"
    required = (
        source_lib / "libCalibrator.so",
        source_lib / "libCalibrator.rootmap",
        source_lib / "libCalibrator_rdict.pcm",
    )
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError("isolated custom-class build is incomplete: " + ", ".join(missing))

    destination = CAMPAIGN / "custom_class"
    lib_dir = destination / "install" / "lib"
    build_dir = destination / "build"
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
    return destination


def prepare_batch_config(fastframes_config: Path, custom_class: Path) -> Path:
    output = CAMPAIGN / "configs" / "batch_powheg_2loszl.yml"
    batch = {
        "general": {
            "fastframes_path": "/home/leet/FF",
            "fastframes_config": str(fastframes_config),
            "custom_class_path": str(custom_class),
            "samples_to_run": SAMPLE_NAME,
            "split_n_jobs": 1,
            "step": "h",
            "system": "condor",
            "timestamp": True,
            "statanalysis_version": "0.8.0",
            "dry_run": False,
        },
        "condor": {
            "chicago": True,
            "flavour": "long",
            "memory": "16GB",
        },
        "rucio": {"setup": True},
        "kerberos": {"remote_eos_access": False},
        "samples": [{"name": SAMPLE_NAME, "split_n_jobs": 200}],
    }
    output.write_text(yaml.safe_dump(batch, sort_keys=False, width=120))
    return output


def main() -> None:
    fastframes_config = prepare_fastframes_config()
    custom_class = prepare_custom_class()
    batch_config = prepare_batch_config(fastframes_config, custom_class)
    print(f"FastFrames config: {fastframes_config}")
    print(f"Custom class package: {custom_class}")
    print(f"Batch config: {batch_config}")


if __name__ == "__main__":
    main()
