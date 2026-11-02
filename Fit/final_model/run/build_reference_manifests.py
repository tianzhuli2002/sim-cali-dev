#!/usr/bin/env python3
"""Record exact inputs, outputs, trials and provenance for frozen references."""

from __future__ import annotations

import configparser
import csv
from datetime import datetime, timezone
import hashlib
from pathlib import Path
import subprocess

FIT = Path(__file__).resolve().parents[2]
FINAL = FIT / "final_model"
MANIFESTS = FINAL / "manifests"


def rows(path: Path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path: Path, records):
    if not records:
        raise ValueError(f"refusing to write empty manifest: {path}")
    fields = list(dict.fromkeys(key for record in records for key in record))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def file_record(model: str, role: str, path_text: str, note: str, known_sha=""):
    path = Path(path_text)
    if not path.is_file():
        raise FileNotFoundError(f"required exact reference file is missing: {path}")
    stat = path.stat()
    return {
        "model_name": model, "role": role, "path": str(path), "exists": "yes",
        "size_bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns,
        "sha256": known_sha, "notes": note,
    }


def setting_inputs(model: str, topology: str, sample_names: list[str], support_path: Path):
    settings = FINAL / "settings" / topology / f"{model}.ini"
    parser = configparser.ConfigParser(interpolation=None)
    parser.read(settings)
    postprocess = Path(parser["paths"]["postprocess_root"])
    source_root = postprocess / "splitByPt"
    results = []
    for sample in sample_names:
        sample_path = source_root / f"{sample}_run3.root"
        results.append(file_record(model, "fit_input", str(sample_path), f"{topology} fit source {sample}"))
    results.append(file_record(model, "support", str(support_path), "exact frozen support used for fit comparison"))
    results.append(file_record(model, "settings", str(settings), "human-readable accepted settings", sha256(settings)))
    config = FINAL / "configs" / topology / f"{model}.config"
    resolved = FINAL / "resolved" / topology / f"{model}.yaml"
    results.append(file_record(model, "generated_config", str(config), "preserved generated TREx config", sha256(config)))
    results.append(file_record(model, "resolved_settings", str(resolved), "preserved resolved settings snapshot", sha256(resolved)))
    return results


def main():
    MANIFESTS.mkdir(parents=True, exist_ok=True)
    inputs = []
    k1_source = FIT / "2026-10-04-c65-causal-shape-campaign/manifests/INPUTS.csv"
    old_k1_inputs = rows(k1_source)
    for row in old_k1_inputs:
        if row.get("exists", "").lower() != "true":
            continue
        inputs.append({"model_name": "K1_REFERENCE", **row})
    diagnostic_inputs = (
        ("C65_source_nominal", "/data/leet/FFTutorial/sim_cali_postprocess_1_10/all/ttbar_nonallhad_Sherpa_run3.root",
         "Nominal Sherpa MuonCalibrationRawGN2TruthParent and SV-state source"),
        ("C65_source_alternative", "/data/leet/FFTutorial/sim_cali_postprocess_1_10/all/ttbar_nonallhad_run3.root",
         "Alternative Powheg+Pythia MuonCalibrationRawGN2TruthParent and SV-state source"),
        ("tag_shell_nominal", "/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Sherpa_run3.root",
         "Full-stat nominal pretag shell and reconstruction source"),
        ("tag_shell_alternative", "/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_run3.root",
         "Full-stat alternative pretag shell and reconstruction source"),
        ("K1_component_reference", str(FIT / "2026-10-04-c65-causal-shape-campaign/diagnostics/source_decomposition/C65_COMPONENT_TEMPLATES.csv"),
         "K1 selected C65 component templates used for exact source and shell closure"),
    )
    for role, path_text, note in diagnostic_inputs:
        inputs.append(file_record("C65_RESOLUTION_DIAGNOSTICS", role, path_text, note))
    k1_support = FINAL / "manifests/K1_SUPPORT_REFERENCE.csv"
    if not k1_support.is_file():
        raise FileNotFoundError(f"required K1 frozen support is missing: {k1_support}")
    for model, setting, support in (
        ("Z3_REFERENCE", "zll", FIT / "2026-10-02-zll-tight-campaign/diagnostics/Z3_CvsLight70to65_rawGN2_65_SUPPORT.csv"),
        ("ZHF1_BC_TRUTH_ORACLE", "zll", FIT / "2026-10-02-zll-tight-campaign/diagnostics/Z3_CvsLight70to65_rawGN2_65_SUPPORT.csv"),
    ):
        parser = configparser.ConfigParser(interpolation=None)
        parser.read(FINAL / "settings/zll" / f"{model}.ini")
        samples = [x.strip() for section, key in (("zll_samples", "nominal"), ("zll_samples", "alternative"), ("zll_samples", "backgrounds"))
                   for x in parser[section][key].split(",") if x.strip()]
        inputs.extend(setting_inputs(model, setting, samples, support))
    inputs.extend(setting_inputs(
        "K1_REFERENCE", "ttbar",
        [],
        k1_support,
    ))
    write(MANIFESTS / "INPUTS.csv", inputs)

    fits = {row["model_name"]: row for row in rows(FINAL / "results/FIT_SUMMARY.csv")}
    outputs = []
    trials = []
    for model in ("K1_REFERENCE", "Z3_REFERENCE", "ZHF1_BC_TRUTH_ORACLE"):
        fit = fits[model]
        output_path = fit["fit_result_ROOT"]
        record = file_record(model, "fit_result_ROOT", output_path,
                             "existing historical fit ROOT; retained as read-only reference")
        outputs.append(record)
        trials.append({
            "model_name": model,
            "status": "ACCEPTED_REFERENCE" if model != "ZHF1_BC_TRUTH_ORACLE" else "DIAGNOSTIC_ONLY",
            "fit_status": fit.get("fit_status", ""), "covQual": fit.get("covQual", ""),
            "EDM": fit.get("EDM", ""), "fit_root": output_path,
            "settings": f"settings/{'ttbar' if model == 'K1_REFERENCE' else 'zll'}/{model}.ini",
            "generated_config": f"configs/{'ttbar' if model == 'K1_REFERENCE' else 'zll'}/{model}.config",
            "decision": "K1 baseline with C65 unresolved" if model == "K1_REFERENCE"
                        else "Z3 retained; 65-0 external transfer required" if model == "Z3_REFERENCE"
                        else "b/c truth-fixed closure oracle; not a measurement model",
        })
    a1_campaign = FIT / "2026-10-04-c65-resolution-campaign"
    a1_fit = next(
        row for row in rows(a1_campaign / "results/FIT_SUMMARY.csv")
        if row.get("trial") == "TTBAR_C65_SHAPE_A1"
    )
    a1_root = Path(a1_fit["fit_result_ROOT"])
    outputs.append(file_record(
        "TTBAR_C65_SHAPE_A1", "fit_result_ROOT", str(a1_root),
        "A1 rejected candidate fit ROOT; retained outside Git", sha256(a1_root),
    ))
    for role, relative, note in (
        ("A1_shape_endpoint_up_ROOT", "inputs/C65_BL_LB_SHAPE_A1/up/C65_BL_LB_SHAPE_A1_UP.root", "audited A1 up endpoint"),
        ("A1_shape_endpoint_down_ROOT", "inputs/C65_BL_LB_SHAPE_A1/down/C65_BL_LB_SHAPE_A1_DOWN.root", "audited nominal/down endpoint"),
    ):
        endpoint = a1_root.parents[2] / relative
        outputs.append(file_record(
            "TTBAR_C65_SHAPE_A1", role, str(endpoint), note, sha256(endpoint),
        ))
    trials.append({
        "model_name": "TTBAR_C65_SHAPE_A1", "status": "CANDIDATE_REJECTED",
        "fit_status": a1_fit.get("fit_status", ""), "covQual": a1_fit.get("covQual", ""),
        "EDM": a1_fit.get("EDM", ""), "fit_root": str(a1_root),
        "settings": "../2026-10-04-c65-resolution-campaign/settings/candidates/TTBAR_C65_SHAPE_A1.ini",
        "generated_config": "../2026-10-04-c65-resolution-campaign/configs/TTBAR_C65_SHAPE_A1.config",
        "decision": "Rejected for freeze: 1/4 C65 SFc pulls within 2; only 2/4 central values closer; Herwig check is source-level only",
    })
    for model, decision in (("TTBAR_REFERENCE", "NOT_RUN: A1 failed the C65 freeze gate"),
                            ("ZLL_REFERENCE", "NOT_RUN: external SFl65 transfer is required; no transfer model is defined"),
                            ("COMBINED_REFERENCE", "NOT_RUN: common-SF injection is gated")):
        trials.append({"model_name": model, "status": "NOT_RUN", "decision": decision})
    write(MANIFESTS / "OUTPUTS.csv", outputs)
    write(MANIFESTS / "TRIALS.csv", trials)

    branch = subprocess.check_output(["git", "branch", "--show-current"], cwd=FIT.parent, text=True).strip()
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=FIT.parent, text=True).strip()
    status = subprocess.check_output(["git", "status", "--short"], cwd=FIT.parent, text=True)
    timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    provenance = []
    for model in ("K1_REFERENCE", "Z3_REFERENCE", "ZHF1_BC_TRUTH_ORACLE", "TTBAR_C65_SHAPE_A1"):
        if model == "TTBAR_C65_SHAPE_A1":
            settings = FIT / "2026-10-04-c65-resolution-campaign/settings/candidates/TTBAR_C65_SHAPE_A1.ini"
            config = FIT / "2026-10-04-c65-resolution-campaign/configs/TTBAR_C65_SHAPE_A1.config"
            fit = a1_fit
        else:
            topology = "ttbar" if model == "K1_REFERENCE" else "zll"
            settings = FINAL / "settings" / topology / f"{model}.ini"
            config = FINAL / "configs" / topology / f"{model}.config"
            fit = fits[model]
        root = Path(fit["fit_result_ROOT"])
        root_stat = root.stat()
        provenance.append({
            "model_name": model, "git_branch": branch, "git_HEAD": head,
            "git_status_short_snapshot": status,
            "settings_path": str(settings), "settings_sha256": sha256(settings),
            "generated_config_path": str(config), "generated_config_sha256": sha256(config),
            "input_manifest": "manifests/INPUTS.csv", "fit_root_path": str(root),
            "fit_root_size_bytes": root_stat.st_size, "fit_root_mtime_ns": root_stat.st_mtime_ns,
            "timestamp_utc": timestamp,
        })
    write(MANIFESTS / "PROVENANCE.csv", provenance)
    print(f"wrote {len(inputs)} input records, {len(outputs)} output records, {len(trials)} trial records, {len(provenance)} provenance records")


if __name__ == "__main__":
    main()
