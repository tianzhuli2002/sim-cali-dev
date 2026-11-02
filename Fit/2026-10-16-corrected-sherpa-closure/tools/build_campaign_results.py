#!/usr/bin/env python3
"""Extract the exact-fit manifest and ttbar model comparison tables.

Run from Fit/ after sourcing setup.sh so PyROOT can read TREx results.
The inventory below is intentionally explicit: each row names one reviewed
settings/config/result chain and its physical process semantics.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import re

import ROOT


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
STORAGE_16_10 = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10")
STORAGE_1_10 = Path("/home/leet/FF/campaign_outputs/sim_cali_fit_1_10")
OLD_CLOSURE = FIT_DIR / "2026-10-07-fit-convergence" / "closure_cause_audit" / "corrected_sherpa"
OLD_RECOVERY = OLD_CLOSURE / "recovery_2026_10_15"
TTBAR_TRUTH = RESULTS / "TTBAR_GENERATOR_TRUTH.csv"


def _output_root(base: Path, fit_name: str, job_name: str | None = None) -> Path:
    job = job_name or fit_name
    return base / fit_name / "trex" / f"SIM_CAL_GN2v01_PCBT_HyPER_{job}" / "Fits" / f"SIM_CAL_GN2v01_PCBT_HyPER_{job}.root"


def inventory() -> list[dict]:
    matched = CAMPAIGN / "settings" / "matched_ttbar_ladder"
    original = CAMPAIGN / "settings"
    old_split = (
        STORAGE_1_10
        / "2026-10-07-fit-convergence"
        / "corrected_sherpa_recovered_2026_10_15"
        / "fit"
        / "K1_CORRECTED_SHERPA_SL_FIXED_PPDL"
        / "trex"
        / "SIM_CAL_GN2v01_PCBT_HyPER_K1_CORRECTED_SHERPA_SL_FIXED_PPDL"
        / "Fits"
        / "SIM_CAL_GN2v01_PCBT_HyPER_K1_CORRECTED_SHERPA_SL_FIXED_PPDL.root"
    )
    rows = [
        {
            "fit_id": "ttbar_sherpa_pythia_bnf3_lcl",
            "topology": "ttbar",
            "generator_comparison": "Sherpa_SL_to_Pythia_SL",
            "comparison_role": "primary_corrected_split",
            "settings": matched / "ttbar_sherpa_pythia_bnf3_lcl.ini",
            "config": STORAGE_16_10 / "ttbar_sherpa_pythia_bnf3_lcl" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_lcl_C2_SPLIT.config",
            "result": old_split,
            "nominal_source": "ttbar_nonallhad_SherpaSL_run3 + fixed ttbar_dilep_PPy8_fixed_run3",
            "alternative_source": "ttbar_nonallhad_run3 (Pythia full; pseudodata)",
            "process_semantics": "Pseudodata is Pythia SL+DL; model is SF/NF-weighted Sherpa SL plus fixed Pythia DL and common backgrounds. Fixed PPDL blocks receive no SF/NF factor.",
            "bnf_model": "BNF3; [20,60), [60,140), [140,400)",
            "w_composition_model": "fixed shared lcl",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "reused exact split-C2 fit; inputs verified against canonical 16_10 source histograms",
            "primary_comparison": True,
        },
        {
            "fit_id": "ttbar_sherpa_pythia_bnf3_1c",
            "topology": "ttbar",
            "generator_comparison": "Sherpa_SL_to_Pythia_SL",
            "comparison_role": "primary_corrected_split",
            "settings": matched / "ttbar_sherpa_pythia_bnf3_1c.ini",
            "config": STORAGE_16_10 / "ttbar_sherpa_pythia_bnf3_1c" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_1c_C2_SPLIT.config",
            "result": _output_root(STORAGE_16_10, "ttbar_sherpa_pythia_bnf3_1c", "ttbar_sherpa_pythia_bnf3_1c_C2_SPLIT"),
            "nominal_source": "ttbar_nonallhad_SherpaSL_run3 + fixed ttbar_dilep_PPy8_fixed_run3",
            "alternative_source": "ttbar_nonallhad_run3 (Pythia full; pseudodata)",
            "process_semantics": "Pseudodata is Pythia SL+DL; model is SF/NF-weighted Sherpa SL plus fixed Pythia DL and common backgrounds. Fixed PPDL blocks receive no SF/NF factor.",
            "bnf_model": "BNF3; [20,60), [60,140), [140,400)",
            "w_composition_model": "ordinary one_charm_ratio, 4 pT parameters",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "executed current campaign with strict C2 split transform",
            "primary_comparison": True,
        },
        {
            "fit_id": "ttbar_sherpa_pythia_bnf3_r1c",
            "topology": "ttbar",
            "generator_comparison": "Sherpa_SL_to_Pythia_SL",
            "comparison_role": "primary_corrected_split",
            "settings": matched / "ttbar_sherpa_pythia_bnf3_r1c.ini",
            "config": STORAGE_16_10 / "ttbar_sherpa_pythia_bnf3_r1c" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_r1c_C2_SPLIT.config",
            "result": _output_root(STORAGE_16_10, "ttbar_sherpa_pythia_bnf3_r1c", "ttbar_sherpa_pythia_bnf3_r1c_C2_SPLIT"),
            "nominal_source": "ttbar_nonallhad_SherpaSL_run3 + fixed ttbar_dilep_PPy8_fixed_run3",
            "alternative_source": "ttbar_nonallhad_run3 (Pythia full; pseudodata)",
            "process_semantics": "Pseudodata is Pythia SL+DL; model is SF/NF-weighted Sherpa SL plus fixed Pythia DL and common backgrounds. Fixed PPDL blocks receive no SF/NF factor.",
            "bnf_model": "BNF3; [20,60), [60,140), [140,400)",
            "w_composition_model": "total_preserving_r1c, inclusive one_charm parameter",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "executed current campaign with strict C2 split transform",
            "primary_comparison": True,
        },
        {
            "fit_id": "ttbar_sherpa_pythia_bnf2_lcl_bridge",
            "topology": "ttbar",
            "generator_comparison": "Sherpa_SL_to_Pythia_SL",
            "comparison_role": "bridge_sherpa_bnf2_fixed_lcl",
            "settings": matched / "ttbar_sherpa_pythia_bnf2_lcl_bridge.ini",
            "config": STORAGE_16_10 / "ttbar_sherpa_pythia_bnf2_lcl_bridge" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf2_lcl_bridge_C2_SPLIT.config",
            "result": _output_root(STORAGE_16_10, "ttbar_sherpa_pythia_bnf2_lcl_bridge", "ttbar_sherpa_pythia_bnf2_lcl_bridge_C2_SPLIT"),
            "nominal_source": "ttbar_nonallhad_SherpaSL_run3 + fixed ttbar_dilep_PPy8_fixed_run3",
            "alternative_source": "ttbar_nonallhad_run3 (Pythia full; pseudodata)",
            "process_semantics": "Pseudodata is Pythia SL+DL; model is SF/NF-weighted Sherpa SL plus fixed Pythia DL and common backgrounds. Fixed PPDL blocks receive no SF/NF factor.",
            "bnf_model": "BNF2; [20,140), [140,400)",
            "w_composition_model": "fixed shared lcl",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "executed BNF bridge with strict C2 split transform",
            "primary_comparison": False,
            "bridge_comparison": True,
        },
        {
            "fit_id": "ttbar_herwig_pythia_bnf2_lcl",
            "topology": "ttbar",
            "generator_comparison": "Herwig_full_to_Pythia_full",
            "comparison_role": "primary_herwig_full_process",
            "settings": original / "ttbar_herwig_pythia_alt.ini",
            "config": STORAGE_16_10 / "ttbar_herwig_pythia_alt" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.config",
            "result": _output_root(STORAGE_16_10, "ttbar_herwig_pythia_alt"),
            "nominal_source": "ttbar_nonallhad_Herwig_run3 (DSIDs 601414,601415)",
            "alternative_source": "ttbar_nonallhad_run3 (DSIDs 601229,601230; Pythia full)",
            "process_semantics": "Inclusive non-allhad Herwig model against inclusive non-allhad Pythia pseudodata; both source definitions include the single-lepton and dilepton DSID pair.",
            "bnf_model": "BNF2; [20,140), [140,400)",
            "w_composition_model": "fixed shared lcl",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "reused current 16_10 fit",
            "primary_comparison": True,
        },
        {
            "fit_id": "ttbar_herwig_pythia_bnf3_lcl_bridge",
            "topology": "ttbar",
            "generator_comparison": "Herwig_full_to_Pythia_full",
            "comparison_role": "bridge_herwig_bnf3_fixed_lcl",
            "settings": matched / "ttbar_herwig_pythia_bnf3_lcl_bridge.ini",
            "config": STORAGE_16_10 / "ttbar_herwig_pythia_bnf3_lcl_bridge" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_bnf3_lcl_bridge.config",
            "result": _output_root(STORAGE_16_10, "ttbar_herwig_pythia_bnf3_lcl_bridge"),
            "nominal_source": "ttbar_nonallhad_Herwig_run3 (DSIDs 601414,601415)",
            "alternative_source": "ttbar_nonallhad_run3 (DSIDs 601229,601230; Pythia full)",
            "process_semantics": "Inclusive non-allhad Herwig model against inclusive non-allhad Pythia pseudodata; both source definitions include the single-lepton and dilepton DSID pair.",
            "bnf_model": "BNF3; [20,60), [60,140), [140,400)",
            "w_composition_model": "fixed shared lcl",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "executed BNF bridge",
            "primary_comparison": False,
            "bridge_comparison": True,
        },
        {
            "fit_id": "ttbar_herwig_pythia_bnf2_1c",
            "topology": "ttbar",
            "generator_comparison": "Herwig_full_to_Pythia_full",
            "comparison_role": "primary_herwig_full_process",
            "settings": original / "ttbar_herwig_pythia_alt_1c.ini",
            "config": STORAGE_16_10 / "ttbar_herwig_pythia_alt_1c" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_1c.config",
            "result": _output_root(STORAGE_16_10, "ttbar_herwig_pythia_alt_1c"),
            "nominal_source": "ttbar_nonallhad_Herwig_run3 (DSIDs 601414,601415)",
            "alternative_source": "ttbar_nonallhad_run3 (DSIDs 601229,601230; Pythia full)",
            "process_semantics": "Inclusive non-allhad Herwig model against inclusive non-allhad Pythia pseudodata; both source definitions include the single-lepton and dilepton DSID pair.",
            "bnf_model": "BNF2; [20,140), [140,400)",
            "w_composition_model": "ordinary one_charm_ratio, 4 pT parameters",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "reused current 16_10 fit",
            "primary_comparison": True,
        },
        {
            "fit_id": "ttbar_herwig_pythia_bnf2_r1c",
            "topology": "ttbar",
            "generator_comparison": "Herwig_full_to_Pythia_full",
            "comparison_role": "primary_herwig_full_process",
            "settings": original / "ttbar_herwig_pythia_alt_r1c.ini",
            "config": STORAGE_16_10 / "ttbar_herwig_pythia_alt_r1c" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_r1c.config",
            "result": _output_root(STORAGE_16_10, "ttbar_herwig_pythia_alt_r1c"),
            "nominal_source": "ttbar_nonallhad_Herwig_run3 (DSIDs 601414,601415)",
            "alternative_source": "ttbar_nonallhad_run3 (DSIDs 601229,601230; Pythia full)",
            "process_semantics": "Inclusive non-allhad Herwig model against inclusive non-allhad Pythia pseudodata; both source definitions include the single-lepton and dilepton DSID pair.",
            "bnf_model": "BNF2; [20,140), [140,400)",
            "w_composition_model": "total_preserving_r1c, inclusive one_charm parameter",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "reused current 16_10 fit",
            "primary_comparison": True,
        },
        {
            "fit_id": "K1_CORRECTED_SHERPA_HYBRID",
            "topology": "ttbar",
            "generator_comparison": "Sherpa_SL_plus_fixed_PPDL_to_Pythia_full",
            "comparison_role": "merged_hybrid_approximation",
            "settings": OLD_RECOVERY / "settings" / "K1_CORRECTED_SHERPA_HYBRID.ini",
            "config": STORAGE_16_10 / "K1_CORRECTED_SHERPA_HYBRID" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_K1_CORRECTED_SHERPA_HYBRID.config",
            "result": _output_root(STORAGE_16_10, "K1_CORRECTED_SHERPA_HYBRID"),
            "nominal_source": "merged ttbar_nonallhad_SherpaSL_PPy8DL_run3",
            "alternative_source": "ttbar_nonallhad_run3 (Pythia full; pseudodata)",
            "process_semantics": "Merged hybrid approximation: Sherpa SL and fixed Pythia DL share one nominal template source, so SF/NF factors also attach to the Pythia DL component.",
            "bnf_model": "BNF3",
            "w_composition_model": "fixed shared lcl",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "reused current 16_10 fit; merged semantics verified from config",
            "primary_comparison": False,
        },
        {
            "fit_id": "ttbar_sherpa_pythia_alt_1c",
            "topology": "ttbar",
            "generator_comparison": "Sherpa_full_to_Pythia_full",
            "comparison_role": "full_sherpa_legacy",
            "settings": original / "ttbar_sherpa_pythia_alt_1c.ini",
            "config": STORAGE_16_10 / "ttbar_sherpa_pythia_alt_1c" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_alt_1c.config",
            "result": _output_root(STORAGE_16_10, "ttbar_sherpa_pythia_alt_1c"),
            "nominal_source": "ttbar_nonallhad_Sherpa_run3",
            "alternative_source": "ttbar_nonallhad_run3",
            "process_semantics": "Full inclusive Sherpa-to-Pythia comparison. This is distinct from the corrected Sherpa-SL plus fixed-PPDL split model.",
            "bnf_model": "BNF3",
            "w_composition_model": "ordinary one_charm_ratio",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "reused current 16_10 fit; not pooled with corrected split comparison",
            "primary_comparison": False,
        },
        {
            "fit_id": "ttbar_sherpa_pythia_alt_r1c",
            "topology": "ttbar",
            "generator_comparison": "Sherpa_full_to_Pythia_full",
            "comparison_role": "full_sherpa_legacy",
            "settings": original / "ttbar_sherpa_pythia_alt_r1c.ini",
            "config": STORAGE_16_10 / "ttbar_sherpa_pythia_alt_r1c" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_alt_r1c.config",
            "result": _output_root(STORAGE_16_10, "ttbar_sherpa_pythia_alt_r1c"),
            "nominal_source": "ttbar_nonallhad_Sherpa_run3",
            "alternative_source": "ttbar_nonallhad_run3",
            "process_semantics": "Full inclusive Sherpa-to-Pythia comparison. This is distinct from the corrected Sherpa-SL plus fixed-PPDL split model.",
            "bnf_model": "BNF3",
            "w_composition_model": "total_preserving_r1c, inclusive one_charm parameter",
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "region_count": 456,
            "likelihood_bin_count": 868,
            "execution_origin": "reused current 16_10 fit; not pooled with corrected split comparison",
            "primary_comparison": False,
        },
    ]
    return rows


def _read_fit(path: Path):
    if not path.is_file():
        return None
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot read TREx fit result: {path}")
    try:
        fit_result = handle.Get("RooEvaluatorWrapper")
        if not fit_result or not hasattr(fit_result, "floatParsFinal"):
            raise RuntimeError(f"Missing RooFitResult in {path}")
        pars = fit_result.floatParsFinal()
        parameters = {}
        for index in range(pars.getSize()):
            parameter = pars.at(index)
            parameters[parameter.GetName()] = {
                "value": float(parameter.getVal()),
                "error": float(parameter.getError()),
                "index": index,
            }
        matrix = fit_result.correlationMatrix()
        correlations = [
            [float(matrix(i, j)) for j in range(pars.getSize())]
            for i in range(pars.getSize())
        ]
        counts = {
            "SFb": sum(name.startswith("SFb_") for name in parameters),
            "SFc": sum(name.startswith("SFc_") for name in parameters),
            "gamma": sum(name.lower().startswith("gamma") for name in parameters),
            "Norm": sum(name.startswith("Norm_") for name in parameters),
            "Ratio": sum(name.startswith("Ratio_") for name in parameters),
            "WAntiMigration": sum(name.startswith("WAntiMigration_") for name in parameters),
            "other": 0,
        }
        counts["other"] = len(parameters) - sum(counts.values())
        return {
            "status": int(fit_result.status()),
            "covQual": int(fit_result.covQual()),
            "EDM": float(fit_result.edm()),
            "NLL": float(fit_result.minNll()),
            "floating_parameters": len(parameters),
            "parameter_counts": counts,
            "parameters": parameters,
            "correlations": correlations,
        }
    finally:
        handle.Close()


def _load_csv(path: Path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _write_manifest(records: list[dict], fits: dict[str, dict | None]):
    columns = [
        "fit_id", "topology", "generator_comparison", "comparison_role", "settings_path",
        "generated_config_path", "result_path", "nominal_source", "alternative_source",
        "process_semantics", "bnf_model", "w_composition_model", "pt_bins",
        "channel_count", "likelihood_bin_count", "floating_parameters", "parameter_inventory",
        "fit_status", "covQual", "EDM", "NLL", "execution_origin", "primary_comparison",
        "record_status",
    ]
    rows = []
    for record in records:
        fit = fits[record["fit_id"]]
        row = {
            "fit_id": record["fit_id"],
            "topology": record["topology"],
            "generator_comparison": record["generator_comparison"],
            "comparison_role": record["comparison_role"],
            "settings_path": str(record["settings"]),
            "generated_config_path": str(record["config"]),
            "result_path": str(record["result"]),
            "nominal_source": record["nominal_source"],
            "alternative_source": record["alternative_source"],
            "process_semantics": record["process_semantics"],
            "bnf_model": record["bnf_model"],
            "w_composition_model": record["w_composition_model"],
            "pt_bins": record["pt_bins"],
            "channel_count": record["region_count"],
            "likelihood_bin_count": record["likelihood_bin_count"],
            "floating_parameters": fit["floating_parameters"] if fit else "",
            "parameter_inventory": json.dumps(fit["parameter_counts"], sort_keys=True) if fit else "",
            "fit_status": fit["status"] if fit else "",
            "covQual": fit["covQual"] if fit else "",
            "EDM": fit["EDM"] if fit else "",
            "NLL": fit["NLL"] if fit else "",
            "execution_origin": record["execution_origin"],
            "primary_comparison": record["primary_comparison"],
            "record_status": "fit_result_read" if fit else "result_missing",
        }
        rows.append(row)
    zll_comparison = RESULTS / "ZLL_MODEL_COMPARISON.csv"
    if not zll_comparison.is_file():
        raise FileNotFoundError(
            f"Build the Zll result table first: {zll_comparison}"
        )
    zll_rows = _load_csv(zll_comparison)
    zll_records = {}
    for item in zll_rows:
        zll_records.setdefault(item["fit_id"], item)
    for fit_id, item in zll_records.items():
        result_path = Path(item["result_path"])
        fit = _read_fit(result_path)
        if fit is None:
            raise FileNotFoundError(f"Missing Zll fit result for manifest: {result_path}")
        names = fit["parameters"]
        inventory = {
            "SFb": sum(name.startswith("SFb_") for name in names),
            "SFc": sum(name.startswith("SFc_") for name in names),
            "SFl": sum(name.startswith("SFl_") for name in names),
            "gamma": sum(name.lower().startswith("gamma") for name in names),
            "Norm": sum(name.startswith("Norm_") for name in names),
            "Ratio": sum(name.startswith(("Ratio_", "R1c_")) for name in names),
            "other": 0,
        }
        inventory["other"] = len(names) - sum(inventory.values())
        is_historical = item["comparison_scope"].startswith("historical")
        rows.append({
            "fit_id": fit_id,
            "topology": "zll_reference" if is_historical else "zll",
            "generator_comparison": item["generator_comparison"],
            "comparison_role": item["comparison_scope"],
            "settings_path": item["settings_path"],
            "generated_config_path": item["config_path"],
            "result_path": item["result_path"],
            "nominal_source": (
                "Zll_Z_jets_Sherpa + Zll_VBS + Zll_W_jets_Sherpa + Zll_ttbar + Zll_ZZ + Zll_WZ + Zll_single_top"
            ),
            "alternative_source": (
                "Zll_Z_jets_MadGraph + same configured backgrounds"
                if not is_historical else "Zll_Z_jets_MadGraph plus same backgrounds; historical standalone fit"
            ),
            "process_semantics": (
                "standalone Zll alternative-MC target: MadGraph Z+jets plus common nominal backgrounds; model Sherpa Z+jets plus those same backgrounds"
                if not is_historical else "reused standalone Zll Sherpa-to-MadGraph fit; historical HIER3 region model"
            ),
            "bnf_model": "not_applicable",
            "w_composition_model": item["model"],
            "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
            "channel_count": item["region_count"],
            "likelihood_bin_count": item["likelihood_bin_count"],
            "floating_parameters": fit["floating_parameters"],
            "parameter_inventory": json.dumps(inventory, sort_keys=True),
            "fit_status": fit["status"],
            "covQual": fit["covQual"],
            "EDM": fit["EDM"],
            "NLL": fit["NLL"],
            "execution_origin": item["execution_origin"],
            "primary_comparison": fit_id == "zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed",
            "record_status": "fit_result_read",
        })

    injection_summary = RESULTS / "ZLL_INJECTION_RECOVERY_SUMMARY.csv"
    if injection_summary.is_file():
        for item in _load_csv(injection_summary):
            result_path = Path(item["result_path"])
            fit = _read_fit(result_path)
            if fit is None:
                raise FileNotFoundError(f"Missing Zll injection fit result for manifest: {result_path}")
            names = fit["parameters"]
            inventory = {
                "SFb": sum(name.startswith("SFb_") for name in names),
                "SFc": sum(name.startswith("SFc_") for name in names),
                "SFl": sum(name.startswith("SFl_") for name in names),
                "gamma": sum(name.lower().startswith("gamma") for name in names),
                "Norm": sum(name.startswith("Norm_") for name in names),
                "Ratio": sum(name.startswith(("Ratio_", "R1c_")) for name in names),
                "other": 0,
            }
            inventory["other"] = len(names) - sum(inventory.values())
            rows.append({
                "fit_id": item["fit_id"],
                "topology": "zll_asimov_injection",
                "generator_comparison": "Sherpa nominal-model Asimov self-closure",
                "comparison_role": "injection_recovery",
                "settings_path": item["settings_path"],
                "generated_config_path": item["config_path"],
                "result_path": item["result_path"],
                "nominal_source": (
                    "Zll_Z_jets_Sherpa + Zll_VBS + Zll_W_jets_Sherpa + Zll_ttbar "
                    "+ Zll_ZZ + Zll_WZ + Zll_single_top"
                ),
                "alternative_source": item["injection_parameters"],
                "process_semantics": (
                    "TREx Asimov generated from the nominal Sherpa-plus-background model at the "
                    "listed light-SF injection; b and c fixed to one; fit starts reset to one"
                ),
                "bnf_model": "not_applicable",
                "w_composition_model": item["model"],
                "pt_bins": "[20,40),[40,60),[60,140),[140,400)",
                "channel_count": item["region_count"],
                "likelihood_bin_count": item["likelihood_bin_count"],
                "floating_parameters": fit["floating_parameters"],
                "parameter_inventory": json.dumps(inventory, sort_keys=True),
                "fit_status": fit["status"],
                "covQual": fit["covQual"],
                "EDM": fit["EDM"],
                "NLL": fit["NLL"],
                "execution_origin": item["execution_origin"],
                "primary_comparison": False,
                "record_status": "fit_result_read",
            })

    with (RESULTS / "FIT_MANIFEST.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def _correlation(fit: dict, first: str, second: str) -> float | None:
    parameters = fit["parameters"]
    if first not in parameters or second not in parameters:
        return None
    i = parameters[first]["index"]
    j = parameters[second]["index"]
    return fit["correlations"][i][j]


def _truth_index():
    rows = _load_csv(TTBAR_TRUTH)
    return {
        (
            row["generator_comparison"], row["flavour"], row["working_point"],
            int(row["pt_low"]), int(row["pt_high"]),
        ): row
        for row in rows
    }


def _profile_truth_index():
    rows = _load_csv(OLD_RECOVERY / "TTBAR_C1_C2_TRUTH_RESIDUAL_COMPARISON.csv")
    output = {}
    for row in rows:
        if not row["parameter"].startswith("SFc_"):
            continue
        output[row["parameter"]] = row
    return output


def _paired_truth_index():
    rows = _load_csv(OLD_RECOVERY / "TTBAR_C1_C2_PAIRED_FIT_TRUTH_COVARIANCE_DIAGONAL.csv")
    return {row["parameter"]: row for row in rows if row["scenario"] == "C2_split"}


SF_RE = re.compile(r"^SF([bc])_pcbt(\d+)_(\d+)_(\d+)$")


def _write_comparisons(records: list[dict], fits: dict[str, dict | None]):
    truth = _truth_index()
    profile_truth = _profile_truth_index()
    paired_truth = _paired_truth_index()
    eligible = [
        record
        for record in records
        if (record["primary_comparison"] or record.get("bridge_comparison", False))
        and fits[record["fit_id"]]
    ]

    result_columns = [
        "fit_id", "generator_comparison", "w_composition_model", "parameter", "flavour",
        "working_point", "pt_low", "pt_high", "fit_value", "fit_error",
        "direct_truth_sf", "direct_truth_error_independent_mc", "direct_truth_scope",
        "fit_minus_direct_truth", "naive_pull_fit_error_only", "independent_pull_fit_and_truth_errors",
        "fit_truth_covariance", "paired_profile_truth", "paired_profile_truth_error",
        "paired_fit_minus_truth", "paired_difference_error", "paired_difference_pull",
        "uncertainty_ratio_vs_lcl", "control_shift_vs_lcl_in_baseline_error",
        "max_abs_corr_with_wprobe_composition", "max_corr_parameter",
    ]
    rows = []
    for record in eligible:
        fit = fits[record["fit_id"]]
        base_fit_id = (
            "ttbar_sherpa_pythia_bnf3_lcl"
            if record["generator_comparison"] == "Sherpa_SL_to_Pythia_SL"
            else "ttbar_herwig_pythia_bnf2_lcl"
        )
        base_fit = fits.get(base_fit_id)
        composition_parameters = [
            name for name in fit["parameters"]
            if name.startswith("Ratio_W_1c")
        ]
        for name, value in fit["parameters"].items():
            match = SF_RE.match(name)
            if not match:
                continue
            flavour_code, wp, low, high = match.groups()
            flavour = "b" if flavour_code == "b" else "c"
            key = (record["generator_comparison"], flavour, wp, int(low), int(high))
            truth_row = truth.get(key)
            truth_value = float(truth_row["truth_sf_alt_over_nominal"]) if truth_row else None
            truth_error = float(truth_row["truth_sf_error_independent_mc"]) if truth_row else None
            residual = value["value"] - truth_value if truth_value is not None else None
            naive_pull = residual / value["error"] if residual is not None and value["error"] > 0 else None
            independent_pull = (
                residual / math.hypot(value["error"], truth_error)
                if residual is not None and truth_error is not None and math.hypot(value["error"], truth_error) > 0
                else None
            )
            profile = profile_truth.get(name) if record["fit_id"] == "ttbar_sherpa_pythia_bnf3_lcl" else None
            paired = paired_truth.get(name) if record["fit_id"] == "ttbar_sherpa_pythia_bnf3_lcl" else None
            correlated = []
            for composition_parameter in composition_parameters:
                corr = _correlation(fit, composition_parameter, name)
                if corr is not None:
                    correlated.append((abs(corr), corr, composition_parameter))
            max_corr = max(correlated, default=None)

            baseline_parameter = base_fit["parameters"].get(name) if base_fit else None
            uncertainty_ratio = (
                value["error"] / baseline_parameter["error"]
                if baseline_parameter and baseline_parameter["error"] > 0 else None
            )
            control_shift = (
                (value["value"] - baseline_parameter["value"]) / baseline_parameter["error"]
                if baseline_parameter and baseline_parameter["error"] > 0 and flavour == "c" and wp == "77"
                else None
            )
            rows.append(
                {
                    "fit_id": record["fit_id"],
                    "generator_comparison": record["generator_comparison"],
                    "w_composition_model": record["w_composition_model"],
                    "parameter": name,
                    "flavour": flavour,
                    "working_point": wp,
                    "pt_low": int(low),
                    "pt_high": int(high),
                    "fit_value": value["value"],
                    "fit_error": value["error"],
                    "direct_truth_sf": truth_value,
                    "direct_truth_error_independent_mc": truth_error,
                    "direct_truth_scope": truth_row["truth_contract"] if truth_row else "unavailable",
                    "fit_minus_direct_truth": residual,
                    "naive_pull_fit_error_only": naive_pull,
                    "independent_pull_fit_and_truth_errors": independent_pull,
                    "fit_truth_covariance": "not available for this fit; pulls are marginal",
                    "paired_profile_truth": float(profile["C2_split_profile_common_truth_from_role_Asimov"]) if profile and profile.get("C2_split_profile_common_truth_from_role_Asimov") else "",
                    "paired_profile_truth_error": float(profile["C2_split_profile_truth_fit_error_Asimov_only"]) if profile and profile.get("C2_split_profile_truth_fit_error_Asimov_only") else "",
                    "paired_fit_minus_truth": float(paired["fit_minus_profile_truth"]) if paired else "",
                    "paired_difference_error": float(paired["paired_difference_uncertainty"]) if paired else "",
                    "paired_difference_pull": float(paired["paired_difference_pull"]) if paired else "",
                    "uncertainty_ratio_vs_lcl": uncertainty_ratio,
                    "control_shift_vs_lcl_in_baseline_error": control_shift,
                    "max_abs_corr_with_wprobe_composition": max_corr[0] if max_corr else "",
                    "max_corr_parameter": max_corr[2] if max_corr else "",
                }
            )

    with (RESULTS / "TTBAR_MODEL_COMPARISON.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=result_columns)
        writer.writeheader()
        writer.writerows(rows)

    composition_rows = []
    for record in eligible:
        fit = fits[record["fit_id"]]
        for name, value in fit["parameters"].items():
            if not name.startswith("Ratio_W_1c"):
                continue
            correlations = []
            for sf_name in fit["parameters"]:
                if not (sf_name.startswith("SFb_") or sf_name.startswith("SFc_")):
                    continue
                corr = _correlation(fit, name, sf_name)
                if corr is not None:
                    correlations.append((abs(corr), corr, sf_name))
            max_corr = max(correlations, default=None)
            composition_rows.append(
                {
                    "fit_id": record["fit_id"],
                    "generator_comparison": record["generator_comparison"],
                    "w_composition_model": record["w_composition_model"],
                    "parameter": name,
                    "fit_value": value["value"],
                    "fit_error": value["error"],
                    "max_abs_correlation_with_SFb_SFc": max_corr[0] if max_corr else "",
                    "correlation_sign": max_corr[1] if max_corr else "",
                    "most_correlated_SF": max_corr[2] if max_corr else "",
                    "generator_transfer_reference": "see corrected ll/lc/cl transfer table; this parameter is an odds/rate response, not a raw pair-yield ratio",
                    "exact_injection_recovery": "not run; candidate not promoted",
                }
            )
    with (RESULTS / "WPROBE_COMPOSITION_FITS.csv").open("w", newline="") as handle:
        fields = [
            "fit_id", "generator_comparison", "w_composition_model", "parameter", "fit_value",
            "fit_error", "max_abs_correlation_with_SFb_SFc", "correlation_sign",
            "most_correlated_SF", "generator_transfer_reference", "exact_injection_recovery",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(composition_rows)


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    if not TTBAR_TRUTH.is_file():
        raise FileNotFoundError(
            f"Run build_ttbar_generator_truth.py first: {TTBAR_TRUTH}"
        )
    records = inventory()
    fits = {record["fit_id"]: _read_fit(Path(record["result"])) for record in records}
    _write_manifest(records, fits)
    _write_comparisons(records, fits)
    print(f"Wrote {len(records)} manifest rows and comparison tables to {RESULTS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
