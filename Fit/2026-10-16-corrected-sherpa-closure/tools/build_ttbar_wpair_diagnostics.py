#!/usr/bin/env python3
"""Measure ttbar ll/lc/cl generator transfer and W-probe oracles.

The counterfactuals are evaluated in the exact W-probe pTSplits histogram
bins from the generated fixed-lcl model. They isolate pair-flavour
composition from the conditional tag-state and observable-shape response,
but do not include the electron bLep channels or refit SF parameters.  The
pair-yield table uses the complete fitted W-probe parent set, matching the
existing factorisation contract; it is not an inclusive event-count table.

Run from Fit/ after sourcing setup.sh.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
import sys

import ROOT

FIT_DIR = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(FIT_DIR / "src"))

from config_tools import arguments_utils, fit_yield_contract, sf_samples
from config_tools.fit_paths import split_dir_for_args


CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
FLAVOUR_PAIRS = ("ll", "lc", "cl")
GENERATOR_STUDIES = (
    {
        "generator_comparison": "Sherpa_SL_to_Pythia_SL",
        "settings": CAMPAIGN / "settings" / "matched_ttbar_ladder" / "ttbar_sherpa_pythia_bnf3_lcl.ini",
        "config": Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_sherpa_pythia_bnf3_lcl/trex/configs")
        / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_lcl_C2_SPLIT.config",
        "nominal_stem": "ttbar_nonallhad_SherpaSL_run3",
        "alternative_stem": "ttbar_nonallhad_run3",
        "fixed_component_stem": "ttbar_dilep_PPy8_fixed_run3",
        "nominal_source": "ttbar_nonallhad_SherpaSL",
        "alternative_source": "ttbar_nonallhad Pythia8 minus fixed Pythia8 dilepton",
        "alternative_definition": "full Pythia8 minus disjoint fixed Pythia8 dilepton; Sumw2 subtracted",
    },
    {
        "generator_comparison": "Herwig_full_to_Pythia_full",
        "settings": CAMPAIGN / "settings" / "ttbar_herwig_pythia_alt.ini",
        "config": Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_alt/trex/configs")
        / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.config",
        "nominal_stem": "ttbar_nonallhad_Herwig_run3",
        "alternative_stem": "ttbar_nonallhad_run3",
        "fixed_component_stem": None,
        "nominal_source": "ttbar_nonallhad_Herwig",
        "alternative_source": "ttbar_nonallhad Pythia8",
        "alternative_definition": "full non-allhad Pythia8 process; no dilepton subtraction",
    },
)


def _args(settings: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(settings)])
    return arguments_utils.args_from_config(cli, parser)


def _open_source(directory: Path, stem: str):
    path = directory / f"{stem}.root"
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise FileNotFoundError(f"Cannot open W-probe source: {path}")
    return root_file


def _hist_bins(root_file, path: str, context: str):
    hist = root_file.Get(path)
    if not hist:
        raise RuntimeError(f"Missing W-probe histogram: file={root_file.GetName()}, {context}, path={path}")
    if not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
        raise TypeError(f"Expected one-dimensional W-probe histogram: file={root_file.GetName()}, path={path}")
    values = []
    variances = []
    axis = hist.GetXaxis()
    for index in range(hist.GetNbinsX() + 1):
        value = float(hist.GetBinContent(index))
        error = float(hist.GetBinError(index))
        variance = error * error
        if not math.isfinite(value) or not math.isfinite(variance) or variance < 0:
            raise RuntimeError(
                f"Invalid W-probe bin: file={root_file.GetName()}, path={path}, bin={index}, "
                f"sumw={value}, sumw2={variance}"
            )
        values.append(value)
        variances.append(variance)
    return hist, values, variances


def _load_templates(config: Path, args):
    if not config.is_file():
        raise FileNotFoundError(f"Generated fixed-lcl config is missing: {config}")
    blocks = [
        block
        for block in fit_yield_contract._parse_config_blocks(config.read_text())
        if block.get("_kind") == "Sample"
    ]
    templates = {}
    for block in blocks:
        identity = sf_samples.resolve_wprobe_tagging_identity(args, block.get("Sample", ""))
        if identity is None:
            continue
        pair = "".join(identity.pair)
        if pair not in FLAVOUR_PAIRS:
            continue
        cell = (tuple(identity.w1_pt), tuple(identity.w2_pt))
        paths = [path.strip() for path in str(block.get("HistoNames", "")).split(",") if path.strip()]
        paths = [
            path for path in paths
            if path.startswith("pTSplits/") and "efficiencyInputs" not in path
        ]
        if not paths:
            if str(block.get("Group", "")).strip():
                continue
            raise RuntimeError(
                f"W-probe sample has no fit-ready histogram: sample={block.get('Sample')}, "
                f"region={block.get('Region')}"
            )
        for path in paths:
            key = (cell, pair, path)
            if key in templates:
                raise RuntimeError(
                    f"Duplicate W-probe template path for cell={cell}, pair={pair}: "
                    f"{path}; samples={templates[key]['sample']},{block.get('Sample')}"
                )
            templates[key] = {
                "sample": str(block.get("Sample", "")),
                "region": str(block.get("Region", "")),
                "w1_wp": str(identity.w1_wp),
                "w2_wp": str(identity.w2_wp),
                "cell": cell,
                "pair": pair,
                "path": path,
            }
    if not templates:
        raise RuntimeError(f"No ll/lc/cl W-probe fit templates found in {config}")
    return templates


def _add_vectors(left, right):
    if len(left) != len(right):
        raise RuntimeError(f"Incompatible W-probe histogram lengths: {len(left)} vs {len(right)}")
    return [a + b for a, b in zip(left, right)]


def _subtract_vectors(inclusive, component, context: str):
    if len(inclusive) != len(component):
        raise RuntimeError(f"Incompatible Sumw/Sumw2 vectors for {context}")
    values = [a - b for a, b in zip(inclusive[0], component[0])]
    variances = [a - b for a, b in zip(inclusive[1], component[1])]
    for index, (value, variance, full_v, dl_v) in enumerate(zip(values, variances, inclusive[1], component[1])):
        tolerance = 1.0e-9 * max(1.0, abs(full_v), abs(dl_v))
        if variance < -tolerance:
            raise RuntimeError(
                f"Pythia SL Sumw2 is negative after DL subtraction for {context}, bin={index}: "
                f"full={full_v}, dl={dl_v}, difference={variance}"
            )
        if variance < 0:
            variances[index] = 0.0
    return values, variances


def _source_templates(templates, args, study):
    directory = Path(split_dir_for_args(args))
    stems = {
        "nominal": study["nominal_stem"],
        "alternative": study["alternative_stem"],
    }
    if study["fixed_component_stem"]:
        stems["fixed_component"] = study["fixed_component_stem"]
    files = {name: _open_source(directory, stem) for name, stem in stems.items()}
    output = {}
    axes = {}
    try:
        for key, item in templates.items():
            source_values = {}
            for source_name, root_file in files.items():
                hist, values, variances = _hist_bins(
                    root_file,
                    item["path"],
                    f"sample={item['sample']}, region={item['region']}, source={source_name}",
                )
                axis_signature = (
                    hist.GetNbinsX(),
                    tuple(float(hist.GetXaxis().GetBinLowEdge(i)) for i in range(1, hist.GetNbinsX() + 2)),
                )
                if source_name not in axes:
                    axes[source_name] = {}
                if key in axes[source_name] and axes[source_name][key] != axis_signature:
                    raise RuntimeError(f"Incompatible histogram axis in source={source_name}, path={item['path']}")
                axes[source_name][key] = axis_signature
                source_values[source_name] = (values, variances)
            if len({len(source_values[name][0]) for name in stems}) != 1:
                raise RuntimeError(f"Incompatible histogram dimensions for cell={item['cell']}, path={item['path']}")
            if "fixed_component" in source_values:
                alternative = _subtract_vectors(
                    source_values["alternative"],
                    source_values["fixed_component"],
                    f"cell={item['cell']}, pair={item['pair']}, path={item['path']}",
                )
            else:
                alternative = source_values["alternative"]
            output[key] = {
                **item,
                "nominal": source_values["nominal"],
                "alternative_full": source_values["alternative"],
                "alternative": alternative,
            }
    finally:
        for root_file in files.values():
            root_file.Close()
    return output


def _aggregate(source_templates):
    grouped = {}
    for item in source_templates.values():
        group_key = (item["cell"], item["pair"])
        row = grouped.setdefault(
            group_key,
            {
                "nominal_sumw": [], "nominal_sumw2": [],
                "alternative_sumw": [], "alternative_sumw2": [],
            },
        )
        for stem, source_key in (("nominal", "nominal"), ("alternative", "alternative")):
            values, variances = item[source_key]
            if not row[f"{stem}_sumw"]:
                row[f"{stem}_sumw"] = [0.0] * len(values)
                row[f"{stem}_sumw2"] = [0.0] * len(variances)
            row[f"{stem}_sumw"] = _add_vectors(row[f"{stem}_sumw"], values)
            row[f"{stem}_sumw2"] = _add_vectors(row[f"{stem}_sumw2"], variances)
    return grouped


def _write_transfer(grouped, study):
    rows = []
    cells = sorted({cell for cell, _ in grouped}, key=lambda cell: (cell[0][0], cell[1][0]))
    for cell in cells:
        points = {}
        for pair in FLAVOUR_PAIRS:
            key = (cell, pair)
            if key not in grouped:
                raise RuntimeError(f"Missing required W-pair flavour template for cell={cell}, pair={pair}")
            entry = grouped[key]
            nom = math.fsum(entry["nominal_sumw"])
            nom_var = math.fsum(entry["nominal_sumw2"])
            alt = math.fsum(entry["alternative_sumw"])
            alt_var = math.fsum(entry["alternative_sumw2"])
            if not all(math.isfinite(v) for v in (nom, nom_var, alt, alt_var)) or nom <= 0 or alt <= 0 or nom_var < 0 or alt_var < 0:
                raise RuntimeError(f"Invalid selected yield for cell={cell}, pair={pair}: nominal={nom}, alt={alt}")
            transfer = alt / nom
            transfer_error = transfer * math.sqrt(alt_var / alt**2 + nom_var / nom**2)
            points[pair] = (nom, nom_var, alt, alt_var, transfer, transfer_error)

        nominal_sum = sum(points[pair][0] for pair in FLAVOUR_PAIRS)
        alternative_sum = sum(points[pair][2] for pair in FLAVOUR_PAIRS)
        nom_onec = points["lc"][0] + points["cl"][0]
        alt_onec = points["lc"][2] + points["cl"][2]
        nominal_lc_cl = points["lc"][0] / points["cl"][0]
        alternative_lc_cl = points["lc"][2] / points["cl"][2]
        for pair in FLAVOUR_PAIRS:
            nom, nom_var, alt, alt_var, transfer, transfer_error = points[pair]
            rows.append(
                {
                    "generator_comparison": study["generator_comparison"],
                    "ptW1_low": cell[0][0],
                    "ptW1_high": cell[0][1],
                    "ptW2_low": cell[1][0],
                    "ptW2_high": cell[1][1],
                    "pair_flavour": pair,
                    "nominal_source": study["nominal_source"],
                    "alternative_source": study["alternative_source"],
                    "alternative_definition": study["alternative_definition"],
                    "N_nominal": nom,
                    "N_nominal_error": math.sqrt(nom_var),
                    "N_alternative": alt,
                    "N_alternative_error": math.sqrt(alt_var),
                    "T_pair_alternative_over_nominal": transfer,
                    "T_pair_error_independent_MC": transfer_error,
                    "yield_scope": "sum of all configured complete W-probe PCBT parent templates for this ordered pair and pT cell; not an inclusive event-count fraction",
                    "fraction_nominal_ll_lc_cl": points[pair][0] / nominal_sum,
                    "fraction_alternative_ll_lc_cl": points[pair][2] / alternative_sum,
                    "one_charm_over_ll_nominal": nom_onec / points["ll"][0],
                    "one_charm_over_ll_alternative": alt_onec / points["ll"][2],
                    "lc_over_cl_nominal": nominal_lc_cl,
                    "lc_over_cl_alternative": alternative_lc_cl,
                }
            )
    return rows


def _write_oracles(source_templates, grouped, study):
    totals = {}
    for (cell, pair), entry in grouped.items():
        totals[(cell, pair)] = {
            "nominal": math.fsum(entry["nominal_sumw"]),
            "alternative": math.fsum(entry["alternative_sumw"]),
        }
    rows = []
    summary = {}
    for item in source_templates.values():
        cell, pair = item["cell"], item["pair"]
        key = (cell, pair)
        nom_total = totals[key]["nominal"]
        alt_total = totals[key]["alternative"]
        nom_values, nom_vars = item["nominal"]
        alt_values, alt_vars = item["alternative"]
        for index, (nom, nom_var, alt, alt_var) in enumerate(zip(nom_values, nom_vars, alt_values, alt_vars)):
            composition_only = alt_total * nom / nom_total
            conditional_only = nom_total * alt / alt_total
            variance = nom_var + alt_var
            if variance > 0:
                chi2_full = (alt - nom) ** 2 / variance
                chi2_comp = (alt - composition_only) ** 2 / variance
                chi2_cond = (alt - conditional_only) ** 2 / variance
            else:
                scale = max(1.0, abs(alt), abs(nom), abs(composition_only), abs(conditional_only))
                tolerance = 1.0e-12 * scale
                residuals = (alt - nom, alt - composition_only, alt - conditional_only)
                if max(abs(value) for value in residuals) > tolerance:
                    raise RuntimeError(
                        f"Nonzero W-probe residual has zero Sumw2 beyond floating-point tolerance: "
                        f"cell={cell}, pair={pair}, path={item['path']}, bin={index}, "
                        f"residuals={residuals}, tolerance={tolerance}"
                    )
                chi2_full = chi2_comp = chi2_cond = 0.0
            summary_key = key
            totals_row = summary.setdefault(
                summary_key,
                {"chi2_full": 0.0, "chi2_comp": 0.0, "chi2_cond": 0.0, "bins": 0},
            )
            totals_row["chi2_full"] += chi2_full
            totals_row["chi2_comp"] += chi2_comp
            totals_row["chi2_cond"] += chi2_cond
            totals_row["bins"] += 1
            rows.append(
                {
                    "generator_comparison": study["generator_comparison"],
                    "ptW1_low": cell[0][0], "ptW1_high": cell[0][1],
                    "ptW2_low": cell[1][0], "ptW2_high": cell[1][1],
                    "pair_flavour": pair,
                    "nominal_source": study["nominal_source"],
                    "alternative_source": study["alternative_source"],
                    "region": item["region"],
                    "sample": item["sample"],
                    "histogram_path": item["path"],
                    "observable_bin_index_underflow0": index,
                    "nominal_yield": nom,
                    "alternative_yield": alt,
                    "composition_only_oracle_yield": composition_only,
                    "conditional_tag_only_oracle_yield": conditional_only,
                    "nominal_Sumw2": nom_var,
                    "alternative_Sumw2": alt_var,
                    "full_transfer_chi2_contribution": chi2_full,
                    "composition_oracle_chi2_contribution": chi2_comp,
                    "conditional_oracle_chi2_contribution": chi2_cond,
                    "oracle_scope": "W-probe pTSplits bins only; excludes electron bLep, backgrounds, and profile-fit response",
                }
            )
    oracle_path = RESULTS / "TTBAR_WPROBE_ORACLE_BINS.csv"
    with oracle_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    summary_rows = []
    for (cell, pair), values in sorted(summary.items(), key=lambda item: (item[0][0][0][0], item[0][0][1][0], item[0][1])):
        summary_rows.append(
            {
                "ptW1_low": cell[0][0], "ptW1_high": cell[0][1],
                "ptW2_low": cell[1][0], "ptW2_high": cell[1][1],
                "generator_comparison": study["generator_comparison"],
                "pair_flavour": pair,
                "observable_fit_bins": values["bins"],
                "full_alt_vs_nominal_chi2": values["chi2_full"],
                "composition_only_oracle_alt_chi2": values["chi2_comp"],
                "conditional_tag_only_oracle_alt_chi2": values["chi2_cond"],
                "composition_oracle_residual_reduction": 1.0 - values["chi2_comp"] / values["chi2_full"] if values["chi2_full"] else 0.0,
                "conditional_oracle_residual_reduction": 1.0 - values["chi2_cond"] / values["chi2_full"] if values["chi2_full"] else 0.0,
                "oracle_scope": "W-probe pTSplits bins only; not a profiled SF-estimator screen",
            }
        )
    return rows, summary_rows


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    transfer_rows = []
    oracle_rows = []
    oracle_summaries = []
    for study in GENERATOR_STUDIES:
        args = _args(study["settings"])
        templates = _load_templates(study["config"], args)
        source_templates = _source_templates(templates, args, study)
        grouped = _aggregate(source_templates)
        transfer_rows.extend(_write_transfer(grouped, study))
        exact_rows, summary_rows = _write_oracles(source_templates, grouped, study)
        oracle_rows.extend(exact_rows)
        oracle_summaries.extend(summary_rows)
    for name, rows in (
        ("TTBAR_WPAIR_FLAVOUR_TRANSFER.csv", transfer_rows),
        ("TTBAR_WPROBE_ORACLE_BINS.csv", oracle_rows),
        ("TTBAR_WPROBE_ORACLE_SUMMARY.csv", oracle_summaries),
    ):
        with (RESULTS / name).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    cells = len({(row["ptW1_low"], row["ptW1_high"], row["ptW2_low"], row["ptW2_high"], row["generator_comparison"]) for row in transfer_rows})
    print(
        f"Wrote {len(transfer_rows)} ll/lc/cl transfer rows across {cells} generator/pT cells, "
        f"{len(oracle_rows)} W-probe bin rows, and {len(oracle_summaries)} oracle summaries to {RESULTS}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
