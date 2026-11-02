#!/usr/bin/env python3
"""Build direct generator SF references from the campaign's fit-bin sources.

For corrected Sherpa, the calibrated source is Sherpa single-lepton and the
Pythia reference is the inclusive Pythia source with the fixed dilepton
component subtracted.  Herwig and Pythia are both inclusive non-allhad
sources, so no subtraction is made for that comparison.

Run from Fit/ after sourcing setup.sh.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
import sys

FIT_DIR = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(FIT_DIR / "src"))

from config_tools import arguments_utils, effmc_utils, fit_yield_contract
from config_tools.fit_paths import fit_tag


CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
SETTINGS = CAMPAIGN / "settings" / "matched_ttbar_ladder"
RESULTS = CAMPAIGN / "results"
STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10")
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
FLAVOURS = ("b", "c")


def _load_args(settings: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(settings)])
    return arguments_utils.args_from_config(cli, parser)


def _sample_blocks(config: Path) -> list[dict]:
    if not config.is_file():
        raise FileNotFoundError(f"Generated TREx config is missing: {config}")
    return [
        block
        for block in fit_yield_contract._parse_config_blocks(config.read_text())
        if block.get("_kind") == "Sample"
    ]


def _yields(args, blocks, source: str, flavour: str, wp: str, pt: tuple[int, int]):
    values = effmc_utils.ttbar_scope_pass_fail_yields(
        flavour,
        args,
        wp,
        pt[0],
        pt[1],
        scope="global_ttbar",
        sample_names=[source],
        sample_blocks=blocks,
    )
    if len(values) != 4 or not all(math.isfinite(float(value)) for value in values):
        raise RuntimeError(
            f"Invalid source yields for {source}/{flavour}/WP{wp}/[{pt[0]},{pt[1]}): {values}"
        )
    return tuple(float(value) for value in values)


def _subtract_yields(inclusive, component, context: str):
    result = tuple(a - b for a, b in zip(inclusive, component))
    tolerance = 1.0e-9 * max(1.0, *(abs(value) for value in inclusive + component))
    if result[2] < -tolerance or result[3] < -tolerance:
        raise RuntimeError(f"Negative Sumw2 after component subtraction for {context}: {result}")
    if result[2] < 0:
        result = (result[0], result[1], 0.0, result[3])
    if result[3] < 0:
        result = (result[0], result[1], result[2], 0.0)
    if result[0] < -tolerance or result[1] < -tolerance:
        raise RuntimeError(f"Negative yield after component subtraction for {context}: {result}")
    return result


def _efficiency(yields, context: str):
    efficiency, error = effmc_utils.weighted_efficiency(*yields)
    efficiency = float(efficiency)
    error = abs(float(error))
    if not math.isfinite(efficiency) or not math.isfinite(error) or efficiency <= 0:
        raise RuntimeError(f"Invalid efficiency for {context}: {efficiency} +/- {error}")
    return efficiency, error


def _truth_row(generator, args, blocks, nominal_source, alternative_source, flavour, wp, pt):
    nominal_yields = _yields(args, blocks, nominal_source, flavour, wp, pt)
    alternative_yields = _yields(args, blocks, alternative_source, flavour, wp, pt)
    nominal_eff, nominal_err = _efficiency(
        nominal_yields,
        f"{generator}/nominal/{flavour}/WP{wp}/[{pt[0]},{pt[1]})",
    )
    alternative_eff, alternative_err = _efficiency(
        alternative_yields,
        f"{generator}/alternative/{flavour}/WP{wp}/[{pt[0]},{pt[1]})",
    )
    ratio = alternative_eff / nominal_eff
    ratio_error = math.sqrt(
        (alternative_err / nominal_eff) ** 2
        + (alternative_eff * nominal_err / nominal_eff**2) ** 2
    )
    return {
        "generator_comparison": generator,
        "scope": "global_ttbar",
        "flavour": flavour,
        "working_point": wp,
        "pt_low": pt[0],
        "pt_high": pt[1],
        "nominal_source": nominal_source,
        "alternative_source": alternative_source,
        "nominal_efficiency": nominal_eff,
        "nominal_efficiency_error": nominal_err,
        "alternative_efficiency": alternative_eff,
        "alternative_efficiency_error": alternative_err,
        "truth_sf_alt_over_nominal": ratio,
        "truth_sf_error_independent_mc": ratio_error,
        "truth_contract": "direct selected global_ttbar efficiency ratio; Sumw2 errors; no fit-truth cross-covariance",
    }


def main() -> int:
    rows = []

    sherpa_settings = SETTINGS / "ttbar_sherpa_pythia_bnf3_lcl.ini"
    sherpa_args = _load_args(sherpa_settings)
    sherpa_config = STORAGE / "ttbar_sherpa_pythia_bnf3_lcl" / "trex" / "configs" / (
        f"config_{fit_tag(sherpa_args)}.config"
    )
    sherpa_blocks = _sample_blocks(sherpa_config)
    sherpa_sl = "ttbar_nonallhad_SherpaSL_run3"
    pythia_full = "ttbar_nonallhad_run3"
    pythia_dl = "ttbar_dilep_PPy8_fixed_run3"

    herwig_settings = CAMPAIGN / "settings" / "ttbar_herwig_pythia_alt.ini"
    herwig_args = _load_args(herwig_settings)
    herwig_config = STORAGE / "ttbar_herwig_pythia_alt" / "trex" / "configs" / (
        f"config_{fit_tag(herwig_args)}.config"
    )
    herwig_blocks = _sample_blocks(herwig_config)

    for flavour in FLAVOURS:
        for wp in (str(value) for value in sherpa_args.working_points):
            for pt in PT_BINS:
                context = f"Sherpa/Pythia/{flavour}/WP{wp}/[{pt[0]},{pt[1]})"
                full = _yields(sherpa_args, sherpa_blocks, pythia_full, flavour, wp, pt)
                dilepton = _yields(sherpa_args, sherpa_blocks, pythia_dl, flavour, wp, pt)
                pythia_sl_yields = _subtract_yields(full, dilepton, context)
                nominal = _yields(sherpa_args, sherpa_blocks, sherpa_sl, flavour, wp, pt)
                nominal_eff, nominal_err = _efficiency(
                    nominal,
                    f"{context}/Sherpa_SL",
                )
                alt_eff, alt_err = _efficiency(
                    pythia_sl_yields,
                    f"{context}/Pythia_SL_from_full_minus_fixed_DL",
                )
                truth = alt_eff / nominal_eff
                truth_error = math.sqrt(
                    (alt_err / nominal_eff) ** 2
                    + (alt_eff * nominal_err / nominal_eff**2) ** 2
                )
                rows.append(
                    {
                        "generator_comparison": "Sherpa_SL_to_Pythia_SL",
                        "scope": "global_ttbar",
                        "flavour": flavour,
                        "working_point": wp,
                        "pt_low": pt[0],
                        "pt_high": pt[1],
                        "nominal_source": sherpa_sl,
                        "alternative_source": f"{pythia_full} - {pythia_dl}",
                        "nominal_efficiency": nominal_eff,
                        "nominal_efficiency_error": nominal_err,
                        "alternative_efficiency": alt_eff,
                        "alternative_efficiency_error": alt_err,
                        "truth_sf_alt_over_nominal": truth,
                        "truth_sf_error_independent_mc": truth_error,
                        "truth_contract": "direct selected global_ttbar efficiency ratio; Pythia SL = full Pythia - fixed PPDL; Sumw2 errors; no fit-truth cross-covariance",
                    }
                )

    for flavour in FLAVOURS:
        for wp in (str(value) for value in herwig_args.working_points):
            for pt in PT_BINS:
                rows.append(
                    _truth_row(
                        "Herwig_full_to_Pythia_full",
                        herwig_args,
                        herwig_blocks,
                        "ttbar_nonallhad_Herwig_run3",
                        pythia_full,
                        flavour,
                        wp,
                        pt,
                    )
                )

    RESULTS.mkdir(parents=True, exist_ok=True)
    output = RESULTS / "TTBAR_GENERATOR_TRUTH.csv"
    fields = list(rows[0])
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
