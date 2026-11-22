"""NormFactor policy helpers shared by config generation code."""

from __future__ import annotations

import math
import re

import config_tools.samples_utils as samples_utils
from config_tools import fit_yield_contract
from config_tools import wprobe_model
from config_tools import zll_model


def dedupe_preserve_order(items):
    return list(dict.fromkeys(items))


def safe_sparse_ratio(num: float, den: float, context: str) -> float:
    """Return a finite physics ratio or fail with the complete quantity context."""
    if not all(map(math.isfinite, (num, den))):
        raise ValueError(f"Non-finite numerator or denominator for {context}: num={num}, den={den}")
    if den <= 0.0:
        raise ZeroDivisionError(f"Invalid denominator for {context}: num={num}, den={den}")
    return num / den


def _split_owner(args, role: str) -> str:
    """Run-tagged corrected-Sherpa split owner, or empty without split routing."""
    owners = getattr(args, "sample_owners", {}) or {}
    if role not in owners:
        return ""
    from config_tools.fit_model import resolved_source_stem
    return resolved_source_stem(owners[role], args.isRun2)


def ttbar_source_samples_for_norm(args, source_kind: str) -> list[str]:
    """Return the configured primary ttbar source for NF truth calculation.

    ``Norm_W_*`` and ``Norm_bLep_*`` scale ttbar template components. The
    nominal backgrounds included in both the pseudo-data and fit model cancel
    in the closure equation and must not enter the truth ratio.
    """
    resolved = [
        sample
        for sample in samples_utils.resolve_yield_source_samples(
            args,
            "ttbar_sl",
            source_kind=source_kind,
            with_run_tag=True,
        )
        if sample
    ]
    if not resolved:
        raise RuntimeError(
            f"No {source_kind} ttbar source samples resolved"
        )

    primary = resolved[0]
    backgrounds = resolved[1:]
    if primary in backgrounds:
        raise RuntimeError(
            f"Primary {source_kind} ttbar source is duplicated in its "
            f"background list: primary={primary}, backgrounds={backgrounds}"
        )

    return [primary]


def ttbar_norm_truth_point(args, norm_name: str, sample_blocks=None) -> dict:
    """Return alt/nominal truth from the exact fitted Sample blocks."""
    if norm_name in (wprobe_model.GLOBAL_BB_FACTOR, wprobe_model.GLOBAL_CB_FACTOR):
        spec = next(
            (spec for spec in wprobe_model.factor_specs(args.wprobe_norms)
             if spec.name == norm_name),
            None,
        )
        if spec is None:
            raise KeyError(f"{norm_name} is not part of this W-probe model")
        nominal = _sum_wprobe_attachments(args, "nominal", spec.attachments, sample_blocks)
        alternative = _sum_wprobe_attachments(args, "alt", spec.attachments, sample_blocks)
        return {
            "alternative_yield": alternative["sumw"],
            "alternative_error": math.sqrt(alternative["sumw2"]),
            "nominal_yield": nominal["sumw"],
            "nominal_error": math.sqrt(nominal["sumw2"]),
            "ratio": safe_sparse_ratio(alternative["sumw"], nominal["sumw"], norm_name),
            "ratio_error": _ratio_error(alternative, nominal),
            "histogram_paths": [row["histogram_path"] for row in alternative["records"]],
            "sample_blocks": [row["sample_block"] for row in alternative["records"]],
            "alternative_samples": alternative["samples"],
            "nominal_samples": nominal["samples"],
            "truth_definition": "all W bb-pair templates: alt/nominal",
        }
    if getattr(args, "wprobe_norms", None) is not None and (
        norm_name.startswith("Norm_W_recoPair_")
        or norm_name.startswith("Ratio_W_")
    ):
        points = factorised_wprobe_truth_points(args, sample_blocks=sample_blocks)
        if norm_name not in points["parameters"]:
            raise KeyError(f"Unknown factorised W-probe parameter: {norm_name}")
        return points["parameters"][norm_name]

    records = (
        fit_yield_contract
        .normfactor_histogram_records(
            args,
            norm_name,
            sample_blocks=sample_blocks,
            source_sample=((_split_owner(args, 'ttbar_calibrated') or ttbar_source_samples_for_norm(args, 'nominal')[0])
                           if norm_name.startswith('Norm_bLep_') else None),
        )
    )

    alternative_samples = (
        ttbar_source_samples_for_norm(
            args,
            "alt",
        )
    )
    nominal_samples = (
        ttbar_source_samples_for_norm(
            args,
            "nominal",
        )
    )
    # Corrected-Sherpa split routing: the fitted NF acts on the calibrated
    # Sherpa SL component; its alternative is Py8 SL = inclusive - fixed DL,
    # using the registered exact-subset relation (truth_reference).
    calibrated = _split_owner(args, "ttbar_calibrated")
    subtract = []
    if calibrated:
        from config_tools.truth_reference import _ttbar_truth_source_plans
        _, plan, _ = _ttbar_truth_source_plans(args)
        nominal_samples = [calibrated]
        subtract = [sample for sample, coefficient in plan if coefficient < 0]

    overlap = (
        set(alternative_samples)
        & set(nominal_samples)
    )

    # Identical lists are the explicit same-source self-closure (truth = 1);
    # a partial overlap is an ambiguous source definition and fails.
    if overlap and set(alternative_samples) != set(nominal_samples):
        raise RuntimeError(
            "Alternative and nominal ttbar sources overlap "
            f"for {norm_name}: {sorted(overlap)}"
        )

    def summed(samples):
        total = 0.0
        variance = 0.0

        for sample in samples:
            value, sumw2 = (
                fit_yield_contract
                .sum_histogram_records(
                    args,
                    sample,
                    records,
                )
            )
            total += value
            variance += sumw2

        if (
            not math.isfinite(total)
            or not math.isfinite(variance)
            or variance < 0.0
        ):
            raise RuntimeError(
                f"Invalid summed yield for {norm_name}: "
                f"sumw={total}, sumw2={variance}"
            )

        return total, math.sqrt(variance)

    numerator, numerator_error = summed(
        alternative_samples
    )
    if subtract:
        removed, removed_error = summed(subtract)
        numerator -= removed
        # Exact subset: SumW2 of the remainder is the difference of SumW2.
        remainder = numerator_error ** 2 - removed_error ** 2
        if remainder < 0:
            raise RuntimeError(f"Negative SL Sumw2 after DL subtraction for {norm_name}")
        numerator_error = math.sqrt(remainder)
    denominator, denominator_error = summed(
        nominal_samples
    )

    ratio = safe_sparse_ratio(
        numerator,
        denominator,
        (
            f"{norm_name} truth ratio "
            "(exact fitted children)"
        ),
    )

    ratio_error = math.sqrt(
        (numerator_error / denominator) ** 2
        + (
            numerator
            * denominator_error
            / denominator**2
        ) ** 2
    )

    if not math.isfinite(ratio_error):
        raise RuntimeError(
            f"Non-finite truth uncertainty for {norm_name}"
        )

    histogram_paths = [
        record["histogram_path"]
        for record in records
    ]
    sample_blocks = [
        record["sample_block"]
        for record in records
    ]

    return {
        "alternative_yield": numerator,
        "alternative_error": numerator_error,
        "nominal_yield": denominator,
        "nominal_error": denominator_error,
        "ratio": ratio,
        "ratio_error": ratio_error,
        "histogram_paths": histogram_paths,
        "sample_blocks": sample_blocks,
        "histogram_records": records,
        "alternative_samples": alternative_samples,
        "nominal_samples": nominal_samples,
    }


def zll_norm_truth_points(args, sample_blocks=None) -> dict[str, dict]:
    """Return closure truths for the configured primitive Zll parameters."""
    use_cache = sample_blocks is None
    if use_cache:
        cached = getattr(args, "runtime_cache", {}).get("_zll_norm_truth_points")
        if cached is not None:
            return cached
    if args.fit_target != "alt_mc":
        raise ValueError("Zll normalisation truth requires target=alt_mc")
    nominal = samples_utils.resolve_yield_source_samples(
        args, "zll", source_kind="nominal", with_run_tag=True
    )[0]
    alternative = samples_utils.resolve_yield_source_samples(
        args, "zll", source_kind="alt", with_run_tag=True
    )[0]
    points = {}
    variances = {}
    for source, sample in (("nominal", nominal), ("alternative", alternative)):
        for flavour in ("l", "c", "b"):
            for child in zll_model.intervals(args.zll_norms.light_pt_bins):
                total = variance = 0.0
                for wp in ("100", "90", "85", "77", "70", "65"):
                    value, error = fit_yield_contract.zll_truth_interval_point(
                        args, sample, flavour, wp, *child
                    )
                    total += value
                    variance += error * error
                if not math.isfinite(total) or not math.isfinite(variance) or variance < 0:
                    raise RuntimeError(
                        f"Invalid Zll truth yield: source={source}, flavour={flavour}, "
                        f"pt={child}, sumw={total}, sumw2={variance}"
                    )
                points[(source, flavour, child)] = total
                variances[(source, flavour, child)] = variance
    if args.zll_norms.composition_model in {
        "heavy_to_light_ratios", "charm_to_bottom_ratio",
    }:
        values = zll_model.truth_values_from_points(args.zll_norms, points)
    else:
        values = {}
        for spec in zll_model.factor_specs(args.zll_norms):
            num = sum(points[("alternative", flavour, child)] for flavour, child in spec.attachments)
            den = sum(points[("nominal", flavour, child)] for flavour, child in spec.attachments)
            values[spec.name] = safe_sparse_ratio(num, den, f"{spec.name} truth")
    result = {
        name: {"ratio": value, "truth_definition": "Zll closure alt/nominal"}
        for name, value in values.items()
    }
    if use_cache:
        args.runtime_cache["_zll_norm_truth_points"] = result
    return result


def zll_norm_truth_point(args, norm_name: str, sample_blocks=None) -> dict:
    try:
        return zll_norm_truth_points(args, sample_blocks=sample_blocks)[norm_name]
    except KeyError as exc:
        raise KeyError(f"Unknown Zll normalisation parameter: {norm_name}") from exc


def _sum_wprobe_attachments(args, source_kind: str, attachments, sample_blocks=None) -> dict:
    records = fit_yield_contract.wprobe_attachment_records(
        args, attachments, sample_blocks=sample_blocks
    )
    total = 0.0
    variance = 0.0
    samples = ttbar_source_samples_for_norm(args, source_kind)
    for sample in samples:
        value, sumw2 = fit_yield_contract.sum_histogram_records(args, sample, records)
        total += value
        variance += sumw2
    if not math.isfinite(total) or not math.isfinite(variance) or variance < 0:
        raise RuntimeError(
            f"Invalid {source_kind} W-probe attachment yield: "
            f"attachments={attachments}, sumw={total}, sumw2={variance}"
        )
    return {
        "sumw": total,
        "sumw2": variance,
        "records": records,
        "samples": samples,
    }


def wprobe_attachment_truth_point(args, attachment) -> dict:
    """Return alt/nominal truth for one complete fitted W-probe attachment."""
    nominal = _sum_wprobe_attachments(args, "nominal", (attachment,))
    alternative = _sum_wprobe_attachments(args, "alt", (attachment,))
    ratio = safe_sparse_ratio(
        alternative["sumw"], nominal["sumw"],
        f"W-probe attachment truth {attachment}",
    )
    return {
        "alternative_yield": alternative["sumw"],
        "alternative_error": math.sqrt(alternative["sumw2"]),
        "nominal_yield": nominal["sumw"],
        "nominal_error": math.sqrt(nominal["sumw2"]),
        "ratio": ratio,
        "ratio_error": _ratio_error(alternative, nominal),
        "histogram_records": alternative["records"],
        "histogram_paths": [
            row["histogram_path"] for row in alternative["records"]
        ],
        "sample_blocks": [
            row["sample_block"] for row in alternative["records"]
        ],
        "alternative_samples": alternative["samples"],
        "nominal_samples": nominal["samples"],
        "truth_definition": "complete fitted W-probe attachment: alt/nominal",
    }


def _ratio_error(numerator: dict, denominator: dict) -> float:
    num = numerator["sumw"]
    den = denominator["sumw"]
    return math.sqrt(
        numerator["sumw2"] / den**2
        + num**2 * denominator["sumw2"] / den**4
    )


def factorised_wprobe_truth_points(args, sample_blocks=None) -> dict:
    """Calculate pair and residual truth points from exact generated attachments."""
    use_cache = sample_blocks is None
    if use_cache:
        cached = getattr(args, "runtime_cache", {}).get("_factorised_wprobe_truth_points")
        if cached is not None:
            return cached
    specs = wprobe_model.factor_specs(args.wprobe_norms)
    pair_specs = [spec for spec in specs if spec.family == "Norm_W_recoPair"]
    # Only residual Ratio_W_* factors are evaluated after the physical
    # light/charm pair factor.  Direct Norm_W_* composition-study factors
    # (including optional cc/bc/cb/bb entries) have their own ordinary
    # alt/nominal truth path and must not be folded into this decomposition.
    relative_specs = [spec for spec in specs if spec.family.startswith("Ratio_W_")]
    parameters = {}
    cell_pair_truth = {}

    for spec in pair_specs:
        ll_attachments = tuple(item for item in spec.attachments if item[0] == "ll")
        nominal = _sum_wprobe_attachments(
            args, "nominal", ll_attachments, sample_blocks=sample_blocks
        )
        alternative = _sum_wprobe_attachments(
            args, "alt", ll_attachments, sample_blocks=sample_blocks
        )
        ratio = safe_sparse_ratio(
            alternative["sumw"], nominal["sumw"],
            f"{spec.name} ll pair truth",
        )
        for _pair, leading, subleading in ll_attachments:
            key = (leading, subleading)
            if key in cell_pair_truth:
                raise RuntimeError(f"Native W-probe cell has two pair truth factors: {key}")
            cell_pair_truth[key] = ratio
        parameters[spec.name] = {
            "alternative_yield": alternative["sumw"],
            "alternative_error": math.sqrt(alternative["sumw2"]),
            "nominal_yield": nominal["sumw"],
            "nominal_error": math.sqrt(nominal["sumw2"]),
            "ratio": ratio,
            "ratio_error": _ratio_error(alternative, nominal),
            "histogram_records": alternative["records"],
            "histogram_paths": [row["histogram_path"] for row in alternative["records"]],
            "sample_blocks": [row["sample_block"] for row in alternative["records"]],
            "alternative_samples": alternative["samples"],
            "nominal_samples": nominal["samples"],
            "truth_definition": "sum_alt(ll)/sum_nominal(ll)",
        }

    if len(cell_pair_truth) != len(wprobe_model.native_pair_cells(
        tuple(zip(args.wprobe_norms.pair_pt_bins[:-1], args.wprobe_norms.pair_pt_bins[1:]))
    )):
        raise RuntimeError("Pair truth factors do not cover every physical native W1/W2 cell")

    for spec in relative_specs:
        numerator_sumw = numerator_sumw2 = 0.0
        denominator_sumw = denominator_sumw2 = 0.0
        records = []
        output_sample_blocks = []
        for attachment in spec.attachments:
            alternative = _sum_wprobe_attachments(
                args, "alt", (attachment,), sample_blocks=sample_blocks
            )
            nominal = _sum_wprobe_attachments(
                args, "nominal", (attachment,), sample_blocks=sample_blocks
            )
            mu = cell_pair_truth[(attachment[1], attachment[2])]
            numerator_sumw += alternative["sumw"]
            numerator_sumw2 += alternative["sumw2"]
            denominator_sumw += nominal["sumw"] * mu
            denominator_sumw2 += nominal["sumw2"] * mu * mu
            records.extend(alternative["records"])
            output_sample_blocks.extend(row["sample_block"] for row in alternative["records"])
        ratio = safe_sparse_ratio(
            numerator_sumw, denominator_sumw,
            f"{spec.name} residual truth after pair correction",
        )
        numerator = {"sumw": numerator_sumw, "sumw2": numerator_sumw2}
        denominator = {"sumw": denominator_sumw, "sumw2": denominator_sumw2}
        parameters[spec.name] = {
            "alternative_yield": numerator_sumw,
            "alternative_error": math.sqrt(numerator_sumw2),
            "nominal_yield": denominator_sumw,
            "nominal_error": math.sqrt(denominator_sumw2),
            "ratio": ratio,
            "ratio_error": _ratio_error(numerator, denominator),
            "histogram_records": records,
            "histogram_paths": [row["histogram_path"] for row in records],
            "sample_blocks": output_sample_blocks,
            "alternative_samples": ttbar_source_samples_for_norm(args, "alt"),
            "nominal_samples": ttbar_source_samples_for_norm(args, "nominal"),
            "truth_definition": "sum_alt/sum(nominal*pair_truth)",
        }

    result = {
        "parameters": parameters,
        "cell_pair_truth": cell_pair_truth,
    }
    if use_cache:
        args.runtime_cache["_factorised_wprobe_truth_points"] = result
    return result


def factorised_wprobe_residual_rows(args, sample_blocks=None) -> list[dict]:
    """Return native-cell factorisation closure with exact Sumw and Sumw2."""
    truth = factorised_wprobe_truth_points(args, sample_blocks=sample_blocks)
    specs = wprobe_model.factor_specs(args.wprobe_norms)
    relative_by_attachment = {}
    for spec in specs:
        if spec.family == "Norm_W_recoPair":
            continue
        for attachment in spec.attachments:
            if attachment in relative_by_attachment:
                raise RuntimeError(
                    f"W-probe attachment receives two relative factors: {attachment}"
                )
            relative_by_attachment[attachment] = spec.name

    native = tuple(zip(
        args.wprobe_norms.pair_pt_bins[:-1],
        args.wprobe_norms.pair_pt_bins[1:],
    ))
    rows = []
    for pair in wprobe_model.active_factorised_pairs(args.wprobe_norms):
        for leading, subleading in wprobe_model.native_pair_cells(native):
            attachment = (pair, leading, subleading)
            nominal = _sum_wprobe_attachments(
                args, "nominal", (attachment,), sample_blocks=sample_blocks
            )
            alternative = _sum_wprobe_attachments(
                args, "alt", (attachment,), sample_blocks=sample_blocks
            )
            raw_ratio = safe_sparse_ratio(
                alternative["sumw"], nominal["sumw"],
                f"factorisation residual {attachment}",
            )
            pair_truth = truth["cell_pair_truth"][(leading, subleading)]
            relative_name = relative_by_attachment.get(attachment)
            relative_truth = (
                truth["parameters"][relative_name]["ratio"]
                if relative_name else 1.0
            )
            predicted = pair_truth * relative_truth
            rows.append({
                "raw_pair": pair,
                "leading_pt_low": leading[0],
                "leading_pt_high": leading[1],
                "subleading_pt_low": subleading[0],
                "subleading_pt_high": subleading[1],
                "nominal_sumw": nominal["sumw"],
                "nominal_sumw2": nominal["sumw2"],
                "alternative_sumw": alternative["sumw"],
                "alternative_sumw2": alternative["sumw2"],
                "raw_alt_over_nominal": raw_ratio,
                "pair_truth_factor": pair_truth,
                "relative_factor": relative_name or "off",
                "relative_truth_factor": relative_truth,
                "factorised_predicted_ratio": predicted,
                "residual": raw_ratio - predicted,
                "statistical_uncertainty": _ratio_error(alternative, nominal),
                "nominal_effective_entries": (
                    nominal["sumw"] ** 2 / nominal["sumw2"]
                    if nominal["sumw2"] > 0 else 0.0
                ),
                "alternative_effective_entries": (
                    alternative["sumw"] ** 2 / alternative["sumw2"]
                    if alternative["sumw2"] > 0 else 0.0
                ),
            })
    return rows
