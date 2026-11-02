"""Native normalisation-factor alternative-MC closure diagnostics.

The generated TREx configuration is the authoritative inventory: every native
``Norm_W_*``, ``Norm_bLep_*`` and ``Norm_Zll_*`` block is parsed exactly.  This
keeps the diagnostic aligned with the fit rather than with a hand-maintained
list of parameter names.
"""
from __future__ import annotations

import argparse
import csv
import math
import shutil
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from plot_tools.sf_plot_style import (
    PLOT_AXIS_LABEL_SIZE,
    PLOT_LEGEND_SIZE,
    PLOT_TICK_SIZE,
    PLOT_TITLE_SIZE,
    REGION_LABEL,
    format_pt_range,
)
from plot_tools.diagnostic_style import (
    FAMILY_COLOUR as COLOURS,
    FAMILY_LABEL,
    FAMILY_MARKER,
    add_pull_bands,
    save_figure,
    symmetric_limit,
)

import matplotlib.pyplot as plt
import numpy as np

from config_tools import (
    arguments_utils,
    fit_paths,
    normfactor_policy,
    normfactor_semantics,
    wprobe_model,
    yield_io,
    zll_model,
)
from selection_catalogue import public_parameter_display_name
from plot_tools.sf_result_lookup import _read_constant_normfactor, read_fit_result_parameter

@dataclass(frozen=True)
class NormFactorDiagnosticInventory:
    """Explicit accounting of every generated NormFactor block.

    This command has a deliberately narrower numerical scope than the fit:
    it compares native flavour/rate factors to an alternative-MC truth.  The
    migration parameter and deterministic expression helpers have no such
    independent truth point, but must be visible in the accounting rather
    than silently disappearing when the generated model gains a parameter.
    """

    all_parameters: tuple[str, ...]
    plotted: tuple[str, ...]
    deliberately_excluded: tuple[tuple[str, str], ...]
    unknown: tuple[str, ...]

FAMILY_ORDER = {
    "ttbar_b_enhanced": ("b", "c", "l"),
    "ttbar_lc_enhanced": (
        "lcl", "ll", "lc", "cl", "lb", "bl", "Norm_W_recoPair",
        "Ratio_W_1c", "Ratio_W_lc", "Ratio_W_cl",
        "mu_ll", "mu_lc", "mu_cl",
    ),
    "zll": (
        "l", "c", "b", "Norm_Zll_rate",
        "Norm_Zll_heavy_base", "Ratio_Zll_c_over_l", "Ratio_Zll_b_over_l",
        "Ratio_Zll_c_over_b",
        "mu_l", "mu_c", "mu_b", "G", "F_l", "F_c", "F_b",
    ),
}

EXTRA_FAMILY_LABEL = {
    "WAntiMigration": "A90/X90 odds transfer",
    "Norm_W_recoPair": "reconstructed-pair base",
    "Ratio_W_1c": "one-charm / light",
    "ll": "ll normalisation",
    "lc": "lc normalisation",
    "cl": "cl normalisation",
    "Ratio_W_lc": "lc one-charm / light",
    "Ratio_W_cl": "cl one-charm / light",
    "Norm_Zll_rate": "light-anchored common base (R)",
    "Norm_Zll_heavy_base": "bottom-anchored heavy base (H)",
    "Ratio_Zll_c_over_l": "charm / light",
    "Ratio_Zll_b_over_l": "bottom / light",
    "Ratio_Zll_c_over_b": "charm / bottom",
    "mu_ll": "reconstructed ll normalisation",
    "mu_lc": "reconstructed lc normalisation",
    "mu_cl": "reconstructed cl normalisation",
    "mu_l": "reconstructed light normalisation",
    "mu_c": "reconstructed charm normalisation",
    "mu_b": "reconstructed bottom normalisation",
    "G": "effective total-yield scale",
    "F_l": "post-fit light fraction",
    "F_c": "post-fit charm fraction",
    "F_b": "post-fit bottom fraction",
}

EXTRA_FAMILY_MARKER = {
    "Norm_W_recoPair": "o",
    "Ratio_W_1c": "s",
    "ll": "o",
    "lc": "s",
    "cl": "^",
    "Ratio_W_lc": "X",
    "Ratio_W_cl": "v",
    "Norm_Zll_rate": "o",
    "Norm_Zll_heavy_base": "o",
    "Ratio_Zll_c_over_l": "s",
    "Ratio_Zll_b_over_l": "^",
    "Ratio_Zll_c_over_b": "D",
    "mu_ll": "o",
    "mu_lc": "s",
    "mu_cl": "^",
    "mu_l": "o",
    "mu_c": "s",
    "mu_b": "^",
}


def _family_label(family: str) -> str:
    return EXTRA_FAMILY_LABEL.get(family, FAMILY_LABEL.get(family, family))


def _family_marker(family: str) -> str:
    return EXTRA_FAMILY_MARKER.get(family, FAMILY_MARKER.get(family, "o"))


def _family_colour(family: str) -> str:
    # Keep the existing colour convention for legacy families and use stable
    # matplotlib cycle colours for the added factorised families.
    extra = {
        "Norm_W_recoPair": "C0",
        "Ratio_W_1c": "C1",
        "ll": "#4C78A8",
        "lc": "#59A14F",
        "cl": "#B07AA1",
        "Ratio_W_lc": "#54A24B",
        "Ratio_W_cl": "#B279A2",
        "Norm_Zll_rate": "C0",
        "Norm_Zll_heavy_base": "#9467bd",
        "Ratio_Zll_c_over_l": "C1",
        "Ratio_Zll_b_over_l": "C2",
        "Ratio_Zll_c_over_b": "#8c564b",
        "mu_ll": "C0",
        "mu_lc": "C1",
        "mu_cl": "C2",
        "mu_l": "C0",
        "mu_c": "C1",
        "mu_b": "C2",
    }
    return extra.get(family, COLOURS.get(family, "C0"))


def _point(
    name: str,
    region: str,
    family: str,
    axis_1_name: str,
    axis_1_low: int,
    axis_1_high: int,
    *,
    axis_2_name: str = "",
    axis_2_low: int | None = None,
    axis_2_high: int | None = None,
    subfamily: str = "",
) -> dict:
    return {
        "name": name,
        "region": region,
        "family": family,
        "subfamily": subfamily,
        "axis_1_name": axis_1_name,
        "axis_1_low": int(axis_1_low),
        "axis_1_high": int(axis_1_high),
        "axis_2_name": axis_2_name,
        "axis_2_low": None if axis_2_low is None else int(axis_2_low),
        "axis_2_high": None if axis_2_high is None else int(axis_2_high),
    }


def parse_normfactor_name(name: str) -> dict:
    """Adapt the canonical physics description to the plotting row format."""
    description = normfactor_semantics.describe_normfactor(name)
    region = {
        "electron_blep": "ttbar_b_enhanced",
        "muon_wprobe": "ttbar_lc_enhanced",
        "zll": "zll",
    }[description.topology]
    family = (
        description.category
        if description.parameter_kind in {"direct_flavour", "direct_pair"}
        else description.family
    )
    if description.topology == "electron_blep":
        axis_1_name = "bLep jet pT"
    elif description.topology == "zll":
        axis_1_name = "probe jet pT"
    elif description.parameter_kind in {"direct_pair", "pair_base"}:
        axis_1_name = "leading W pT"
    else:
        axis_1_name = "charm pT"
    return _point(
        name, region, family, axis_1_name,
        description.pt_low, description.pt_high,
        axis_2_name=(
            "subleading W pT" if description.second_pt_low is not None else ""
        ),
        axis_2_low=description.second_pt_low,
        axis_2_high=description.second_pt_high,
        subfamily=description.subcategory,
    )


def comparison_metrics(fit_value, fit_error, truth_value, truth_error=0.0):
    if not all(math.isfinite(float(x)) for x in (fit_value, fit_error, truth_value)) or truth_value == 0:
        raise ValueError(f"Invalid NF comparison values: {(fit_value, fit_error, truth_value, truth_error)}")
    delta = fit_value - truth_value
    relative = fit_value / truth_value - 1.0
    truth_error = float(truth_error) if truth_error is not None and math.isfinite(float(truth_error)) else 0.0
    denominator = math.hypot(fit_error, truth_error)
    return delta, relative, (delta / denominator if denominator > 0 else math.nan)


def product_value_variance(
    left_value: float,
    left_variance: float,
    right_value: float,
    right_variance: float,
    covariance: float,
) -> tuple[float, float]:
    """Propagate a fitted product with the full left-right covariance."""
    values = (left_value, left_variance, right_value, right_variance, covariance)
    if not all(math.isfinite(float(value)) for value in values):
        raise ValueError(f"Non-finite product inputs: {values}")
    if left_variance < 0.0 or right_variance < 0.0:
        raise ValueError(f"Negative product variance input: {values}")
    product = left_value * right_value
    variance = (
        right_value**2 * left_variance
        + left_value**2 * right_variance
        + 2.0 * left_value * right_value * covariance
    )
    tolerance = 1.0e-12 * max(1.0, abs(product) ** 2)
    if variance < -tolerance:
        raise ValueError(f"Negative propagated product variance: {variance}")
    return product, max(variance, 0.0)


def jacobian_covariance(jacobian, covariance):
    """Propagate a covariance matrix through explicit derived coordinates."""
    jacobian = np.asarray(jacobian, dtype=float)
    covariance = np.asarray(covariance, dtype=float)
    if jacobian.ndim != 2 or covariance.shape != (jacobian.shape[1], jacobian.shape[1]):
        raise ValueError(
            f"Incompatible Jacobian/covariance shapes: {jacobian.shape}, {covariance.shape}"
        )
    if not np.all(np.isfinite(jacobian)) or not np.all(np.isfinite(covariance)):
        raise ValueError("Jacobian and covariance must be finite")
    result = jacobian @ covariance @ jacobian.T
    return 0.5 * (result + result.T)


def factorised_zll_physical_coordinates(rate, charm_ratio, bottom_ratio, nominal_yields):
    """Return ``(G, F_l, F_c, F_b)`` and its Jacobian in ``(R, r_c, r_b)``."""
    nl, nc, nb = map(float, nominal_yields)
    rate, charm_ratio, bottom_ratio = map(float, (rate, charm_ratio, bottom_ratio))
    if not all(math.isfinite(value) for value in (rate, charm_ratio, bottom_ratio, nl, nc, nb)):
        raise ValueError("Factorised Zll coordinates require finite parameters and yields")
    denominator = nl + charm_ratio * nc + bottom_ratio * nb
    nominal_total = nl + nc + nb
    if denominator <= 0.0 or nominal_total <= 0.0:
        raise ValueError(
            f"Invalid factorised Zll yields: denominator={denominator}, nominal_total={nominal_total}"
        )
    values = np.array((
        rate * denominator / nominal_total,
        nl / denominator,
        charm_ratio * nc / denominator,
        bottom_ratio * nb / denominator,
    ))
    jacobian = np.array((
        (denominator / nominal_total, rate * nc / nominal_total, rate * nb / nominal_total),
        (0.0, -nl * nc / denominator**2, -nl * nb / denominator**2),
        (0.0, nc * (denominator - charm_ratio * nc) / denominator**2,
         -charm_ratio * nc * nb / denominator**2),
        (0.0, -bottom_ratio * nb * nc / denominator**2,
         nb * (denominator - bottom_ratio * nb) / denominator**2),
    ))
    return values, jacobian


def _primitive_covariance(rows, correlation_matrix):
    primitive = {row["name"]: row for row in rows}

    def covariance(left: str, right: str) -> float:
        left_row = primitive[left]
        right_row = primitive[right]
        left_error = left_row["fit_uncertainty_up"]
        right_error = right_row["fit_uncertainty_up"]
        if not math.isfinite(left_error) or not math.isfinite(right_error):
            return 0.0
        if left == right:
            return left_error * left_error
        if left not in correlation_matrix.index or right not in correlation_matrix.columns:
            raise RuntimeError(
                f"Correlation matrix is missing fitted factors {left!r}, {right!r}"
            )
        return float(correlation_matrix.loc[left, right]) * left_error * right_error

    return primitive, covariance


def _physical_row(
    *,
    name,
    region,
    family,
    axis_1_name,
    axis_1_low,
    axis_1_high,
    fit_value,
    fit_variance,
    truth,
    fit_source,
    gradient,
    axis_2_name="",
    axis_2_low=None,
    axis_2_high=None,
):
    fit_error = math.sqrt(max(fit_variance, 0.0))
    delta, relative, pull = comparison_metrics(
        fit_value, fit_error, truth["ratio"], truth["ratio_error"]
    )
    return {
        **_point(
            name, region, family, axis_1_name, axis_1_low, axis_1_high,
            axis_2_name=axis_2_name, axis_2_low=axis_2_low,
            axis_2_high=axis_2_high,
        ),
        "fit_value": fit_value,
        "fit_uncertainty_up": fit_error,
        "fit_uncertainty_down": fit_error,
        "truth_value": truth["ratio"],
        "truth_uncertainty": truth["ratio_error"],
        "delta": delta,
        "relative_delta": relative,
        "fit_over_truth": fit_value / truth["ratio"],
        "pull": pull,
        "is_floating": fit_error > 0.0,
        "is_fixed": fit_error == 0.0,
        "fit_status": "reconstructed",
        "fit_source": fit_source,
        "parameter_kind": "physical_reconstruction",
        "gradient": gradient,
        **truth,
    }


def _reconstructed_zll_rows(args, primitive_rows, correlation_matrix):
    settings = args.zll_norms
    if not settings:
        return []
    primitive, covariance = _primitive_covariance(primitive_rows, correlation_matrix)
    if settings.model == "factorised_heavy_to_bottom":
        specs = zll_model.factor_specs(settings)
        direct_by_child = {}
        heavy_by_child = {}
        ratio_by_child = {}
        for spec in specs:
            if spec.name not in primitive:
                raise RuntimeError(f"Missing fitted factor {spec.name} for Zll reconstruction")
            if spec.family == "Norm_Zll_l":
                for flavour, child in spec.attachments:
                    direct_by_child[(flavour, tuple(child))] = spec.name
            elif spec.family == "Norm_Zll_heavy_base":
                for flavour, child in spec.attachments:
                    heavy_by_child[tuple(child)] = spec.name
            elif spec.family == "Ratio_Zll_c_over_b":
                for flavour, child in spec.attachments:
                    ratio_by_child[tuple(child)] = spec.name

        rows = []
        native = zll_model.intervals(settings.light_pt_bins)
        for flavour in ("l", "c", "b"):
            for interval in native:
                child = tuple(interval)
                if flavour == "l":
                    name = direct_by_child[("l", child)]
                    value = primitive[name]["fit_value"]
                    variance = covariance(name, name)
                    source = primitive[name]["fit_source"]
                    gradient = {name: 1.0}
                elif flavour == "b":
                    name = heavy_by_child[child]
                    value = primitive[name]["fit_value"]
                    variance = covariance(name, name)
                    source = primitive[name]["fit_source"]
                    gradient = {name: 1.0}
                else:
                    heavy = heavy_by_child[child]
                    ratio = ratio_by_child[child]
                    value, variance = product_value_variance(
                        primitive[heavy]["fit_value"], covariance(heavy, heavy),
                        primitive[ratio]["fit_value"], covariance(ratio, ratio),
                        covariance(heavy, ratio),
                    )
                    source = primitive[heavy]["fit_source"]
                    gradient = {
                        heavy: primitive[ratio]["fit_value"],
                        ratio: primitive[heavy]["fit_value"],
                    }
                truth = _zll_interval_truth_point(
                    args, flavour, interval[0], interval[1]
                )
                rows.append(_physical_row(
                    name=f"mu_Zll_{flavour}_{interval[0]}_{interval[1]}",
                    region="zll", family=f"mu_{flavour}",
                    axis_1_name="probe jet pT", axis_1_low=interval[0],
                    axis_1_high=interval[1], fit_value=value,
                    fit_variance=variance, truth=truth,
                    fit_source=source, gradient=gradient,
                ))
        return rows
    if settings.model != "factorised_to_light":
        return []
    rate_by_child = {}
    ratio_by_child = {}
    for spec in zll_model.factor_specs(settings):
        if spec.name not in primitive:
            raise RuntimeError(f"Missing fitted factor {spec.name} for Zll reconstruction")
        for flavour, child in spec.attachments:
            target = rate_by_child if spec.family == "Norm_Zll_rate" else ratio_by_child
            key = tuple(child) if target is rate_by_child else (flavour, tuple(child))
            if key in target:
                if target[key] == spec.name:
                    continue
                raise RuntimeError(f"Two Zll factors cover physical child {key}")
            target[key] = spec.name

    rows = []
    native = zll_model.intervals(settings.light_pt_bins)
    for flavour in ("l", "c", "b"):
        for interval in native:
            rate_name = rate_by_child[interval]
            rate = primitive[rate_name]
            if flavour == "l":
                value = rate["fit_value"]
                variance = covariance(rate_name, rate_name)
                gradient = {rate_name: 1.0}
            else:
                ratio_name = ratio_by_child[(flavour, interval)]
                ratio = primitive[ratio_name]
                value, variance = product_value_variance(
                    rate["fit_value"], covariance(rate_name, rate_name),
                    ratio["fit_value"], covariance(ratio_name, ratio_name),
                    covariance(rate_name, ratio_name),
                )
                gradient = {
                    rate_name: ratio["fit_value"],
                    ratio_name: rate["fit_value"],
                }
            truth = _zll_interval_truth_point(
                args, flavour, interval[0], interval[1]
            )
            rows.append(_physical_row(
                name=f"mu_Zll_{flavour}_{interval[0]}_{interval[1]}",
                region="zll", family=f"mu_{flavour}",
                axis_1_name="probe jet pT", axis_1_low=interval[0],
                axis_1_high=interval[1], fit_value=value,
                fit_variance=variance, truth=truth,
                fit_source=rate["fit_source"], gradient=gradient,
            ))

    # Interpret the positive base/ratio coordinates in physical yield and
    # composition coordinates without changing the fitted TREx model.
    for interval in native:
        rate_name = rate_by_child[interval]
        rc_name = ratio_by_child[("c", interval)]
        rb_name = ratio_by_child[("b", interval)]
        rate = primitive[rate_name]["fit_value"]
        rc = primitive[rc_name]["fit_value"]
        rb = primitive[rb_name]["fit_value"]
        yield_points = {
            flavour: yield_io.total_zll_yield_ratio_point(
                args, flavour, interval[0], interval[1]
            )
            for flavour in ("l", "c", "b")
        }
        nl, nc, nb = (yield_points[flavour]["nominal_yield"] for flavour in ("l", "c", "b"))
        nominal_total = nl + nc + nb
        physical_values, jacobian = factorised_zll_physical_coordinates(
            rate, rc, rb, (nl, nc, nb)
        )
        families = ("G", "F_l", "F_c", "F_b")
        values = dict(zip(families, physical_values))
        gradients = {
            family: dict(zip((rate_name, rc_name, rb_name), jacobian[index]))
            for index, family in enumerate(families)
        }
        alt = {flavour: yield_points[flavour]["alternative_yield"] for flavour in ("l", "c", "b")}
        alt_total = sum(alt.values())
        if alt_total <= 0.0:
            raise RuntimeError(f"Invalid Zll alternative yields for physical reconstruction in {interval}")
        truth_values = {
            "G": alt_total / nominal_total,
            "F_l": alt["l"] / alt_total,
            "F_c": alt["c"] / alt_total,
            "F_b": alt["b"] / alt_total,
        }
        for family in families:
            gradient = gradients[family]
            variance = sum(
                gradient[left] * gradient[right] * covariance(left, right)
                for left in gradient for right in gradient
            )
            truth = {
                "ratio": truth_values[family], "ratio_error": 0.0,
                "nominal_yield": nominal_total, "nominal_error": math.nan,
                "alternative_yield": alt_total, "alternative_error": math.nan,
                "truth_definition": "derived from complete nominal/alternative Zll flavour yields",
            }
            rows.append(_physical_row(
                name=f"{family}_Zll_{interval[0]}_{interval[1]}", region="zll",
                family=family, axis_1_name="probe jet pT",
                axis_1_low=interval[0], axis_1_high=interval[1],
                fit_value=values[family], fit_variance=variance, truth=truth,
                fit_source=primitive[rate_name]["fit_source"], gradient=gradient,
            ))
    return rows


def _reconstructed_wprobe_rows(args, primitive_rows, correlation_matrix):
    settings = args.wprobe_norms
    # The reconstructed physical W composition rows are derived only for the
    # models which have a shared pair base.  ``role_separated_one_charm`` has
    # the same base attachments as the economical factorised model, but its
    # lc and cl children use distinct ratio parameters.  The independent
    # ll/lc/cl endpoint has no shared base and therefore has no derived rows.
    if not settings or settings.model not in {
        "factorised_one_charm", "role_separated_one_charm",
    }:
        return []
    primitive, covariance = _primitive_covariance(primitive_rows, correlation_matrix)
    base_by_attachment = {}
    charm_by_attachment = {}
    for spec in wprobe_model.factor_specs(settings):
        if spec.name not in primitive:
            raise RuntimeError(f"Missing fitted factor {spec.name} for W reconstruction")
        target = base_by_attachment if spec.family == "Norm_W_recoPair" else charm_by_attachment
        for attachment in spec.attachments:
            if attachment in target:
                raise RuntimeError(f"Two W factors cover physical attachment {attachment}")
            target[attachment] = spec.name

    rows = []
    for attachment, base_name in sorted(base_by_attachment.items()):
        pair, leading, subleading = attachment
        base = primitive[base_name]
        if pair == "ll":
            value = base["fit_value"]
            variance = covariance(base_name, base_name)
            gradient = {base_name: 1.0}
        else:
            ratio_name = charm_by_attachment[attachment]
            ratio = primitive[ratio_name]
            value, variance = product_value_variance(
                base["fit_value"], covariance(base_name, base_name),
                ratio["fit_value"], covariance(ratio_name, ratio_name),
                covariance(base_name, ratio_name),
            )
            gradient = {
                base_name: ratio["fit_value"],
                ratio_name: base["fit_value"],
            }
        truth = normfactor_policy.wprobe_attachment_truth_point(args, attachment)
        rows.append(_physical_row(
            name=(f"mu_W_{pair}_lead{leading[0]}_{leading[1]}_"
                  f"sub{subleading[0]}_{subleading[1]}"),
            region="ttbar_lc_enhanced", family=f"mu_{pair}",
            axis_1_name="leading W pT", axis_1_low=leading[0],
            axis_1_high=leading[1], axis_2_name="subleading W pT",
            axis_2_low=subleading[0], axis_2_high=subleading[1],
            fit_value=value, fit_variance=variance, truth=truth,
            fit_source=base["fit_source"], gradient=gradient,
        ))
    return rows


def _blocks(text):
    current = None
    for raw in text.splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        key, sep, value = raw.strip().partition(":")
        if key in {"Job", "Fit", "Region", "Sample", "NormFactor"}:
            current = {"_kind": key, key: value.strip()}; yield current
        elif current is not None and sep:
            current[key] = value.strip()


def generated_normfactor_inventory(config_file: Path) -> NormFactorDiagnosticInventory:
    """Classify every rendered NormFactor for the maintained diagnostics.

    ``describe_normfactor`` remains the sole parser for physics-owned names.
    An expression is deterministic in the rendered TREx model and therefore
    deliberately excluded from a primitive fitted-NF truth comparison.  The
    D1c migration nuisance is explicitly accounted for in the correlation
    diagnostic, where its fit correlations are meaningful; an alternative-MC
    truth ratio is not defined for it.
    """
    blocks = [
        block for block in _blocks(config_file.read_text())
        if block["_kind"] == "NormFactor"
    ]
    names = tuple(block["NormFactor"] for block in blocks)
    plotted: list[str] = []
    deliberately_excluded: list[tuple[str, str]] = []
    unknown: list[str] = []
    for block, name in zip(blocks, names):
        if block.get("Expression"):
            deliberately_excluded.append((name, "deterministic_expression"))
            continue
        try:
            description = normfactor_semantics.describe_normfactor(name)
        except ValueError:
            unknown.append(name)
            continue
        if description.parameter_kind == "scale_factor":
            deliberately_excluded.append((name, "scale_factor_plot"))
        elif description.parameter_kind == "migration":
            deliberately_excluded.append((name, "migration_correlation_only"))
        else:
            plotted.append(name)
    return NormFactorDiagnosticInventory(
        all_parameters=names,
        plotted=tuple(plotted),
        deliberately_excluded=tuple(deliberately_excluded),
        unknown=tuple(unknown),
    )


def generated_normfactor_parameters(config_file: Path) -> list[str]:
    inventory = generated_normfactor_inventory(config_file)
    if inventory.unknown:
        raise RuntimeError(
            "Unmatched generated NormFactor block(s) in "
            f"{config_file}: {', '.join(inventory.unknown)}. Add explicit "
            "physics semantics or mark a deterministic expression."
        )
    if not inventory.plotted:
        raise RuntimeError(f"No supported region normalisation parameters in {config_file}")
    if len(inventory.plotted) != len(set(inventory.plotted)):
        raise RuntimeError(f"Duplicate supported NormFactor blocks in {config_file}")
    return list(inventory.plotted)


def generated_norm_w_parameters(config_file: Path) -> list[str]:
    return [name for name in generated_normfactor_parameters(config_file) if name.startswith("Norm_W_")]


def resolve_fit_point(result_file: Path, config_file: Path, name: str):
    fitted = read_fit_result_parameter(result_file, name)
    if fitted is not None:
        return "fitted", fitted[0], fitted[1]
    fixed = _read_constant_normfactor(config_file, name)
    if fixed is not None:
        return "fixed", fixed[0], 0.0
    raise RuntimeError(f"Missing active NormFactor {name!r} in {result_file} and no exact fixed value in {config_file}")


def _ratio_point(numerator, numerator_variance, denominator, denominator_variance, **source):
    if denominator <= 0.0:
        raise ZeroDivisionError(f"Invalid truth denominator: {denominator}")
    ratio = numerator / denominator
    ratio_error = math.sqrt(
        numerator_variance / denominator**2
        + numerator**2 * denominator_variance / denominator**4
    )
    return {
        "alternative_yield": numerator,
        "alternative_error": math.sqrt(max(numerator_variance, 0.0)),
        "nominal_yield": denominator,
        "nominal_error": math.sqrt(max(denominator_variance, 0.0)),
        "ratio": ratio,
        "ratio_error": ratio_error,
        **source,
    }


def _zll_factorised_truth_points(args) -> dict[str, dict]:
    cached = getattr(args, "runtime_cache", {}).get("_plot_zll_factorised_truth_points")
    if cached is not None:
        return cached
    settings = getattr(args, "zll_norms", None)
    if not settings:
        raise RuntimeError("Factorised Zll truth requested without [zll_norms]")

    point_cache = {}

    def fine_point(flavour: str, interval: tuple[int, int]) -> dict:
        key = (flavour, interval)
        if key not in point_cache:
            point_cache[key] = yield_io.total_zll_yield_ratio_point(
                args,
                flavour,
                interval[0],
                interval[1],
            )
        return point_cache[key]

    result = {}
    rate_by_child = {}
    specs = tuple(zll_model.factor_specs(settings))

    if settings.model == "factorised_heavy_to_bottom":
        heavy_by_child = {}
        for spec in specs:
            if spec.family != "Norm_Zll_heavy_base":
                continue
            children = sorted({tuple(child) for flavour, child in spec.attachments if flavour == "b"})
            payload = [fine_point("b", child) for child in children]
            truth = _ratio_point(
                sum(row["alternative_yield"] for row in payload),
                sum(row["alternative_error"] ** 2 for row in payload),
                sum(row["nominal_yield"] for row in payload),
                sum(row["nominal_error"] ** 2 for row in payload),
                truth_definition=(
                    "full attached bottom-flavour block: "
                    "sum_alt(bottom) / sum_nominal(bottom)"
                ),
                truth_children=children,
                alternative_samples=sorted({sample for row in payload for sample in row.get("alternative_samples", [])}),
                nominal_samples=sorted({sample for row in payload for sample in row.get("nominal_samples", [])}),
            )
            result[spec.name] = truth
            for child in children:
                if child in heavy_by_child:
                    raise RuntimeError(f"Zll native pT bin has two heavy-base factors: {child}")
                heavy_by_child[child] = (truth["ratio"], truth["ratio_error"], spec.name)

        for spec in specs:
            if spec.family != "Ratio_Zll_c_over_b":
                continue
            children = sorted({tuple(child) for flavour, child in spec.attachments if flavour == "c"})
            payload = {child: fine_point("c", child) for child in children}
            numerator = sum(row["alternative_yield"] for row in payload.values())
            numerator_variance = sum(row["alternative_error"] ** 2 for row in payload.values())
            grouped = defaultdict(list)
            for child in children:
                if child not in heavy_by_child:
                    raise RuntimeError(f"No Zll heavy-base truth covers native pT bin {child}")
                grouped[heavy_by_child[child][2]].append(child)
            denominator = 0.0
            denominator_variance = 0.0
            for heavy_name, block_children in grouped.items():
                heavy_truth, heavy_error, _ = heavy_by_child[block_children[0]]
                nominal = sum(payload[child]["nominal_yield"] for child in block_children)
                nominal_variance = sum(payload[child]["nominal_error"] ** 2 for child in block_children)
                denominator += heavy_truth * nominal
                denominator_variance += (
                    heavy_truth * heavy_truth * nominal_variance
                    + nominal * nominal * heavy_error * heavy_error
                )
            result[spec.name] = _ratio_point(
                numerator, numerator_variance, denominator, denominator_variance,
                truth_definition=(
                    "full attached charm-flavour block divided by "
                    "sum(bottom-base truth * nominal(charm))"
                ),
                truth_children=children,
                heavy_truth_parameters=sorted(grouped),
                alternative_samples=sorted({sample for row in payload.values() for sample in row.get("alternative_samples", [])}),
                nominal_samples=sorted({sample for row in payload.values() for sample in row.get("nominal_samples", [])}),
            )
        args.runtime_cache["_plot_zll_factorised_truth_points"] = result
        return result

    for spec in specs:
        if spec.family != "Norm_Zll_rate":
            continue
        children = sorted({tuple(child) for flavour, child in spec.attachments if flavour == "l"})
        payload = [fine_point("l", child) for child in children]
        truth = _ratio_point(
            sum(row["alternative_yield"] for row in payload),
            sum(row["alternative_error"] ** 2 for row in payload),
            sum(row["nominal_yield"] for row in payload),
            sum(row["nominal_error"] ** 2 for row in payload),
            truth_definition=(
                "full attached light-flavour block: "
                "sum_alt(light) / sum_nominal(light)"
            ),
            truth_children=children,
            alternative_samples=sorted({sample for row in payload for sample in row.get("alternative_samples", [])}),
            nominal_samples=sorted({sample for row in payload for sample in row.get("nominal_samples", [])}),
        )
        result[spec.name] = truth
        for child in children:
            if child in rate_by_child:
                raise RuntimeError(f"Zll native pT bin has two rate factors: {child}")
            rate_by_child[child] = (truth["ratio"], truth["ratio_error"], spec.name)

    for spec in specs:
        if spec.family == "Norm_Zll_rate":
            continue
        flavour = "c" if spec.family == "Ratio_Zll_c_over_l" else "b"
        children = sorted({tuple(child) for attached_flavour, child in spec.attachments if attached_flavour == flavour})
        payload = {child: fine_point(flavour, child) for child in children}
        numerator = sum(row["alternative_yield"] for row in payload.values())
        numerator_variance = sum(row["alternative_error"] ** 2 for row in payload.values())

        # A rate factor is common to all native children in its rate block.
        # Propagate that common uncertainty once per block rather than once per
        # child, then combine distinct rate blocks in quadrature.
        grouped = defaultdict(list)
        for child in children:
            if child not in rate_by_child:
                raise RuntimeError(f"No Zll rate truth covers native pT bin {child}")
            grouped[rate_by_child[child][2]].append(child)
        denominator = 0.0
        denominator_variance = 0.0
        for rate_name, block_children in grouped.items():
            mu, mu_error, _ = rate_by_child[block_children[0]]
            nominal = sum(payload[child]["nominal_yield"] for child in block_children)
            nominal_variance = sum(payload[child]["nominal_error"] ** 2 for child in block_children)
            denominator += mu * nominal
            denominator_variance += mu * mu * nominal_variance + nominal * nominal * mu_error * mu_error

        result[spec.name] = _ratio_point(
            numerator,
            numerator_variance,
            denominator,
            denominator_variance,
            truth_definition=(
                f"full attached {flavour}-flavour block: "
                f"sum_alt({flavour}) / "
                f"sum(rate_truth * nominal({flavour}))"
            ),
            truth_children=children,
            rate_truth_parameters=sorted(grouped),
            alternative_samples=sorted({sample for row in payload.values() for sample in row.get("alternative_samples", [])}),
            nominal_samples=sorted({sample for row in payload.values() for sample in row.get("nominal_samples", [])}),
        )

    args.runtime_cache["_plot_zll_factorised_truth_points"] = result
    return result


def _zll_interval_truth_point(args, flavour: str, low: int, high: int) -> dict:
    """Return an exact sum-first truth point on a configured NF interval."""
    settings = getattr(args, "zll_norms", None)
    if not settings:
        raise RuntimeError("Zll interval truth requested without normalisation settings")
    active_edges = tuple(int(value) for value in settings.light_pt_bins)
    children = tuple(
        (left, right)
        for left, right in zip(active_edges[:-1], active_edges[1:])
        if left >= int(low) and right <= int(high)
    )
    if not children or children[0][0] != int(low) or children[-1][1] != int(high):
        raise RuntimeError(
            f"Zll truth interval [{low},{high}) is not covered by active fitted pT "
            f"children {children} from edges {active_edges}"
        )
    payload = [
        yield_io.total_zll_yield_ratio_point(args, flavour, child[0], child[1])
        for child in children
    ]
    return _ratio_point(
        sum(row["alternative_yield"] for row in payload),
        sum(row["alternative_error"] ** 2 for row in payload),
        sum(row["nominal_yield"] for row in payload),
        sum(row["nominal_error"] ** 2 for row in payload),
        truth_definition=(
            f"sum over fitted {flavour}-flavour pT children, then "
            "alternative/nominal"
        ),
        truth_children=children,
        alternative_samples=sorted({sample for row in payload for sample in row.get("alternative_samples", [])}),
        nominal_samples=sorted({sample for row in payload for sample in row.get("nominal_samples", [])}),
    )


def _truth(args, point):
    if point["region"].startswith("ttbar"):
        value = normfactor_policy.ttbar_norm_truth_point(args, point["name"])
        return value["ratio"], value["ratio_error"], value

    if point["family"] in {"l", "c", "b"}:
        value = _zll_interval_truth_point(
            args,
            point["family"],
            point["axis_1_low"],
            point["axis_1_high"],
        )
    else:
        points = _zll_factorised_truth_points(args)
        try:
            value = points[point["name"]]
        except KeyError as exc:
            raise KeyError(f"No factorised Zll truth point for {point['name']}") from exc
    return value["ratio"], value["ratio_error"], value


def _save(fig, stem, formats):
    save_figure(fig, Path(stem), formats)


def _title(region, family=None):
    title = REGION_LABEL[region]
    if family:
        title += f": {_family_label(family)}"
    return title


def _ordered(rows):
    return sorted(rows, key=lambda r: (r["axis_1_low"], r["axis_1_high"], r["axis_2_low"] if r["axis_2_low"] is not None else -1, r["axis_2_high"] if r["axis_2_high"] is not None else -1, r["subfamily"]))


def family_rows(rows, region, family):
    """Select one exact region/family plot payload (never a prefix match)."""
    return [row for row in rows if row["region"] == region and row["family"] == family]


def _category_key(row):
    return (
        row["axis_1_low"],
        row["axis_1_high"],
        row["axis_2_low"],
        row["axis_2_high"],
        row["subfamily"],
    )


def _labels(rows):
    labels = []
    for row in rows:
        first = format_pt_range(row["axis_1_low"], row["axis_1_high"])
        if row["axis_2_low"] is None:
            labels.append(first)
            continue
        second = format_pt_range(row["axis_2_low"], row["axis_2_high"])
        labels.append(f"{first} / {second}")
    return labels


def _scatter(rows, output, formats, region, summary=False):
    fig, ax = plt.subplots(figsize=(7.0, 6.3))
    values = []
    family_order = FAMILY_ORDER.get(region, ())
    families = sorted(
        {row["family"] for row in rows},
        key=lambda family: (
            family_order.index(family) if family in family_order else 99,
            family,
        ),
    )

    for family in families:
        points = [row for row in rows if row["family"] == family]
        floating = [row for row in points if row["is_floating"]]
        fixed = [row for row in points if row["is_fixed"]]
        colour = _family_colour(family)
        marker = _family_marker(family)

        if floating:
            ax.errorbar(
                [row["truth_value"] for row in floating],
                [row["fit_value"] for row in floating],
                yerr=[row["fit_uncertainty_up"] for row in floating],
                fmt=marker,
                color=colour,
                markerfacecolor=colour,
                markeredgecolor=colour,
                markersize=7.0,
                elinewidth=1.2,
                capsize=2.5,
                linestyle="None",
                label=_family_label(family),
            )
            values.extend(
                value
                for row in floating
                for value in (row["truth_value"], row["fit_value"])
            )

        if fixed:
            ax.scatter(
                [row["truth_value"] for row in fixed],
                [row["fit_value"] for row in fixed],
                marker=marker,
                facecolors="white",
                edgecolors=colour,
                linewidths=1.2,
                s=52,
                label=_family_label(family) + " (fixed)",
            )
            values.extend(
                value
                for row in fixed
                for value in (row["truth_value"], row["fit_value"])
            )

    low, high = min(values), max(values)
    margin = max(0.03, 0.08 * max(high - low, 0.4))
    low -= margin
    high += margin
    ax.plot((low, high), (low, high), "--", color="0.45", linewidth=1.2)
    ax.set_xlim(low, high)
    ax.set_ylim(low, high)
    ax.set_aspect("equal")
    ax.set_xlabel("Truth normalisation factor", fontsize=PLOT_AXIS_LABEL_SIZE)
    ax.set_ylabel("Fitted normalisation factor", fontsize=PLOT_AXIS_LABEL_SIZE)
    ax.set_title(
        "All regions" if summary else _title(region),
        fontsize=PLOT_TITLE_SIZE,
    )
    ax.grid(alpha=0.28, linewidth=0.8)
    ax.tick_params(axis="both", labelsize=PLOT_TICK_SIZE)
    # Keep the legend outside the populated fit-vs-truth plane.  A dense
    # combined fit can contain many families; ``loc='best'`` then places a
    # large opaque box directly on top of the points and hides the comparison.
    ax.legend(
        fontsize=PLOT_LEGEND_SIZE,
        title="Family",
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        frameon=False,
    )
    fig.subplots_adjust(right=0.76)
    _save(
        fig,
        output / "plots" / (
            "summary/fit_vs_truth_all_regions"
            if summary
            else f"{region}/fit_vs_truth"
        ),
        formats,
    )


def _family_plots(rows, output, formats, region, family, plot_types=None):
    plot_types = set(plot_types or {"comparison", "delta", "pull"})
    rows = _ordered(rows)
    count = len(rows)
    x = np.arange(count, dtype=float)
    labels = _labels(rows)
    width = min(max(8.0, 0.86 * count), 14.0)
    colour = _family_colour(family)
    marker = _family_marker(family)

    fit_errors = [
        row["fit_uncertainty_up"] if row["is_floating"] else 0.0
        for row in rows
    ]
    truth_errors = [
        row["truth_uncertainty"]
        if math.isfinite(row["truth_uncertainty"])
        else 0.0
        for row in rows
    ]

    fig, (top, ratio) = plt.subplots(
        2,
        1,
        sharex=True,
        figsize=(width, 6.6),
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06},
    )

    top.errorbar(
        x,
        [row["fit_value"] for row in rows],
        yerr=fit_errors,
        fmt=marker,
        color=colour,
        markerfacecolor=colour,
        markeredgecolor=colour,
        markersize=6.8,
        elinewidth=1.2,
        capsize=2.5,
        linestyle="None",
        label="Fitted",
    )
    top.errorbar(
        x,
        [row["truth_value"] for row in rows],
        yerr=truth_errors,
        fmt="D",
        color="0.35",
        markerfacecolor="white",
        markeredgecolor="0.35",
        markeredgewidth=1.1,
        markersize=5.8,
        elinewidth=1.1,
        capsize=2.3,
        linestyle="None",
        label="Truth",
    )

    fixed = [index for index, row in enumerate(rows) if row["is_fixed"]]
    if fixed:
        top.scatter(
            fixed,
            [rows[index]["fit_value"] for index in fixed],
            facecolors="white",
            edgecolors=colour,
            linewidths=1.2,
            marker=marker,
            s=48,
            zorder=5,
            label="Fixed",
        )

    ratio.errorbar(
        x,
        [row["fit_over_truth"] for row in rows],
        yerr=[
            error / row["truth_value"]
            for error, row in zip(fit_errors, rows)
        ],
        fmt=marker,
        color=colour,
        markerfacecolor=colour,
        markeredgecolor=colour,
        markersize=6.2,
        elinewidth=1.1,
        capsize=2.2,
        linestyle="None",
    )

    top.set_title(_title(region, family), fontsize=PLOT_TITLE_SIZE)
    top.set_ylabel("Normalisation factor", fontsize=PLOT_AXIS_LABEL_SIZE)
    top.grid(alpha=0.28, linewidth=0.8)
    top.tick_params(axis="both", labelsize=PLOT_TICK_SIZE)
    top.legend(
        fontsize=PLOT_LEGEND_SIZE,
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        frameon=False,
    )

    ratio.axhline(
        1.0,
        color="salmon",
        linestyle="--",
        linewidth=1.25,
        alpha=0.8,
    )
    ratio.set_ylabel("Fit / truth", fontsize=PLOT_AXIS_LABEL_SIZE)
    ratio.set_xticks(x, labels)
    ratio.grid(alpha=0.28, linewidth=0.8)
    ratio.tick_params(axis="both", labelsize=PLOT_TICK_SIZE)

    is_two_dimensional = rows[0]["axis_2_low"] is not None
    if is_two_dimensional:
        w1_intervals = sorted(
            {
                (row["axis_1_low"], row["axis_1_high"])
                for row in rows
            }
        )
        for index in range(1, count):
            previous = rows[index - 1]
            current = rows[index]
            if (current["axis_1_low"], current["axis_1_high"]) != (
                previous["axis_1_low"],
                previous["axis_1_high"],
            ):
                top.axvline(index - 0.5, color="0.62", linewidth=0.8)
                ratio.axvline(index - 0.5, color="0.62", linewidth=0.8)

        for low, high in w1_intervals:
            indices = [
                index
                for index, row in enumerate(rows)
                if (row["axis_1_low"], row["axis_1_high"]) == (low, high)
            ]
            ratio.text(
                float(np.mean(indices)),
                -0.43,
                "W1 " + format_pt_range(low, high, unit=True, math_text=True),
                transform=ratio.get_xaxis_transform(),
                ha="center",
                va="top",
                fontsize=9.0,
            )
        ratio.set_xlabel(r"W2 $p_T$ [GeV]", fontsize=PLOT_AXIS_LABEL_SIZE)
        bottom_margin = 0.28
    else:
        ratio.set_xlabel(r"Jet $p_T$ [GeV]", fontsize=PLOT_AXIS_LABEL_SIZE)
        bottom_margin = 0.18

    plt.setp(
        ratio.get_xticklabels(),
        rotation=27 if is_two_dimensional else 20,
        ha="right",
        rotation_mode="anchor",
        fontsize=9 if is_two_dimensional else PLOT_TICK_SIZE,
    )
    fig.subplots_adjust(bottom=bottom_margin)

    stem = output / "plots" / region / family
    if "comparison" in plot_types:
        _save(fig, stem / "comparison", formats)
    else:
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(width, 4.1))
    ax.errorbar(
        x,
        [row["delta"] for row in rows],
        yerr=fit_errors,
        fmt=marker,
        color=colour,
        markerfacecolor=colour,
        markeredgecolor=colour,
        markersize=6.5,
        elinewidth=1.1,
        capsize=2.3,
        linestyle="None",
    )
    ax.axhline(0.0, color="0.35", linewidth=1.1)
    limit = max(
        [
            abs(row["delta"])
            + (row["fit_uncertainty_up"] if row["is_floating"] else 0.0)
            for row in rows
        ]
        + [0.05]
    )
    ax.set_ylim(-1.15 * limit, 1.15 * limit)
    ax.set_title(_title(region, family), fontsize=PLOT_TITLE_SIZE)
    ax.set_ylabel("Fit - truth", fontsize=PLOT_AXIS_LABEL_SIZE)
    ax.set_xlabel(r"$p_T$ bin [GeV]", fontsize=PLOT_AXIS_LABEL_SIZE)
    ax.set_xticks(x, labels)
    ax.grid(alpha=0.28, linewidth=0.8)
    ax.tick_params(axis="both", labelsize=PLOT_TICK_SIZE)
    plt.setp(
        ax.get_xticklabels(),
        rotation=27 if is_two_dimensional else 20,
        ha="right",
        rotation_mode="anchor",
    )
    fig.subplots_adjust(bottom=0.24)
    if "delta" in plot_types:
        _save(fig, stem / "delta", formats)
    else:
        plt.close(fig)

    pull_rows = [row for row in rows if math.isfinite(row["pull"])]
    if pull_rows:
        fig, ax = plt.subplots(figsize=(width, 4.1))
        pull_x = [rows.index(row) for row in pull_rows]
        pulls = [row["pull"] for row in pull_rows]
        pull_limit = symmetric_limit(pulls, minimum=2.5)
        add_pull_bands(ax, pull_limit)
        ax.scatter(
            pull_x,
            pulls,
            marker=marker,
            color=colour,
            s=46,
            zorder=4,
        )
        ax.set_title(_title(region, family), fontsize=PLOT_TITLE_SIZE)
        ax.set_ylabel("Pointwise pull", fontsize=PLOT_AXIS_LABEL_SIZE)
        ax.set_xlabel(r"$p_T$ bin [GeV]", fontsize=PLOT_AXIS_LABEL_SIZE)
        ax.set_xticks(x, labels)
        ax.tick_params(axis="both", labelsize=PLOT_TICK_SIZE)
        plt.setp(
            ax.get_xticklabels(),
            rotation=27 if is_two_dimensional else 20,
            ha="right",
            rotation_mode="anchor",
        )
        fig.subplots_adjust(bottom=0.24)
        if "pull" in plot_types:
            _save(fig, stem / "pull", formats)
        else:
            plt.close(fig)

    # Heatmaps are intentionally not produced by default.


def _heatmaps(rows, stem, formats, region, family):
    ybins=sorted({(r["axis_1_low"],r["axis_1_high"]) for r in rows}); xbins=sorted({(r["axis_2_low"],r["axis_2_high"]) for r in rows}); lookup={(r["axis_1_low"],r["axis_1_high"],r["axis_2_low"],r["axis_2_high"]):r for r in rows}
    specs=(("truth","truth_value","Truth normalisation factor",None),("fit","fit_value","Fitted normalisation factor",None),("fit_over_truth","fit_over_truth","Fit / truth",1),("delta","delta","Fit - truth",0),("pull","pull","Pointwise pull",0))
    for filename,key,label,centre in specs:
        matrix=np.ma.masked_all((len(ybins),len(xbins)))
        for iy,y in enumerate(ybins):
            for ix,x in enumerate(xbins):
                r=lookup.get((*y,*x)); value=None if r is None else r[key]
                if value is not None and math.isfinite(value): matrix[iy,ix]=value
        if matrix.count()==0: continue
        vmax=max(abs(float(matrix.min())-(centre or 0)),abs(float(matrix.max())-(centre or 0))) if centre is not None else None
        fig,ax=plt.subplots(figsize=(max(5,.9*len(xbins)+2),max(4,.65*len(ybins)+2))); im=ax.imshow(matrix,aspect="auto",cmap="RdBu_r" if centre is not None else "viridis",vmin=(centre-vmax if centre is not None else None),vmax=(centre+vmax if centre is not None else None))
        for iy in range(len(ybins)):
            for ix in range(len(xbins)):
                if not matrix.mask[iy,ix]: ax.text(ix,iy,f"{matrix[iy,ix]:.3g}",ha="center",va="center",fontsize=PLOT_TICK_SIZE)
        ax.set(title=_title(region,family),xlabel=r"W2 $p_T$ [GeV]",ylabel=r"W1 $p_T$ [GeV]",xticks=range(len(xbins)),xticklabels=[f"{a}-{b}" for a,b in xbins],yticks=range(len(ybins)),yticklabels=[f"{a}-{b}" for a,b in ybins]);fig.colorbar(im,ax=ax,label=label);_save(fig,stem/f"heatmap_{filename}",formats)


def _overview(rows, output, formats, region):
    """Overlay all NF families in this region on a common canvas."""
    order = FAMILY_ORDER.get(region, ())
    families = sorted(
        {row["family"] for row in rows},
        key=lambda family: (
            order.index(family) if family in order else 99,
            family,
        ),
    )

    grouped = {
        family: {
            _category_key(row): row
            for row in _ordered(family_rows(rows, region, family))
        }
        for family in families
    }
    # ``axis_2_*`` are absent for one-dimensional factors (SFs, bLep and
    # role-ratio NFs) but are integer-valued for W-pair factors.  Sorting the
    # raw tuple therefore attempts to compare ``None`` with ``int`` as soon
    # as a model contains both families (notably the role-separated and
    # independent W models).  Keep the semantic category key unchanged for
    # dictionary lookups and use an explicit physics ordering for the canvas.
    keys = sorted(
        {
            key
            for payload in grouped.values()
            for key in payload
        },
        key=lambda key: (
            key[0],
            key[1],
            -1 if key[2] is None else key[2],
            -1 if key[3] is None else key[3],
            key[4],
        ),
    )
    representative = [
        next(
            payload[key]
            for payload in grouped.values()
            if key in payload
        )
        for key in keys
    ]

    x = np.arange(len(keys), dtype=float)
    dense = region == "ttbar_lc_enhanced"
    offsets = np.linspace(-0.22, 0.22, len(families)) if dense else np.linspace(-0.12, 0.12, len(families))
    width = min(max(8.0 if dense else 8.7, 0.9 * len(keys)), 13.8 if dense else 9.0)
    fit_size, truth_size, truth_alpha = (5.7, 5.3, .60) if dense else (7.3, 6.8, .73)
    markers = {family: _family_marker(family) for family in families}

    fig, (top, ratio) = plt.subplots(
        2,
        1,
        sharex=True,
        figsize=(width, 7.0),
        gridspec_kw={
            "height_ratios": [3, 1],
            "hspace": 0.06,
        },
    )

    for family, offset in zip(families, offsets):
        available = [
            (index, grouped[family][key])
            for index, key in enumerate(keys)
            if key in grouped[family]
        ]
        positions = (
            np.array(
                [index for index, _ in available],
                dtype=float,
            )
            + offset
        )
        payload = [row for _, row in available]

        colour = _family_colour(family)
        marker = markers.get(family, "o")
        fit_errors = [
            row["fit_uncertainty_up"]
            if row["is_floating"]
            else 0.0
            for row in payload
        ]

        top.errorbar(
            positions,
            [row["fit_value"] for row in payload],
            yerr=fit_errors,
            fmt=marker,
            color=colour,
            markerfacecolor=colour,
            markeredgecolor=colour,
            markersize=fit_size,
            elinewidth=1.2,
            capsize=2.3,
            linestyle="None",
            label=_family_label(family),
        )

        top.errorbar(
            positions,
            [row["truth_value"] for row in payload],
            yerr=[
                row["truth_uncertainty"]
                if math.isfinite(row["truth_uncertainty"])
                else 0.0
                for row in payload
            ],
            fmt="o",
            color=colour,
            markerfacecolor="white",
            markeredgecolor=colour,
            markeredgewidth=1.0,
            markersize=truth_size,
            elinewidth=1.0,
            capsize=2.0,
            linestyle="None",
            alpha=truth_alpha,
            zorder=4,
        )

        ratio.errorbar(
            positions,
            [row["fit_over_truth"] for row in payload],
            yerr=[
                error / row["truth_value"]
                for error, row in zip(fit_errors, payload)
            ],
            fmt=marker,
            color=colour,
            markerfacecolor=colour,
            markeredgecolor=colour,
            markersize=fit_size,
            elinewidth=1.1,
            capsize=2.0,
            linestyle="None",
        )

    top.set_title(
        f"{REGION_LABEL[region]}: all families",
        fontsize=PLOT_TITLE_SIZE,
    )
    top.set_ylabel(
        "Normalisation factor",
        fontsize=PLOT_AXIS_LABEL_SIZE,
    )
    top.grid(
        True,
        alpha=0.28,
        linewidth=0.8,
    )
    from matplotlib.lines import Line2D
    handles, labels = top.get_legend_handles_labels()
    handles.append(Line2D([], [], marker="o", markerfacecolor="white", markeredgecolor="0.25", color="0.25", linestyle="None", label="truth"))
    labels.append("truth (open marker)")
    top.legend(
        handles,
        labels,
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        ncol=1,
        frameon=False,
        fontsize=PLOT_LEGEND_SIZE,
    )

    ratio.axhline(
        1.0,
        color="salmon",
        linestyle="--",
        linewidth=1.25,
        alpha=0.8,
    )
    ratio.set_ylabel(
        "Fit / truth",
        fontsize=PLOT_AXIS_LABEL_SIZE,
    )
    ratio.set_xticks(
        x,
        _labels(representative),
    )
    ratio.set_xlabel(
        r"W1 / W2 $p_T$ bins [GeV]"
        if representative[0]["axis_2_low"] is not None
        else r"Jet $p_T$ bin [GeV]",
        fontsize=PLOT_AXIS_LABEL_SIZE,
    )
    ratio.grid(
        True,
        alpha=0.28,
        linewidth=0.8,
    )
    plt.setp(
        ratio.get_xticklabels(),
        rotation=27 if dense else 18,
        ha="right",
        rotation_mode="anchor",
        fontsize=9 if dense else PLOT_TICK_SIZE,
    )

    # The family legend is intentionally outside the data area.  This keeps
    # the overview readable when all Zll/W-probe families are present.
    fig.subplots_adjust(bottom=0.19, right=0.77)
    _save(
        fig,
        output / "plots" / region / "overview",
        formats,
    )


POINT_FIELDS = ["name","region","family","subfamily","axis_1_name","axis_1_low","axis_1_high","axis_2_name","axis_2_low","axis_2_high","fit_value","fit_uncertainty_up","fit_uncertainty_down","truth_value","truth_uncertainty","delta","relative_delta","fit_over_truth","pull","is_floating","is_fixed","fit_status","fit_source","alternative_yield","alternative_error","nominal_yield","nominal_error","truth_definition"]


def _write_physical_covariance(output, primitive_rows, physical_rows, correlation_matrix):
    if not physical_rows:
        return []
    primitive, covariance = _primitive_covariance(primitive_rows, correlation_matrix)

    def propagated(left, right):
        return sum(
            left["gradient"][left_name]
            * right["gradient"][right_name]
            * covariance(left_name, right_name)
            for left_name in left["gradient"]
            for right_name in right["gradient"]
        )

    table = output / "tables"
    table.mkdir(parents=True, exist_ok=True)
    covariance_rows = []
    summaries = []
    for region in sorted({row["region"] for row in physical_rows}):
        selected = [row for row in physical_rows if row["region"] == region]
        fit_covariance = np.asarray([
            [propagated(left, right) for right in selected]
            for left in selected
        ], dtype=float)
        if not np.all(np.isfinite(fit_covariance)):
            raise RuntimeError(f"Non-finite reconstructed covariance for {region}")
        if not np.allclose(fit_covariance, fit_covariance.T, atol=1.0e-12, rtol=1.0e-10):
            raise RuntimeError(f"Asymmetric reconstructed covariance for {region}")
        for row_index, left in enumerate(selected):
            for column_index, right in enumerate(selected):
                covariance_rows.append({
                    "region": region,
                    "row": left["name"],
                    "column": right["name"],
                    "fit_covariance": fit_covariance[row_index, column_index],
                })

        total_covariance = fit_covariance + np.diag([
            row["truth_uncertainty"] ** 2 for row in selected
        ])
        residual = np.asarray([row["delta"] for row in selected], dtype=float)
        rank = int(np.linalg.matrix_rank(total_covariance))
        chi_square = float(residual @ np.linalg.pinv(total_covariance) @ residual)
        summaries.append({
            "region": region,
            "number_of_physical_normalisations": len(selected),
            "covariance_rank": rank,
            "correlated_chi_square": chi_square,
            "chi_square_per_rank": chi_square / rank if rank else math.nan,
        })

    with (table / "physical_normalisation_covariance.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(covariance_rows[0]))
        writer.writeheader()
        writer.writerows(covariance_rows)
    with (table / "physical_normalisation_closure.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)
    return summaries


def _write_tables(output, rows):
    table=output/"tables";table.mkdir(parents=True,exist_ok=True)
    with (table/"normfactor_truth_points.csv").open("w",newline="") as h: w=csv.DictWriter(h,fieldnames=POINT_FIELDS,extrasaction="ignore");w.writeheader();w.writerows(rows)
    summary=[]; grouped = defaultdict(list)
    for row in rows:
        grouped[(row["region"], row["family"])].append(row)
    for (region,family), group in sorted(grouped.items()):
        pulls=[abs(r['pull']) for r in group if math.isfinite(r['pull'])]; summary.append(dict(region=region,family=family,number_of_parameters=len(group),number_floating=sum(r['is_floating'] for r in group),number_fixed=sum(r['is_fixed'] for r in group),maximum_absolute_delta=max(abs(r['delta']) for r in group),maximum_relative_delta=max(abs(r['relative_delta']) for r in group),largest_absolute_pull=max(pulls) if pulls else math.nan,number_outside_1_sigma=sum(p>1 for p in pulls),number_outside_2_sigma=sum(p>2 for p in pulls)))
    with (table/"normfactor_truth_summary.csv").open("w",newline="") as h: w=csv.DictWriter(h,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
    return summary


def _normalise_plot_types(raw: str | None) -> set[str]:
    """Parse the small, explicit NF-truth plotting suite selector."""
    allowed = {"default", "overview", "comparison", "delta", "pull", "physical", "all"}
    requested = {
        token.strip().lower()
        for token in str(raw or "default").split(",")
        if token.strip()
    }
    unknown = requested - allowed
    if unknown:
        raise ValueError(
            "--plot-types must contain only: "
            + ", ".join(sorted(allowed))
            + f"; unknown={sorted(unknown)}"
        )
    if "all" in requested:
        return {"comparison", "overview", "families", "physical", "delta", "pull"}
    if "default" in requested:
        requested.remove("default")
        requested.update({"overview", "families"})
    if "physical" in requested:
        requested.add("families")
    if requested.intersection({"comparison", "delta", "pull"}):
        requested.add("families")
    return requested


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings",required=True)
    parser.add_argument("--output-dir")
    parser.add_argument("--regions")
    parser.add_argument("--families")
    parser.add_argument("--plot-types", help="default, overview, comparison, delta, pull, physical, or all")
    parser.add_argument("--formats", default=None, help="Override [plotting].formats")
    ns=parser.parse_args(argv)
    parser2=arguments_utils.parser_arguments()
    args=arguments_utils.args_from_config(parser2.parse_args(["--settings", ns.settings]),parser2)
    plot_types = _normalise_plot_types(ns.plot_types)
    configured_formats = ",".join(args.output_formats)
    formats=[x.strip().lstrip('.') for x in (ns.formats or configured_formats).split(',') if x.strip()]
    if not formats or any(x not in {"pdf","png"} for x in formats): raise ValueError("--formats must contain pdf and/or png")
    if args.fit_target != "alt_mc": raise ValueError("plotnftruth requires fit.target=alt_mc so an alternative-MC truth is defined")
    fit_output=fit_paths.resolve_trex_output_dir(args,must_exist=True); output=(Path(ns.output_dir).expanduser() if ns.output_dir else fit_output/"NFTruthPlots").resolve(); config=fit_paths.resolve_generated_config(args); result=fit_paths.resolve_fit_result_file(args,must_exist=True)
    selected_regions=set(ns.regions.split(',')) if ns.regions else None; selected_families=set(ns.families.split(',')) if ns.families else None; primitive_rows=[]
    for name in generated_normfactor_parameters(config):
        point=parse_normfactor_name(name)
        status,value,error=resolve_fit_point(result,config,name);error = error if status == "fitted" else math.nan;truth,truth_error,source=_truth(args,point);delta,relative,pull=comparison_metrics(value,0 if not math.isfinite(error) else error,truth,truth_error)
        primitive_rows.append({**point,"fit_value":value,"fit_uncertainty_up":error,"fit_uncertainty_down":error,"truth_value":truth,"truth_uncertainty":truth_error,"delta":delta,"relative_delta":relative,"fit_over_truth":value/truth,"pull":pull if status=="fitted" else math.nan,"is_floating":status=="fitted","is_fixed":status=="fixed","fit_status":status,"fit_source":str(result),"parameter_kind":"primitive",**source})
    physical_rows=[]; correlation_matrix=None
    if getattr(args,"zll_norms",None) or getattr(args,"wprobe_norms",None):
        from plot_tools.correlation import load_correlation_matrix
        _parameters, correlation_matrix=load_correlation_matrix(fit_output)
        physical_rows.extend(_reconstructed_zll_rows(args,primitive_rows,correlation_matrix))
        physical_rows.extend(_reconstructed_wprobe_rows(args,primitive_rows,correlation_matrix))
    rows=primitive_rows+physical_rows
    for row in rows:
        row["display_name"] = public_parameter_display_name(row["name"])
    rows=[row for row in rows if not selected_regions or row['region'] in selected_regions]
    rows=[row for row in rows if not selected_families or row['family'] in selected_families]
    if not rows: raise RuntimeError("No native NormFactors remain after requested region/family filters")
    for generated in (output/"plots", output/"tables"):
        if generated.exists():
            shutil.rmtree(generated)
    summary=_write_tables(output,rows)
    covariance_summary=_write_physical_covariance(output,primitive_rows,physical_rows,correlation_matrix) if physical_rows else []
    by_region=defaultdict(list)
    for row in rows: by_region[row['region']].append(row)
    for region, group in by_region.items():
        if "comparison" in plot_types:
            _scatter(group,output,formats,region)
        if "overview" in plot_types:
            _overview(group,output,formats,region)
        if "families" in plot_types:
            for family in sorted({r['family'] for r in group}):
                family_group = family_rows(rows, region, family)
                if family_group:
                    family_plot_types = {
                        key for key in ("comparison", "delta", "pull")
                        if key in plot_types
                    } or {"comparison", "delta", "pull"}
                    _family_plots(
                        family_group,output,formats,region,family,
                        family_plot_types,
                    )
    if len(by_region)>1 and "comparison" in plot_types:
        _scatter(rows,output,formats,"",summary=True)
    print("NormFactor truth comparison")
    for item in summary: print(f"{REGION_LABEL[item['region']]}  {item['family']}: {item['number_of_parameters']} parameters, max |delta| = {item['maximum_absolute_delta']:.4g}, max |pull| = {item['largest_absolute_pull']:.4g}")
    for item in covariance_summary: print(f"{REGION_LABEL[item['region']]} reconstructed closure: chi2/rank = {item['correlated_chi_square']:.4g}/{item['covariance_rank']}")
    pulls=[abs(r['pull']) for r in rows if math.isfinite(r['pull'])];print(f"Overall: parameters: {len(rows)}; outside 1 sigma: {sum(x>1 for x in pulls)}; outside 2 sigma: {sum(x>2 for x in pulls)}");print("Primitive pointwise pulls omit correlations; reconstructed closure uses the full fitted covariance.");print(f"Output directory: {output}")
    return 0

if __name__ == "__main__": raise SystemExit(main())
