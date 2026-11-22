"""Factorised Zll flavour model and exact attachment inventory."""

from __future__ import annotations

from dataclasses import dataclass
import math

from .fit_settings import ParameterSetting


@dataclass(frozen=True)
class ZllFactorSpec:
    name: str
    family: str
    interval: tuple[int, int]
    attachments: tuple[tuple[str, tuple[int, int]], ...]
    setting: ParameterSetting


def intervals(edges):
    return tuple((int(low), int(high)) for low, high in zip(edges[:-1], edges[1:]))


def fine_children(native_edges, interval):
    fine = intervals(native_edges)
    children = tuple(item for item in fine if item[0] >= interval[0] and item[1] <= interval[1])
    if not children or children[0][0] != interval[0] or children[-1][1] != interval[1]:
        raise ValueError(f"Incomplete Zll pT coverage for {interval}")
    return children


def factor_specs(settings):
    native = settings.light_pt_bins
    specs = []
    if settings.rate_model == "per_flavour_pt" and settings.composition_model == "fixed":
        for flavour in ("l", "c", "b"):
            for interval in intervals(settings.pt_bins(flavour)):
                specs.append(ZllFactorSpec(
                    f"Norm_Zll_{flavour}_{interval[0]}_{interval[1]}",
                    f"Norm_Zll_{flavour}", interval,
                    tuple((flavour, child) for child in fine_children(native, interval)),
                    settings.setting({"l": "light", "c": "charm", "b": "bottom"}[flavour]),
                ))
        return tuple(specs)
    if settings.composition_model == "charm_to_bottom_ratio":
        # L is an independent light base.  H is a bottom-anchored
        # heavy-flavour base attached to both heavy flavours, while the
        # residual c/b ratio is attached only to c.  The two heavy families
        # therefore share physical children without introducing a c x b
        # Cartesian template partition.
        for interval in intervals(settings.light_pt_bins):
            specs.append(ZllFactorSpec(
                f"Norm_Zll_l_{interval[0]}_{interval[1]}",
                "Norm_Zll_l", interval,
                tuple(("l", child) for child in fine_children(native, interval)),
                settings.setting("light"),
            ))
        for interval in intervals(settings.bottom_pt_bins):
            children = fine_children(native, interval)
            specs.append(ZllFactorSpec(
                f"Norm_Zll_heavy_base_{interval[0]}_{interval[1]}",
                "Norm_Zll_heavy_base", interval,
                tuple((flavour, child) for flavour in ("c", "b") for child in children),
                settings.setting("heavy_base"),
            ))
        for interval in intervals(settings.charm_pt_bins):
            children = fine_children(native, interval)
            specs.append(ZllFactorSpec(
                f"Ratio_Zll_c_over_b_{interval[0]}_{interval[1]}",
                "Ratio_Zll_c_over_b", interval,
                tuple(("c", child) for child in children),
                settings.setting("c_over_b"),
            ))
        return tuple(specs)
    if not (
        settings.rate_model == "shared_rate_pt"
        and settings.composition_model == "heavy_to_light_ratios"
    ):
        raise ValueError(
            "Unsupported Zll rate/composition model "
            f"{settings.rate_model}/{settings.composition_model}"
        )
    for interval in intervals(settings.light_pt_bins):
        children = fine_children(native, interval)
        specs.append(ZllFactorSpec(
            f"Norm_Zll_rate_{interval[0]}_{interval[1]}", "Norm_Zll_rate", interval,
            tuple((flavour, child) for flavour in ("l", "c", "b") for child in children),
            settings.setting("rate"),
        ))
    for key, family, flavour in (
        (settings.charm_pt_bins, "Ratio_Zll_c_over_l", "c"),
        (settings.bottom_pt_bins, "Ratio_Zll_b_over_l", "b"),
    ):
        for interval in intervals(key):
            specs.append(ZllFactorSpec(
                f"{family}_{interval[0]}_{interval[1]}", family, interval,
                tuple((flavour, child) for child in fine_children(native, interval)),
                settings.setting("c_over_l" if flavour == "c" else "b_over_l"),
            ))
    return tuple(specs)


def factors_for_attachment(settings, flavour, fine_interval):
    return tuple(
        spec for spec in factor_specs(settings)
        if (flavour, tuple(fine_interval)) in spec.attachments
    )


def truth_values_from_points(settings, points):
    """Calculate sum-first factor truths from exact per-flavour fine-bin points.

    ``points[(source, flavour, (low, high))]`` is the attachment yield.  Rate
    factors use alternative/nominal light.  Relative factors divide the pooled
    alternative heavy-flavour yield by nominal yields after their rate truth.
    """
    values = {}
    if settings.rate_model == "per_flavour_pt" and settings.composition_model == "fixed":
        for spec in factor_specs(settings):
            flavour, child = spec.attachments[0]
            nominal = sum(points[("nominal", flavour, item)] for _, item in spec.attachments)
            alternative = sum(points[("alternative", flavour, item)] for _, item in spec.attachments)
            if not math.isfinite(nominal) or nominal <= 0 or not math.isfinite(alternative):
                raise ZeroDivisionError(f"Invalid denominator for {spec.name}: {nominal}")
            values[spec.name] = alternative / nominal
        return values
    if settings.composition_model == "charm_to_bottom_ratio":
        heavy_by_child = {}
        for spec in factor_specs(settings):
            if spec.family != "Norm_Zll_l":
                continue
            children = tuple(child for flavour, child in spec.attachments)
            nominal = sum(points[("nominal", "l", child)] for child in children)
            alternative = sum(points[("alternative", "l", child)] for child in children)
            if not math.isfinite(nominal) or nominal <= 0 or not math.isfinite(alternative):
                raise ZeroDivisionError(f"Invalid denominator for {spec.name}: {nominal}")
            values[spec.name] = alternative / nominal
        for spec in factor_specs(settings):
            if spec.family != "Norm_Zll_heavy_base":
                continue
            children = tuple(child for flavour, child in spec.attachments if flavour == "b")
            nominal = sum(points[("nominal", "b", child)] for child in children)
            alternative = sum(points[("alternative", "b", child)] for child in children)
            if not math.isfinite(nominal) or nominal <= 0 or not math.isfinite(alternative):
                raise ZeroDivisionError(f"Invalid denominator for {spec.name}: {nominal}")
            values[spec.name] = alternative / nominal
            for child in children:
                heavy_by_child[child] = values[spec.name]
        for spec in factor_specs(settings):
            if spec.family != "Ratio_Zll_c_over_b":
                continue
            children = tuple(child for _, child in spec.attachments)
            numerator = sum(points[("alternative", "c", child)] for child in children)
            denominator = sum(
                points[("nominal", "c", child)] * heavy_by_child[child]
                for child in children
            )
            if not math.isfinite(denominator) or denominator <= 0 or not math.isfinite(numerator):
                raise ZeroDivisionError(f"Invalid denominator for {spec.name}: {denominator}")
            values[spec.name] = numerator / denominator
        return values
    rate_by_child = {}
    for spec in factor_specs(settings):
        if spec.family != "Norm_Zll_rate":
            continue
        children = fine_children(settings.light_pt_bins, spec.interval)
        nominal = sum(points[("nominal", "l", child)] for child in children)
        alternative = sum(points[("alternative", "l", child)] for child in children)
        if not math.isfinite(nominal) or nominal <= 0 or not math.isfinite(alternative):
            raise ZeroDivisionError(f"Invalid denominator for {spec.name}: {nominal}")
        values[spec.name] = alternative / nominal
        for child in children:
            rate_by_child[child] = values[spec.name]
    for spec in factor_specs(settings):
        if spec.family == "Norm_Zll_rate":
            continue
        flavour = "c" if spec.family == "Ratio_Zll_c_over_l" else "b"
        numerator = sum(points[("alternative", flavour, child)] for _, child in spec.attachments)
        denominator = sum(
            points[("nominal", flavour, child)] * rate_by_child[child]
            for _, child in spec.attachments
        )
        if not math.isfinite(denominator) or denominator <= 0 or not math.isfinite(numerator):
            raise ZeroDivisionError(f"Invalid denominator for {spec.name}: {denominator}")
        values[spec.name] = numerator / denominator
    return values
