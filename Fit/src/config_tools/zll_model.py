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
    if settings.model == "independent_flavours":
        for flavour in ("l", "c", "b"):
            for interval in intervals(settings.pt_bins(flavour)):
                specs.append(ZllFactorSpec(
                    f"Norm_Zll_{flavour}_{interval[0]}_{interval[1]}",
                    f"Norm_Zll_{flavour}", interval,
                    tuple((flavour, child) for child in fine_children(native, interval)),
                    settings.setting({"l": "light", "c": "charm", "b": "bottom"}[flavour]),
                ))
        return tuple(specs)
    if settings.model != "factorised_to_light":
        raise ValueError(f"Unsupported Zll normalisation model {settings.model!r}")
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
