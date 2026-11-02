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
        and settings.composition_model in {
            "heavy_to_light_ratios", "total_preserving_heavy_ratios",
        }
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
    if settings.composition_model == "total_preserving_heavy_ratios":
        for spec in factor_specs(settings):
            if spec.family != "Norm_Zll_rate":
                continue
            children = fine_children(settings.light_pt_bins, spec.interval)
            nominal = sum(
                points[("nominal", flavour, child)]
                for flavour in ("l", "c", "b") for child in children
            )
            alternative = sum(
                points[("alternative", flavour, child)]
                for flavour in ("l", "c", "b") for child in children
            )
            if not math.isfinite(nominal) or nominal <= 0 or not math.isfinite(alternative):
                raise ZeroDivisionError(f"Invalid denominator for {spec.name}: {nominal}")
            values[spec.name] = alternative / nominal
        for spec in factor_specs(settings):
            if spec.family == "Norm_Zll_rate":
                continue
            flavour = "c" if spec.family == "Ratio_Zll_c_over_l" else "b"
            children = tuple(child for _, child in spec.attachments)
            alternative_heavy = sum(
                points[("alternative", flavour, child)] for child in children
            )
            alternative_light = sum(
                points[("alternative", "l", child)] for child in children
            )
            nominal_heavy = sum(
                points[("nominal", flavour, child)] for child in children
            )
            nominal_light = sum(
                points[("nominal", "l", child)] for child in children
            )
            if (
                not math.isfinite(alternative_heavy) or alternative_heavy <= 0
                or not math.isfinite(alternative_light) or alternative_light <= 0
                or not math.isfinite(nominal_heavy) or nominal_heavy <= 0
                or not math.isfinite(nominal_light) or nominal_light <= 0
            ):
                raise ZeroDivisionError(
                    f"Invalid flavour yields for {spec.name}: "
                    f"alt_{flavour}={alternative_heavy}, alt_l={alternative_light}, "
                    f"nom_{flavour}={nominal_heavy}, nom_l={nominal_light}"
                )
            values[spec.name] = (alternative_heavy / alternative_light) / (
                nominal_heavy / nominal_light
            )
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


def total_preserving_heavy_weights(
    light: float, charm: float, bottom: float,
    charm_ratio: float, bottom_ratio: float,
) -> tuple[float, float, float]:
    """Return light/charm/bottom multipliers that preserve their total yield."""
    values = (light, charm, bottom, charm_ratio, bottom_ratio)
    if not all(math.isfinite(float(value)) for value in values):
        raise ValueError(f"Non-finite Zll composition inputs: {values}")
    if light < 0 or charm < 0 or bottom < 0 or light + charm + bottom <= 0:
        raise ValueError(f"Invalid Zll nominal flavour yields: {values}")
    if charm_ratio <= 0 or bottom_ratio <= 0:
        raise ValueError(f"Zll composition ratios must be positive: {values}")
    denominator = light + charm_ratio * charm + bottom_ratio * bottom
    if not math.isfinite(denominator) or denominator <= 0:
        raise ValueError(f"Invalid Zll composition denominator: {values}")
    scale = (light + charm + bottom) / denominator
    return scale, scale * charm_ratio, scale * bottom_ratio


def build_total_preserving_corrections(args, sample_blocks=None):
    """Build source-composition denominators per fitted Zll region and pT bin."""
    from . import fit_yield_contract, samples_utils
    from . import region_splits

    settings = args.zll_norms
    if settings is None or settings.composition_model != "total_preserving_heavy_ratios":
        raise ValueError("Zll composition denominators require the total-preserving model")
    if sample_blocks is None:
        sample_blocks = fit_yield_contract.generated_sample_blocks(args)
    sources = samples_utils.resolve_yield_source_samples(
        args, "zll", source_kind="nominal", with_run_tag=True
    )
    if not sources:
        raise RuntimeError("No primary nominal Zll source is configured")
    source = sources[0]
    corrections = []
    charm_ratio = f"Ratio_Zll_c_over_l_{settings.charm_pt_bins[0]}_{settings.charm_pt_bins[-1]}"
    bottom_ratio = f"Ratio_Zll_b_over_l_{settings.bottom_pt_bins[0]}_{settings.bottom_pt_bins[-1]}"
    for interval in intervals(settings.light_pt_bins):
        for wp in ("100", "90", "85", "77", "70", "65"):
            names_by_flavour = {
                flavour: fit_yield_contract.zll_interval_sample_patterns(
                    args, flavour, wp, *interval
                )
                for flavour in ("l", "c", "b")
            }
            counts = {len(names) for names in names_by_flavour.values()}
            if len(counts) != 1:
                raise RuntimeError(
                    f"Zll composition categories differ by flavour: WP={wp}, "
                    f"pT={interval}, names={names_by_flavour}"
                )
            category_count = next(iter(counts))
            for category_index in range(category_count):
                raw_categories = ()
                if wp == "65" and region_splits.zll_raw_gn2_parent_replaced(args, wp, interval):
                    raw_categories = region_splits.zll_raw_gn2_categories(args)
                    if category_index >= len(raw_categories):
                        raise RuntimeError(
                            f"Zll raw-GN2 category index is unavailable: "
                            f"WP={wp}, pT={interval}, index={category_index}"
                        )
                    omitted = region_splits.zll_raw_gn2_trex_region_name(
                        raw_categories[category_index], interval
                    )
                    if omitted in args.omitted_regions:
                        continue
                names = {
                    flavour: names_by_flavour[flavour][category_index]
                    for flavour in ("l", "c", "b")
                }
                blocks = {}
                for flavour, sample_name in names.items():
                    matches = [
                        block for block in sample_blocks
                        if str(block.get("Sample", "")) == sample_name
                    ]
                    if len(matches) > 1:
                        raise RuntimeError(
                            f"Duplicate Zll source template block: {sample_name}"
                        )
                    if not matches:
                        blocks = {}
                        break
                    blocks[flavour] = matches[0]
                if not blocks:
                    raise RuntimeError(
                        f"Missing Zll composition template blocks: WP={wp}, "
                        f"pT={interval}, samples={names}"
                    )

                yields = {}
                for flavour, block in blocks.items():
                    histograms = [
                        item.strip() for item in str(block.get("HistoNames", "")).split(",")
                        if item.strip()
                    ]
                    if not histograms:
                        raise RuntimeError(
                            f"Zll composition sample has no histogram: {block.get('Sample')}"
                        )
                    records = [{
                        "histogram_path": path,
                        "sample_block": str(block.get("Sample", "")),
                        "sample_type": str(block.get("Type", "")),
                        "regions": str(block.get("Regions", "")),
                        "histofiles": str(block.get("HistoFiles", "")),
                    } for path in histograms]
                    value, _ = fit_yield_contract.sum_histogram_records(
                        args, source, records
                    )
                    if not math.isfinite(value) or value < 0:
                        raise RuntimeError(
                            f"Invalid nominal Zll composition yield: source={source}, "
                            f"flavour={flavour}, WP={wp}, pT={interval}, sumw={value}"
                        )
                    yields[flavour] = value
                total = sum(yields.values())
                if not math.isfinite(total) or total <= 0:
                    raise RuntimeError(
                        f"Zero nominal Zll composition denominator: source={source}, "
                        f"WP={wp}, pT={interval}, category={category_index}"
                    )
                fractions = {flavour: value / total for flavour, value in yields.items()}
                expression = (
                    f"1/({fractions['l']:.17g}+{charm_ratio}*({fractions['c']:.17g})"
                    f"+{bottom_ratio}*({fractions['b']:.17g})):"
                    f"{charm_ratio},{bottom_ratio}"
                )
                regions = {str(block.get("Regions", "")) for block in blocks.values()}
                if len(regions) != 1:
                    raise RuntimeError(
                        f"Zll composition flavours attach to different regions: "
                        f"WP={wp}, pT={interval}, regions={regions}"
                    )
                category_suffix = ""
                if category_count > 1:
                    sample_name = names["l"]
                    if sample_name.startswith("Zll_source_"):
                        sample_name = "Zll_" + sample_name[len("Zll_source_"):]
                    prefix = "Zll_light_jets_"
                    pt_suffix = f"_{interval[0]}_{interval[1]}"
                    if not sample_name.startswith(prefix) or not sample_name.endswith(pt_suffix):
                        raise RuntimeError(
                            f"Cannot identify Zll composition category in sample {sample_name}"
                        )
                    category_suffix = "_" + sample_name[len(prefix):-len(pt_suffix)]
                label = f"WP{wp}{category_suffix}"
                corrections.append({
                    "NormFactor": (
                        f"ZllCompositionDenominator_{label}_{interval[0]}_{interval[1]}"
                    ),
                    "Nominal": 1.0, "Min": 0.0, "Max": 1000.0,
                    "Expression": expression,
                    "Samples": ", ".join(names.values()),
                    "Regions": next(iter(regions)),
                })
    return corrections
