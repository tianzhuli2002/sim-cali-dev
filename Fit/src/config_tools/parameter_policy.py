"""Scale-factor policy and direct topology normalisation builders."""

from __future__ import annotations

import math
import fnmatch
import re
from typing import Optional

from . import blep_model, fit_yield_contract, normfactor_policy, region_splits, wprobe_model, zll_model
from .fit_settings import ParameterSetting
from .histonames import (
    check_flavour,
    dedupe_preserve_order,
    samples_for_blep_normfactor_children,
    samples_for_blep_score_normfactor_children,
    samples_for_w_probe_normfactor,
    samples_for_zll_normfactor,
)


def has_zll_normfactor_samples(args) -> bool:
    return args.fit_model.zll.enabled


def pt_pairs_from_args(args):
    pairs = tuple((int(value[0]), int(value[1])) for value in args.jet_pt.values())
    if not pairs:
        raise ValueError("Fit pT grid must contain at least one interval")
    return pairs


def pcbt_wp_for_sf_param(args, jet_flavour: str, wp: str) -> str:
    return sf_parameter_wp(args, jet_flavour, wp)


def sf_parameter_name(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> str:
    from selection_catalogue import sf_parameter_name as render_name
    return render_name(check_flavour(flavour), str(wp), bin_lo, bin_hi)


def sf_setting(args, flavour: str) -> ParameterSetting:
    flavour = check_flavour(flavour)
    try:
        return args.scale_factor_settings[flavour]
    except KeyError as exc:
        raise KeyError(f"Missing scale-factor setting for flavour={flavour}") from exc


def zll_light_65_policy(args) -> str:
    return str(getattr(args, "zll_light_65_policy", "float")).strip().lower()


def sf_parameter_wp(args, flavour: str, wp: str) -> str:
    """Return the physical PCBT label used by a shared SF parameter."""
    if (
        str(flavour) == "l"
        and str(wp) == "65"
        and zll_light_65_policy(args) == "tie_to_70"
    ):
        return "70"
    return str(wp)


def sf_setting_for_parameter(args, flavour: str, wp: str) -> ParameterSetting:
    """Resolve global SF policy plus the optional Zll light-PCBT65 policy."""
    if str(flavour) == "l" and str(wp) == "65":
        explicit = getattr(args, "zll_light_65_setting", None)
        if explicit is not None:
            return explicit
        policy = zll_light_65_policy(args)
        if policy.startswith("fixed:"):
            return ParameterSetting("fixed", fixed_value=float(policy.partition(":")[2]))
        if policy == "truth":
            return ParameterSetting("truth")
        if policy.startswith("gaussian:"):
            percent = float(policy.partition(":")[2].rstrip("%"))
            return ParameterSetting("gaussian", sigma_relative=percent / 100.0)
        if policy == "cdi":
            return ParameterSetting("cdi")
    return sf_setting(args, flavour)


def sf_reference_source(args, flavour: str, wp=None, bin_lo=None, bin_hi=None):
    setting = sf_setting_for_parameter(args, flavour, wp)
    if setting.mode == "float":
        return None
    if setting.mode == "cdi":
        return "cdi"
    if setting.mode == "truth":
        if args.fit_target != "alt_mc":
            raise ValueError(f"SF{flavour}=truth requires target=alt_mc")
        return "truth"
    if setting.mode == "fixed":
        return "constant"
    if setting.mode == "gaussian":
        return "constrain"
    raise ValueError(f"Unsupported scale-factor mode {setting.mode!r}")


def sf_parameter_update(args, flavour: str, cdi_value, truth_value, wp=None, bin_lo=None, bin_hi=None) -> dict:
    source = sf_reference_source(args, flavour, wp, bin_lo, bin_hi)
    setting = sf_setting_for_parameter(args, flavour, wp)
    if source is None:
        return {}
    if source == "constant":
        nominal = setting.fixed_value
    elif source == "cdi":
        nominal = cdi_value()
    elif source == "truth":
        nominal = truth_value()
    elif source == "constrain":
        return {"Tau": setting.tau}
    else:
        raise ValueError(f"Unsupported SF reference source {source!r}")
    return {"Nominal": float(f"{float(nominal):.6g}"), "Constant": "TRUE"}


def build_poi_items(args):
    flavours = ("l",) if args.calibration_profile == "zll" else ("b", "l", "c")
    pt_items = []
    for key, value in args.jet_pt.items():
        match = re.fullmatch(r"pt(\d+)", key)
        if not match:
            raise ValueError(f"Invalid internal pT key {key!r}")
        pt_items.append((int(match.group(1)), value[0], value[1]))
    poi_items = []
    for wp in args.working_points:
        for _, low, high in sorted(pt_items):
            for flavour in flavours:
                setting = sf_setting_for_parameter(args, flavour, wp)
                if setting.mode in {"float", "gaussian"}:
                    poi_items.append(
                        sf_parameter_name(
                            args, flavour, sf_parameter_wp(args, flavour, wp), low, high
                        )
                    )
    return dedupe_preserve_order(poi_items)


def validate_normfactor_samples(name: str, samples: str) -> None:
    offenders = []
    for token in (item.strip() for item in str(samples).split(",") if item.strip()):
        base = token.split("*", 1)[0].strip()
        if base.startswith("data") or base.startswith("Zll_data"):
            offenders.append(token)
    if offenders:
        raise ValueError(f"NormFactor {name} must not target data: {', '.join(offenders)}")


def normfactor_block(
    name: str,
    samples: str,
    floating: bool,
    nominal: float = 1.0,
    minimum: float = 0.3,
    maximum: float = 2.0,
    tau: Optional[float] = None,
) -> dict:
    validate_normfactor_samples(name, samples)
    if not floating:
        minimum = min(float(minimum), float(nominal))
        maximum = max(float(maximum), float(nominal))
    block = {
        "NormFactor": name,
        "Nominal": 1.0 if floating else nominal,
        "Min": minimum,
        "Max": maximum,
        "Samples": samples,
    }
    if tau is not None:
        block["Tau"] = float(tau)
    elif not floating:
        block["Constant"] = True
    return block


def normalisation_block(
    args, *, name: str, samples: str, setting: ParameterSetting, sample_blocks=None
) -> dict:
    """Render one topology-independent ParameterSetting into TREx state."""
    if setting.mode == "float":
        nominal, floating, tau = 1.0, True, None
    elif setting.mode == "gaussian":
        nominal, floating, tau = 1.0, True, setting.tau
    elif setting.mode == "fixed":
        nominal, floating, tau = setting.fixed_value, False, None
    elif setting.mode == "truth":
        point = (
            normfactor_policy.zll_norm_truth_point(args, name, sample_blocks=sample_blocks)
            if name.startswith(("Norm_Zll_", "Ratio_Zll_"))
            else normfactor_policy.ttbar_norm_truth_point(
                args, name, sample_blocks=sample_blocks
            )
        )
        value = float(point["ratio"])
        if not math.isfinite(value):
            raise RuntimeError(f"Non-finite truth normalisation for {name}: {value}")
        nominal, floating, tau = value, False, None
    else:
        raise ValueError(f"Unsupported normalisation mode {setting.mode!r} for {name}")
    return normfactor_block(
        name, samples, floating, nominal=nominal, tau=tau
    )


def _native_edges(args):
    values = list(args.jet_pt.values())
    return tuple([int(values[0][0]), *(int(value[1]) for value in values)])


def build_blep_norm_factors(args, sample_blocks=None):
    if not args.fit_model.ttbar_sl.enabled:
        return []
    if args.blep_norms is None:
        raise RuntimeError("ttbar fit has no bLep normalisation settings")
    factors = []
    split = region_splits.active_electron_fail_split(args)
    score = region_splits.blep_score_split(args)
    score_categories = region_splits.blep_score_categories(args) if score else ()
    score_mlb_suffixes = (
        tuple(split_bin.key for split_bin in split.bins)
        if score and split and region_splits.blep_score_parent_replaced(args, "100")
        else ()
    )

    # With an active score replacement, a broad ``pass_pcbt*`` NormFactor
    # selector would also match replacement score children. Enumerate the
    # remaining unsplit pass parents explicitly; replaced parents are added
    # below through their exact score-child sample names.
    score_unsplit_pass_parents = (
        tuple(
            str(wp)
            for wp in args.working_points
            if not region_splits.blep_score_parent_replaced(args, str(wp))
        )
        if score
        else None
    )

    for spec in blep_model.factor_specs(args.blep_norms, _native_edges(args)):
        # ``spec.children`` is already the exact fine-pT attachment set used
        # by the existing bLep builder; score children must be added to that
        # same physical factor, not given a category-specific factor.
        samples = samples_for_blep_normfactor_children(
            spec.flavour, spec.children,
            categories=region_splits.active_ttbar_b_enh_partition(args),
            pass_parents=score_unsplit_pass_parents,
            include_fail=not region_splits.electron_parent_replaced(args, "100"),
            include_split=bool(split) and not (
                score and region_splits.blep_score_parent_replaced(args, "100")
            ),
        )
        # Replace exact pass-parent NF tokens with the same physical parent's mLB children.
        tokens = [token.strip() for token in samples.split(",") if token.strip()]
        for pt in spec.children:
            for wp in getattr(args, "tagged_mlb_parents", ()):
                if region_splits.tagged_mlb_active(args, wp, pt):
                    for category_suffix in ([""] if not region_splits.active_ttbar_b_enh_partition(args) else
                                            [f"_{c.token}" for c in region_splits.active_ttbar_b_enh_partition(args)]):
                        base = "light" if spec.flavour == "l" else spec.flavour
                        parent = f"{base}_jets_pass_pcbt{wp}_{pt[0]}_{pt[1]}{category_suffix}"
                        tokens = [token for token in tokens if token != parent]
                        tokens.extend(region_splits.tagged_mlb_sample(spec.flavour, wp, child, pt) + category_suffix
                                      for child in region_splits.ELECTRON_MLB_FOUR_BIN_SCHEME.bins)
        samples = ", ".join(dedupe_preserve_order(tokens))
        if score:
            score_samples = samples_for_blep_score_normfactor_children(
                spec.flavour,
                spec.children,
                tuple(parent for parent in score.parents
                      if region_splits.blep_score_parent_replaced(args, parent)),
                score_categories,
                score_mlb_suffixes,
                region_splits.active_ttbar_b_enh_partition(args),
            )
            if score_samples:
                samples = ", ".join(
                    dedupe_preserve_order(
                        [item.strip() for item in samples.split(",") if item.strip()]
                        + [item.strip() for item in score_samples.split(",") if item.strip()]
                    )
                )
        if score and score.wmax_categories:
            # Resolve only actual replacement children, and retain the unsplit
            # tagged parent in the other WMax cells under this same physical NF.
            tokens = [token.strip() for token in samples.split(",") if token.strip()]
            prefix = "light" if spec.flavour == "l" else spec.flavour
            tokens.extend(f"{prefix}_jets_pass_pcbt{wp}_{pt[0]}_{pt[1]}_{category.token}"
                          for pt in spec.children for wp in score.parents
                          for category in region_splits.active_ttbar_b_enh_partition(args)
                          if category.token not in score.wmax_categories)
            blocks = sample_blocks if sample_blocks is not None else fit_yield_contract.generated_sample_blocks(args)
            samples = ", ".join(block["Sample"] for block in blocks
                                if any(fnmatch.fnmatchcase(block["Sample"], token) for token in tokens))
        factors.append(normalisation_block(
            args, name=spec.name,
            samples=samples,
            setting=spec.setting,
            sample_blocks=sample_blocks,
        ))
    transfer = getattr(args, "blep_wmax_transfer", None)
    if transfer is not None:
        factors.extend(build_blep_transfer_factors(args, sample_blocks=sample_blocks))
    return factors


def build_blep_transfer_factors(args, sample_blocks=None):
    """Render resolved physical odds transfers with the campaign's exact factorisation."""
    factors = []
    for spec in blep_model.transfer_specs(args.blep_wmax_transfer, _native_edges(args)):
        cells = []
        for pt in spec.children:
            groups = blep_model.transfer_sample_groups(args, spec, pt, sample_blocks)
            (a, _), (x, _) = blep_model.transfer_source_points(args, spec, pt, sample_blocks)["nominal"]
            cells.append((pt, groups, a / (a + x)))
        selected = sorted({record["sample_block"] for _, groups, _ in cells for record in groups[0]})
        block = normalisation_block(args, name=spec.name, samples=", ".join(selected),
                                    setting=spec.setting, sample_blocks=sample_blocks)
        if not blep_model.TRANSFER_BOUNDS[0] <= float(block["Nominal"]) <= blep_model.TRANSFER_BOUNDS[1]:
            raise ValueError(f"{spec.name} nominal odds ratio lies outside {blep_model.TRANSFER_BOUNDS}: {block['Nominal']}")
        block["Min"], block["Max"] = blep_model.TRANSFER_BOUNDS
        block["Regions"] = ", ".join(sorted({record["regions"] for _, groups, _ in cells for record in groups[0]}))
        factors.append(block)
        for pt, groups, probability in cells:
            for side, records in zip(("A", "X"), groups):
                factors.append({
                    "NormFactor": f"WAntiMigrationCorr_{side}_{spec.flavour}_{pt[0]}_{pt[1]}",
                    "Nominal": 1.0, "Min": 0.0, "Max": 1000.0,
                    "Expression": blep_model.odds_correction_expression(probability, spec.name),
                    "Samples": ", ".join(sorted(record["sample_block"] for record in records)),
                    "Regions": ", ".join(sorted({record["regions"] for record in records})),
                })
    return factors


def _wprobe_samples(args, attachments, tag_pairs=None):
    values = []
    for pair, leading, subleading in attachments:
        patterns = [
            item.strip()
            for item in samples_for_w_probe_normfactor(pair, leading, subleading).split(",")
            if item.strip()
        ]
        if tag_pairs is not None:
            scoped = []
            for pattern in patterns:
                prefix, separator, suffix = pattern.partition("PCBT*_PCBT*_")
                if not separator:
                    raise RuntimeError(f"Unexpected W-probe sample pattern for local R1c: {pattern}")
                for tag_pair in tag_pairs:
                    first, second = str(tag_pair).split("x", 1)
                    scoped.append(f"{prefix}PCBT{first}_PCBT{second}*_{suffix}")
            patterns = scoped
        values.extend(patterns)
    return ", ".join(dedupe_preserve_order(values))


def build_w_probe_norm_factors(args, sample_blocks=None):
    if not args.fit_model.ttbar_sl.enabled:
        return []
    if args.wprobe_norms is None:
        raise RuntimeError("ttbar fit has no W-probe normalisation model")
    factors = [
        normalisation_block(
            args,
            name=spec.name,
            samples=_wprobe_samples(
                args,
                spec.attachments,
                tag_pairs=(
                    args.wprobe_norms.one_charm_tag_pairs
                    if spec.name == "Ratio_W_1c"
                    else None
                ),
            ),
            setting=spec.setting,
            sample_blocks=sample_blocks,
        )
        for spec in wprobe_model.factor_specs(args.wprobe_norms)
    ]
    if args.wprobe_norms.composition_model == "total_preserving_r1c":
        factors.extend(wprobe_model.build_total_preserving_corrections(args, sample_blocks))
    return factors


def build_ttbar_sl_norm_factors(args, sample_blocks=None):
    return build_w_probe_norm_factors(args, sample_blocks=sample_blocks) + build_blep_norm_factors(
        args, sample_blocks=sample_blocks
    )


def build_zll_ptbin_norm_factors(args, total_yield_ratio=None, sample_blocks=None):
    if not args.fit_model.zll.enabled:
        return []
    if args.zll_norms is None:
        raise RuntimeError("Zll fit has no Zll normalisation model")
    factors = []
    for spec in zll_model.factor_specs(args.zll_norms):
        component = (
            "source"
            if args.zll_norms.composition_model == "total_preserving_heavy_ratios"
            else None
        )
        samples = ", ".join(dedupe_preserve_order(
            samples_for_zll_normfactor(flavour, *child, component=component)
            for flavour, child in spec.attachments
        ))
        factors.append(normalisation_block(
            args, name=spec.name, samples=samples, setting=spec.setting,
            sample_blocks=sample_blocks,
        ))
    if args.zll_norms.composition_model == "total_preserving_heavy_ratios":
        factors.extend(zll_model.build_total_preserving_corrections(
            args, sample_blocks=sample_blocks
        ))
    return factors
