"""NormFactor block rendering for canonical PCBT config generation."""

from __future__ import annotations

from messages import fail
from config_tools import region_splits, sf_samples
from config_tools import line_filler as rendering


_SF_SAMPLE_BASES = {
    "b": ("b_jets_pass", "Zll_b_jets_pass"),
    "c": ("c_jets_pass", "Zll_c_jets_pass"),
    "l": ("light_jets_pass", "Zll_light_jets_pass"),
}
_ANTISF_SAMPLE_BASES = {
    "b": ("b_jets_fail", "Zll_b_jets_fail"),
    "c": ("c_jets_fail", "Zll_c_jets_fail"),
    "l": ("light_jets_fail", "Zll_light_jets_fail"),
}


def build_norm_factors(args, sample_blocks=None):
    """Build SF, AntiSF and topology normalisations from resolved Samples.

    W-probe tagging attachments are derived from the actual generated sample
    blocks so ordered pair, WP and pT identities remain physical when parent
    samples are replaced by score/raw-GN2 children.
    """
    sf_templates = []
    antisf_templates = []
    squared_sf_templates = []
    squared_antisf_templates = []
    zll_only = args.calibration_profile == "zll"
    combined = args.calibration_profile == "combined"
    for flavour in ("b", "c", "l"):
        symbol = f"SF{flavour}"
        if zll_only:
            sample_flavour = "light" if flavour == "l" else flavour
            components = (
                ("source", "background")
                if args.zll_norms.composition_model == "total_preserving_heavy_ratios"
                else (None,)
            )
            sf_samples = [
                f"Zll_{component + '_' if component else ''}{sample_flavour}_jets_pass"
                for component in components
            ]
            antisf_samples = [
                f"Zll_{component + '_' if component else ''}{sample_flavour}_jets_fail"
                for component in components
            ]
        else:
            sf_samples = [
                item for item in _SF_SAMPLE_BASES[flavour]
                if combined or not item.startswith("Zll_")
            ]
            sf_samples = [item for item in sf_samples if not item.startswith("clenh_")]
            antisf_samples = [
                item for item in _ANTISF_SAMPLE_BASES[flavour]
                if combined or not item.startswith("Zll_")
            ]
            antisf_samples = [item for item in antisf_samples if not item.startswith("clenh_")]
        sf_templates.append({
            "NormFactor": symbol, "Nominal": 1,
            "Min": 0.5 if zll_only else 0.1,
            "Max": 5.0 if zll_only else 3.0,
            "Samples": sf_samples,
        })
        antisf_templates.append({
            "NormFactor": f"AntiSF{flavour}", "Nominal": 1,
            "Min": 0.5 if zll_only else 0.1,
            "Max": 5.0 if zll_only else 3.0,
            "Samples": antisf_samples,
        })
        if not zll_only:
            squared_sf_templates.append({
                "NormFactor": f"SquaredSF{flavour}", "Nominal": 1,
                "Min": 0.01, "Max": 9.0,
                "Expression": f"{symbol}*{symbol}: {symbol}[1,0.1,3.0]",
                "Samples": [f"clenh_2B_{flavour}{flavour}"],
            })
            squared_antisf_templates.append({
                "NormFactor": f"SquaredAntiSF{flavour}", "Nominal": 1,
                "Min": 0.01, "Max": 9.0,
                "Samples": [f"clenh_0B_{flavour}{flavour}"],
            })

    factors = []
    wps = args.working_points
    wprobe_normal = {}
    wprobe_squared = {}
    if not zll_only:
        if sample_blocks is None:
            raise RuntimeError("W-probe NormFactors require explicit generated sample blocks")
        wprobe_normal, wprobe_squared = _resolve_wprobe_tagging_attachments(
            args, sample_blocks
        )
    factors.extend(_render_sf_blocks(
        sf_templates, args, wps, wprobe_normal, sample_blocks
    ))
    factors.extend(_render_antisf_blocks(
        antisf_templates, args, wps, wprobe_normal, sample_blocks
    ))
    if not zll_only:
        factors.extend(_render_wprobe_squared_blocks(
            args, wps, wprobe_squared, sample_blocks
        ))
    factors.extend(rendering._build_ttbar_sl_norm_factors(
        args, sample_blocks=sample_blocks
    ))
    if rendering._has_zll_normfactor_samples(args):
        blocks = rendering._build_zll_ptbin_norm_factors(
            args,
            lambda flav, lo, hi: rendering._per_flavor_total_yield_ratio(
                args, flav, lo, hi, sample_blocks=sample_blocks
            ),
            sample_blocks=sample_blocks,
        )
        rendering._append_logged_zll_norms(factors, blocks, "per-flavor pT-bin")
    if getattr(args, "d1c_migration", None) is not None:
        from config_tools.d1c_migration import build_factors
        factors.extend(build_factors(args, sample_blocks=sample_blocks))
    from .blep_model import attach_shared_background_factors
    return attach_shared_background_factors(factors, sample_blocks or [])


def _render_sf_blocks(templates, args, wps, wprobe_samples=None, sample_blocks=None):
    wprobe_samples = wprobe_samples or {}
    out = []
    for value in args.jet_pt.values():
        bin_lo, bin_hi = value[0], value[1]
        for template in templates:
            base_block = template.copy()
            jet_flavour = base_block["NormFactor"].partition("SF")[2]
            created_blocks_by_name = {}
            for wp in wps:
                block = base_block.copy()
                wp_param = rendering._pcbt_wp_for_sf_param(args, jet_flavour, wp)
                from selection_catalogue import sf_parameter_name
                normfactor_name = sf_parameter_name(jet_flavour, wp_param, bin_lo, bin_hi)
                samples = sf_samples.pt_binned_samples_list(
                    args,
                    "SF",
                    args.jet_pt,
                    block["Samples"],
                    jet_flavour,
                    bin_lo,
                    bin_hi,
                    wp,
                )
                factor_key = f"SF:{jet_flavour}:{wp}:{int(bin_lo)}:{int(bin_hi)}"
                if factor_key in wprobe_samples:
                    samples = rendering._merge_samples_value(
                        samples, ", ".join(wprobe_samples[factor_key])
                    )
                if normfactor_name in created_blocks_by_name:
                    existing_block = created_blocks_by_name[normfactor_name]
                    existing_block["Samples"] = rendering._merge_samples_value(
                        existing_block.get("Samples"), samples
                    )
                    continue

                block["NormFactor"] = normfactor_name
                block["Samples"] = samples
                block.update(rendering.sf_parameter_update(
                    args, jet_flavour, wp, bin_lo, bin_hi,
                    sample_blocks=sample_blocks,
                ))
                out.append(block)
                created_blocks_by_name[normfactor_name] = block
    return out


def _render_antisf_blocks(
    templates, args, wps, wprobe_samples=None, sample_blocks=None
):
    from functools import partial
    from config_tools.effmc_utils import response_population_yields

    wprobe_samples = wprobe_samples or {}
    out = []
    for value in args.jet_pt.values():
        bin_lo, bin_hi = value[0], value[1]
        for template in templates:
            flavour = template["NormFactor"].partition("AntiSF")[2]
            expanded = sf_samples.pt_binned_samples_list(
                args, "AntiSF", args.jet_pt, template["Samples"],
                flavour, bin_lo, bin_hi,
            )
            names = [name.strip() for name in expanded.split(",") if name.strip()]
            populations = {
                "blep": [name for name in names if name.startswith(("b_jets_", "c_jets_", "light_jets_"))],
                "zll": [name for name in names if name.startswith("Zll_")],
            }
            for role in ("w1", "w2"):
                key = f"AntiSF_{role}:{flavour}:100:{int(bin_lo)}:{int(bin_hi)}"
                populations[role] = wprobe_samples.get(key, [])
            for population, samples in populations.items():
                if not samples:
                    continue
                block = template.copy()
                block["NormFactor"] = f"AntiSF{flavour}_{population}_{bin_lo}_{bin_hi}"
                block["Samples"] = ", ".join(samples)
                block["Expression"] = rendering.get_antiSF_pcbt(
                    args, wps, flavour, bin_lo, bin_hi,
                    yield_reader=partial(response_population_yields, population=population),
                    sample_blocks=sample_blocks,
                )
                if _all_sf_terms_constant(args, flavour, wps, bin_lo, bin_hi):
                    block.pop("Nominal", None)
                    block["Constant"] = "TRUE"
                else:
                    block.pop("Constant", None)
                out.append(block)
    return out


def _resolve_wprobe_tagging_attachments(args, sample_blocks):
    """Partition W samples into ordinary and squared physical factors."""
    normal = {}
    squared = {}
    resolved_count = 0
    for block in sample_blocks:
        if str(block.get("Type", "")).upper() == "DATA":
            continue
        sample_name = str(block.get("Sample", ""))
        identity = sf_samples.resolve_wprobe_tagging_identity(args, sample_name)
        if identity is None:
            continue
        resolved_count += 1
        keys = sf_samples.wprobe_tagging_factor_keys(args, identity)
        if len(keys) != 2:
            raise RuntimeError(f"W-probe sample did not resolve to two probes: {sample_name}")
        if keys[0] == keys[1]:
            squared.setdefault(keys[0], []).append(sample_name)
            continue
        for key in dict.fromkeys(keys):
            normal.setdefault(key, []).append(sample_name)

    if not resolved_count:
        raise RuntimeError("No generated W-probe MC Sample blocks could be resolved")
    for mapping in (normal, squared):
        for key, values in mapping.items():
            mapping[key] = rendering._dedupe_preserve_order(values)
    return normal, squared


def _render_wprobe_squared_blocks(args, wps, squared_samples, sample_blocks):
    out = []
    for key, samples in squared_samples.items():
        kind, flavour, wp, (bin_lo, bin_hi) = sf_samples.wprobe_factor_parts(key)
        if kind == "SF":
            wp_param = rendering._pcbt_wp_for_sf_param(args, flavour, wp)
            base_name = f"SF{flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}"
            block = {
                "NormFactor": f"SquaredSF{flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}",
                "Nominal": 1,
                "Min": 0.01,
                "Max": 9.0,
                "Expression": f"{base_name}*{base_name}: {base_name}[1,0.1,3.0]",
                "Samples": ", ".join(samples),
            }
        else:
            block = {
                "NormFactor": f"SquaredAntiSF{flavour}_{bin_lo}_{bin_hi}",
                "Nominal": 1,
                "Min": 0.01,
                "Max": 9.0,
                "Samples": ", ".join(samples),
                "Expression": rendering.get_antiSF_pcbt(
                    args, wps, flavour, bin_lo, bin_hi, option=2,
                    sample_blocks=sample_blocks,
                ),
            }
            if _all_sf_terms_constant(args, flavour, wps, bin_lo, bin_hi):
                block.pop("Nominal", None)
                block["Constant"] = "TRUE"
        out.append(block)
    return out


def _render_squared_sf_blocks(templates, args, wps):
    out = []
    for value in args.jet_pt.values():
        bin_lo, bin_hi = value[0], value[1]
        for template in templates:
            base_block = template.copy()
            jet_flavour = base_block["NormFactor"].partition("SquaredSF")[2]
            created_blocks_by_name = {}
            for wp in wps:
                block = base_block.copy()
                wp_param = rendering._pcbt_wp_for_sf_param(args, jet_flavour, wp)
                from selection_catalogue import sf_parameter_name
                normfactor_name = sf_parameter_name(jet_flavour, wp_param, bin_lo, bin_hi)
                block["Samples"] = f"{block['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
                block["Samples"] = rendering.fill_line_PCBT(block["Samples"], args, wp1=wp, wp2=wp)
                if normfactor_name in created_blocks_by_name:
                    existing_block = created_blocks_by_name[normfactor_name]
                    existing_block["Samples"] = rendering._merge_samples_value(
                        existing_block.get("Samples"), block["Samples"]
                    )
                    continue

                block["NormFactor"] = normfactor_name
                block["Expression"] = rendering.fill_line(block["Expression"], args, wp, bin_lo, bin_hi)
                block["Expression"] = block["Expression"].replace("SFb", f"SFb_pcbt{wp}_{bin_lo}_{bin_hi}")
                block["Expression"] = block["Expression"].replace("SFc", f"SFc_pcbt{wp}_{bin_lo}_{bin_hi}")
                block["Expression"] = block["Expression"].replace(
                    "SFl",
                    f"SFl_pcbt{rendering._pcbt_wp_for_sf_param(args, 'l', wp)}_{bin_lo}_{bin_hi}",
                )
                out.append(block)
                created_blocks_by_name[normfactor_name] = block
    return out


def _render_squared_antisf_blocks(templates, args, wps):
    out = []
    for value in args.jet_pt.values():
        bin_lo, bin_hi = value[0], value[1]
        for template in templates:
            block = template.copy()
            jet_flavour = block["NormFactor"].partition("SquaredAntiSF")[2]
            block["NormFactor"] = f"{block['NormFactor']}_{bin_lo}_{bin_hi}"
            block["Samples"] = f"{block['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
            block["Samples"] = rendering.fill_line_PCBT(block["Samples"], args, wp1="100", wp2="100")
            if region_splits.wprobe_score_parent_replaced(args, "100", "100"):
                pt = (int(bin_lo), int(bin_hi))
                pair = f"{jet_flavour}{jet_flavour}"
                block["Samples"] = ", ".join(
                    region_splits.compact_wprobe_score_sample_name(
                        "100", "100", category, pair, pt, pt
                    )
                    for category in region_splits.wprobe_score_categories(args)
                )
            block["Expression"] = rendering.get_antiSF_pcbt(
                args, wps, jet_flavour, bin_lo, bin_hi, option=2
            )
            if _all_sf_terms_constant(args, jet_flavour, wps, bin_lo, bin_hi):
                block.pop("Nominal", None)
                block["Constant"] = "TRUE"
            else:
                block.pop("Constant", None)
            out.append(block)
    return out


def _all_sf_terms_constant(args, flavour, wps, bin_lo, bin_hi):
    constant_sources = {"cdi", "constant", "one"}
    return all(
        rendering._sf_reference_source(args, flavour, wp, bin_lo, bin_hi) in constant_sources
        for wp in wps
    )
