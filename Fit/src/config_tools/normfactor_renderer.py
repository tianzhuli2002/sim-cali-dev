"""NormFactor block rendering for canonical PCBT config generation."""

from __future__ import annotations

from messages import fail
from config_tools import region_splits, sf_samples
from config_tools import line_filler as rendering


_SF_SAMPLE_BASES = {
    "b": (
        "b_jets_pass", "Zll_b_jets_pass", "clenh_2B_lb", "clenh_2B_bl",
        "clenh_2B_cb", "clenh_2B_bc", "clenh_1B_bxb", "clenh_1B_bxc",
        "clenh_1B_bbx", "clenh_1B_cbx", "clenh_1B_bxl", "clenh_1B_lbx",
        "clenh_2B_bb",
    ),
    "c": (
        "c_jets_pass", "Zll_c_jets_pass", "clenh_2B_lc", "clenh_2B_cl",
        "clenh_2B_bc", "clenh_2B_cb", "clenh_1B_cxb", "clenh_1B_cxc",
        "clenh_1B_bcx", "clenh_1B_ccx", "clenh_1B_cxl", "clenh_1B_lcx",
        "clenh_2B_cc",
    ),
    "l": (
        "light_jets_pass", "Zll_light_jets_pass", "clenh_2B_lb", "clenh_2B_bl",
        "clenh_2B_lc", "clenh_2B_cl", "clenh_1B_lxb", "clenh_1B_lxc",
        "clenh_1B_blx", "clenh_1B_clx", "clenh_1B_lxl", "clenh_1B_llx",
        "clenh_2B_ll",
    ),
}
_ANTISF_SAMPLE_BASES = {
    "b": (
        "b_jets_fail", "Zll_b_jets_fail", "clenh_1B_bxb", "clenh_1B_bcx",
        "clenh_1B_bbx", "clenh_1B_cxb", "clenh_1B_blx", "clenh_1B_lxb",
        "clenh_0B_bb",
    ),
    "c": (
        "c_jets_fail", "Zll_c_jets_fail", "clenh_1B_cbx", "clenh_1B_cxc",
        "clenh_1B_bxc", "clenh_1B_ccx", "clenh_1B_clx", "clenh_1B_lxc",
        "clenh_0B_cc",
    ),
    "l": (
        "light_jets_fail", "Zll_light_jets_fail", "clenh_1B_lbx", "clenh_1B_lcx",
        "clenh_1B_bxl", "clenh_1B_cxl", "clenh_1B_lxl", "clenh_1B_llx",
        "clenh_0B_ll",
    ),
}


def build_norm_factors(args):
    """Build SF, AntiSF and topology normalisations from explicit physics bases."""
    sf_templates = []
    antisf_templates = []
    squared_sf_templates = []
    squared_antisf_templates = []
    zll_only = args.calibration_profile == "zll"
    combined = args.calibration_profile == "combined"
    for flavour in ("b", "c", "l"):
        symbol = f"SF{flavour}"
        if zll_only:
            sf_samples = [
                f"Zll_{'light' if flavour == 'l' else flavour}_jets_pass"
            ]
            antisf_samples = [
                f"Zll_{'light' if flavour == 'l' else flavour}_jets_fail"
            ]
        else:
            sf_samples = [
                item for item in _SF_SAMPLE_BASES[flavour]
                if combined or not item.startswith("Zll_")
            ]
            antisf_samples = [
                item for item in _ANTISF_SAMPLE_BASES[flavour]
                if combined or not item.startswith("Zll_")
            ]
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
    factors.extend(_render_sf_blocks(sf_templates, args, wps))
    factors.extend(_render_antisf_blocks(antisf_templates, args, wps))
    factors.extend(_render_squared_sf_blocks(squared_sf_templates, args, wps))
    factors.extend(_render_squared_antisf_blocks(squared_antisf_templates, args, wps))
    factors.extend(rendering._build_ttbar_sl_norm_factors(args))
    if rendering._has_zll_normfactor_samples(args):
        blocks = rendering._build_zll_ptbin_norm_factors(
            args,
            lambda flav, lo, hi: rendering._per_flavor_total_yield_ratio(
                args, flav, lo, hi
            ),
        )
        rendering._append_logged_zll_norms(factors, blocks, "per-flavor pT-bin")
    from config_tools.d1c_migration import build_factors
    factors.extend(build_factors(args))
    return factors


def _render_sf_blocks(templates, args, wps):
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
                normfactor_name = f"{block['NormFactor']}_pcbt{wp_param}_{bin_lo}_{bin_hi}"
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
                if normfactor_name in created_blocks_by_name:
                    existing_block = created_blocks_by_name[normfactor_name]
                    existing_block["Samples"] = rendering._merge_samples_value(
                        existing_block.get("Samples"), samples
                    )
                    continue

                block["NormFactor"] = normfactor_name
                block["Samples"] = samples
                block.update(rendering.sf_parameter_update(args, jet_flavour, wp, bin_lo, bin_hi))
                out.append(block)
                created_blocks_by_name[normfactor_name] = block
    return out


def _render_antisf_blocks(templates, args, wps):
    out = []
    for value in args.jet_pt.values():
        bin_lo, bin_hi = value[0], value[1]
        for template in templates:
            block = template.copy()
            jet_flavour = block["NormFactor"].partition("AntiSF")[2]
            block["NormFactor"] = f"{block['NormFactor']}_{bin_lo}_{bin_hi}"
            block["Samples"] = sf_samples.pt_binned_samples_list(
                args,
                "AntiSF",
                args.jet_pt,
                block["Samples"],
                jet_flavour,
                bin_lo,
                bin_hi,
            )
            block["Expression"] = rendering.get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi)
            if _all_sf_terms_constant(args, jet_flavour, wps, bin_lo, bin_hi):
                block.pop("Nominal", None)
                block["Constant"] = "TRUE"
            else:
                block.pop("Constant", None)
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
                normfactor_name = f"{block['NormFactor']}_pcbt{wp_param}_{bin_lo}_{bin_hi}"
                block["Samples"] = f"{block['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
                block["Samples"] = rendering.fill_line_PCBT(block["Samples"], args, wp1=wp, wp2=wp)
                if region_splits.wprobe_score_parent_replaced(args, str(wp), str(wp)):
                    pt = (int(bin_lo), int(bin_hi))
                    pair = f"{jet_flavour}{jet_flavour}"
                    block["Samples"] = ", ".join(
                        region_splits.compact_wprobe_score_sample_name(
                            str(wp), str(wp), category, pair, pt, pt
                        )
                        for category in region_splits.wprobe_score_categories(args)
                    )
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
