"""NormFactor block rendering for canonical PCBT config generation."""

from __future__ import annotations

from messages import fail
from config_tools import region_splits
from config_tools import line_filler as rendering


def fill_normfactor_block(dict_list, args):
    """Render all TREx NormFactor blocks for the PCBT workflow."""

    sf_templates = []
    squared_sf_templates = []
    antisf_templates = []
    squared_antisf_templates = []
    for norm_dic in dict_list:
        name = norm_dic["NormFactor"]
        if name.startswith("SF"):
            sf_templates.append(norm_dic)
        elif name.startswith("SquaredSF"):
            squared_sf_templates.append(norm_dic)
        elif name.startswith("SquaredAntiSF"):
            squared_antisf_templates.append(norm_dic)
        elif name.startswith("Anti"):
            antisf_templates.append(norm_dic)
        else:
            fail(f"NormFactor named {name} format not allowed")

    wps = args.working_points
    normfa_list = []
    normfa_list.extend(_render_sf_blocks(sf_templates, args, wps))
    normfa_list.extend(_render_antisf_blocks(antisf_templates, args, wps))
    normfa_list.extend(_render_squared_sf_blocks(squared_sf_templates, args, wps))
    normfa_list.extend(_render_squared_antisf_blocks(squared_antisf_templates, args, wps))

    normfa_list.extend(rendering._build_ttbar_sl_norm_factors(args))

    if rendering._has_zll_normfactor_samples(args):
        norm_blocks = rendering._build_zll_ptbin_norm_factors(
            args,
            lambda flav, lo, hi: rendering._per_flavor_total_yield_ratio(args, flav, lo, hi),
        )
        rendering._append_logged_zll_norms(normfa_list, norm_blocks, "per-flavor pT-bin")
    return normfa_list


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
                samples = rendering.pt_binned_samples_list(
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
            block["Samples"] = rendering.pt_binned_samples_list(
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
            if region_splits.wprobe_d1c_parent_replaced(args, "100", "100"):
                pt = (int(bin_lo), int(bin_hi))
                block["Samples"] = ", ".join(
                    region_splits.compact_wprobe_d1c_sample_name(
                        "100", "100", category, "ll", pt, pt
                    )
                    for category in region_splits.wprobe_d1c_categories(args)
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
