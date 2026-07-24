"""Region block rendering for canonical PCBT config generation."""

from __future__ import annotations

from dataclasses import dataclass
import itertools

from config_tools import region_splits


@dataclass(frozen=True)
class RegionRenderHelpers:
    fill_line: callable
    fill_line_pcbt: callable
    fill_pt_range: callable
    is_asimov: callable
    electron_split_suffixes: callable
    w_probe_pt_pairs_from_args: callable
    muon_65wp_gn2_split_specs: callable
    zll_65wp_gn2_split_specs: callable
    zll_100_mzj_split_specs: callable
    zll_100_gn2_split_specs: callable


def fill_region_block(dict_list, args, helpers: RegionRenderHelpers):
    """Render TREx Region blocks from template dictionaries."""

    jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    zll_enhanced_list = []
    for reg_dic in dict_list:
        if "B_ENHANCED" in reg_dic["Region"]:
            b_enhanced_list.append(reg_dic)
        elif "Zll" in reg_dic["Region"]:
            zll_enhanced_list.append(reg_dic)
        else:
            # PCBT-only: only include the PCBT c/l-enhanced regions.
            if "CL_ENHANCED_2B" in reg_dic["Region"]:
                lc_enhanced_list.append(reg_dic)

    wps = args.working_points["wp"]

    regions_list = []
    for value in jet_pt.values():
        for reg_dic in b_enhanced_list:
            b_reg_dic = b_enhanced_region_filler(args, value, reg_dic, wps, helpers)
            if isinstance(b_reg_dic, list):
                regions_list.extend(b_reg_dic)
            else:
                regions_list.append(b_reg_dic)

    for value in jet_pt.values():
        for reg_dic in zll_enhanced_list:
            zll_reg_dic = zll_enhanced_region_filler(args, value, reg_dic, wps, helpers)
            if isinstance(zll_reg_dic, list):
                regions_list.extend(zll_reg_dic)
            else:
                regions_list.append(zll_reg_dic)

    for pt_perm in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        for reg_dic in lc_enhanced_list:
            cl_reg_dic = cl_enhanced_region_filler(args, jet_pt, pt_perm, reg_dic, wps, helpers)
            if isinstance(cl_reg_dic, list):
                regions_list.extend(cl_reg_dic)
            else:
                regions_list.append(cl_reg_dic)

    regions_list.extend(split_region_blocks(args, helpers))
    return regions_list


def b_enhanced_region_filler(args, pTbin, reg_dic, wps, helpers: RegionRenderHelpers):
    """Render a b-enhanced region template."""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"] = helpers.fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"] = helpers.fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"] = helpers.fill_line(filled_reg["DataType"], args)

    if "FAIL" in filled_reg["Region"]:
        if _replace_electron_fail_with_split_regions(args, filled_reg["Region"]):
            return []
        filled_reg["Region"] = helpers.fill_line_pcbt(filled_reg["Region"], args)
        filled_reg["Label"] = helpers.fill_line_pcbt(filled_reg["Label"], args)
        return filled_reg

    reg_list = []
    for wp in wps:
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = helpers.fill_line_pcbt(
            filled_reg_pcbt["Region"], args, wp
        )
        filled_reg_pcbt["Label"] = helpers.fill_line_pcbt(
            filled_reg_pcbt["Label"], args, wp
        )
        reg_list.append(filled_reg_pcbt)
    return reg_list


def zll_enhanced_region_filler(args, pTbin, reg_dic, wps, helpers: RegionRenderHelpers):
    """Render a Zll-enhanced region template."""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"] = helpers.fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"] = helpers.fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"] = helpers.fill_line(filled_reg["DataType"], args)

    if "FAIL" in filled_reg["Region"]:
        filled_reg["Region"] = helpers.fill_line_pcbt(filled_reg["Region"], args)
        filled_reg["Label"] = helpers.fill_line_pcbt(filled_reg["Label"], args)
        return filled_reg

    reg_list = []
    for wp in wps:
        wp = str(wp)
        if region_splits.parent_zll_region_replaced_by_split(wp, args):
            continue
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = helpers.fill_line_pcbt(
            filled_reg_pcbt["Region"], args, wp
        )
        filled_reg_pcbt["Label"] = helpers.fill_line_pcbt(
            filled_reg_pcbt["Label"], args, wp
        )
        reg_list.append(filled_reg_pcbt)
    return reg_list


def cl_enhanced_region_filler(args, pTbin, pT_perm, reg_dic, wps, helpers: RegionRenderHelpers):
    """Render a c/l-enhanced PCBT region template."""

    ptW1_lo = str(pTbin[pT_perm[1]][0])
    ptW1_hi = str(pTbin[pT_perm[1]][1])
    ptW2_lo = str(pTbin[pT_perm[0]][0])
    ptW2_hi = str(pTbin[pT_perm[0]][1])

    filled_reg = reg_dic.copy()
    filled_reg["Region"] = (
        f"{filled_reg['Region']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )
    filled_reg["Label"] = (
        f"{filled_reg['Label']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )
    filled_reg["DataType"] = helpers.fill_line(filled_reg["DataType"], args)

    reg_list = []
    all_bins = wps.copy()
    all_bins.append("100")

    for wp1, wp2 in itertools.product(all_bins, repeat=2):
        wp1 = str(wp1)
        wp2 = str(wp2)
        if _replace_muon_parent_with_gn2_regions(args, wp1, wp2):
            continue
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = helpers.fill_line_pcbt(
            filled_reg_pcbt["Region"], args, wp1=wp1, wp2=wp2
        )
        filled_reg_pcbt["Label"] = filled_reg_pcbt["Label"].replace(
            "2 b-tagged", f"{wp1}_{wp2}"
        )
        filled_reg_pcbt["Binning"] = cl_enhanced_sv_mass_binning(wp1, wp2)
        filled_reg_pcbt["VariableTitle"] = cl_enhanced_variable_title(wp1, wp2)
        reg_list.append(filled_reg_pcbt)

    return reg_list


def split_region_blocks(args, helpers: RegionRenderHelpers):
    regions = []
    data_type = "ASIMOV" if helpers.is_asimov(args) else "DATA"

    if getattr(args, "has_zll_samples", False):
        for pt in (tuple(v) for v in args.jet_pt.values()):
            for state in helpers.zll_65wp_gn2_split_specs(args):
                regions.append(
                    {
                        "Region": region_splits.trex_zll_region_name("65", state, pt),
                        "Type": "SIGNAL",
                        "Label": f"Zll-enh. PCBT65 {state}, [{pt[0]}-{pt[1]}] GeV",
                        "VariableTitle": "SV Mass [a.u.]",
                        "Binning": "-1000,0,3000,6000",
                        "DataType": data_type,
                    }
                )
            for state in helpers.zll_100_mzj_split_specs(args):
                regions.append(
                    {
                        "Region": region_splits.trex_zll_region_name("100", state, pt),
                        "Type": "SIGNAL",
                        "Label": f"Zll-enh. PCBT100 {state}, [{pt[0]}-{pt[1]}] GeV",
                        "VariableTitle": "SV Mass [a.u.]",
                        "Binning": "-1000,0,3000,6000",
                        "DataType": data_type,
                    }
                )
            for state in helpers.zll_100_gn2_split_specs(args):
                regions.append(
                    {
                        "Region": region_splits.trex_zll_region_name("100", state, pt),
                        "Type": "SIGNAL",
                        "Label": f"Zll-enh. PCBT100 {state}, [{pt[0]}-{pt[1]}] GeV",
                        "VariableTitle": "SV Mass [a.u.]",
                        "Binning": "-1000,0,3000,6000",
                        "DataType": data_type,
                    }
                )

    if getattr(args, "has_ttbar_sl_samples", False):
        for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
            scheme = region_splits.active_electron_fail_split(args)
            split_bins = scheme.bins if scheme else ()
            for split_bin in split_bins:
                suffix = region_splits.electron_fail_split_region_suffix(split_bin)
                regions.append(
                    {
                        "Region": f"B_ENHANCED_SPLIT_PCBT100_{suffix}_{bin_lo}_{bin_hi}",
                        "Type": "SIGNAL",
                        "Label": f"b-enh. PCBT100 {suffix}, [{bin_lo}-{bin_hi}] GeV",
                        "VariableTitle": "SV Mass [a.u.]",
                        "Binning": "-1000,0,2000,6000",
                        "DataType": data_type,
                    }
                )

    seen_muon_regions = set()
    if getattr(args, "has_ttbar_sl_samples", False):
        for w1_wp, w2_wp, gn2_state, _pair in helpers.muon_65wp_gn2_split_specs(args):
            for w1_pt, w2_pt in helpers.w_probe_pt_pairs_from_args(args):
                region_name = (
                    f"CL_ENHANCED_PCBT{w1_wp}_PCBT{w2_wp}_{gn2_state}_"
                    f"{int(w1_pt[0])}_{int(w1_pt[1])}_{int(w2_pt[0])}_{int(w2_pt[1])}"
                )
                if region_name in seen_muon_regions:
                    continue
                seen_muon_regions.add(region_name)
                regions.append(
                    {
                        "Region": region_name,
                        "Type": "SIGNAL",
                        "Label": (
                            f"c/l-enh. PCBT{w1_wp}/PCBT{w2_wp} {gn2_state}, "
                            f"W1 [{int(w1_pt[0])}-{int(w1_pt[1])}] GeV, "
                            f"W2 [{int(w2_pt[0])}-{int(w2_pt[1])}] GeV"
                        ),
                        "VariableTitle": cl_enhanced_variable_title(w1_wp, w2_wp),
                        "Binning": cl_enhanced_sv_mass_binning(w1_wp, w2_wp),
                        "DataType": data_type,
                    }
                )

    return regions


def _replace_electron_fail_with_split_regions(args, region_name: str) -> bool:
    if not region_splits.electron_fail_parent_replaced(args):
        return False
    return bool(region_name.startswith("B_ENHANCED_FAIL"))


def _replace_muon_parent_with_gn2_regions(args, wp1: str, wp2: str) -> bool:
    return region_splits.muon_parent_replaced(args, wp1, wp2)


def cl_enhanced_sv_mass_binning(wp1: str, wp2: str) -> str:
    if str(wp1) == "100" or str(wp2) == "100":
        return "-1000,0,10000,26000"
    return "-1000,26000"


def cl_enhanced_variable_title(wp1: str, wp2: str) -> str:
    """Label one-bin counting regions as yields, not SV-mass shapes."""
    if str(wp1) == "100" or str(wp2) == "100":
        return "mean(SV Mass) [a.u.]"
    return "Event yield"
