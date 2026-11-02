"""Region block rendering for canonical PCBT config generation."""

from __future__ import annotations

import itertools

from config_tools import region_splits
from config_tools import line_filler as rendering


def build_regions(args):
    """Build the maintained topology regions without classifying templates."""
    regions = []
    wps = list(args.working_points)
    data_type = "{data_type}"
    if args.fit_model.ttbar_sl.enabled:
        blep = (
            {
                "Region": "B_ENHANCED_PASS_{Bin_lo}_{Bin_hi}", "Type": "SIGNAL",
                "Label": "b-enh. tagged, [{Bin_lo}-{Bin_hi}] GeV",
                "VariableTitle": "SV Mass [a.u.]", "Binning": "-1000,0,2000,6000",
                "DataType": data_type,
            },
            {
                "Region": "B_ENHANCED_FAIL_{Bin_lo}_{Bin_hi}", "Type": "SIGNAL",
                "Label": "b-enh. anti-tagged, [{Bin_lo}-{Bin_hi}] GeV",
                "VariableTitle": "SV Mass [a.u.]", "LogScale": True,
                "Binning": "-1000,0,2000,6000", "DataType": data_type,
            },
        )
        wprobe = {
            "Region": "CL_ENHANCED_2B", "Type": "SIGNAL",
            "Label": "c/l-enh. 2 b-tagged", "VariableTitle": "mean(SV Mass) [a.u.]",
            "LogScale": True, "Binning": "-1000,26000", "DataType": data_type,
        }
        for pt in args.jet_pt.values():
            for template in blep:
                built = b_enhanced_region_filler(args, pt, template, wps)
                regions.extend(built if isinstance(built, list) else [built])
        for pt_pair in itertools.combinations_with_replacement(args.jet_pt.keys(), 2):
            regions.extend(cl_enhanced_region_filler(args, args.jet_pt, pt_pair, wprobe, wps))

    if args.fit_model.zll.enabled:
        zll = (
            {
                "Region": "Zll_PASS_{Bin_lo}_{Bin_hi}", "Type": "SIGNAL",
                "Label": "Z->ll. tagged, [{Bin_lo}-{Bin_hi}] GeV",
                "VariableTitle": "SV Mass [a.u.]", "Binning": "-1000,0,3000,6000",
                "DataType": data_type,
            },
            {
                "Region": "Zll_FAIL_{Bin_lo}_{Bin_hi}", "Type": "SIGNAL",
                "Label": "Z->ll. anti-tagged, [{Bin_lo}-{Bin_hi}] GeV",
                "VariableTitle": "SV Mass [a.u.]", "Binning": "-1000,0,3000,6000",
                "LogScale": True, "DataType": data_type,
            },
        )
        for pt in args.jet_pt.values():
            for template in zll:
                built = zll_enhanced_region_filler(args, pt, template, wps)
                regions.extend(built if isinstance(built, list) else [built])

    regions.extend(split_region_blocks(args))
    return regions


def b_enhanced_region_filler(args, pTbin, reg_dic, wps):
    """Render a b-enhanced region template."""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"] = rendering.fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"] = rendering.fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"] = rendering.fill_line(filled_reg["DataType"], args)

    if "FAIL" in filled_reg["Region"]:
        if _replace_electron_fail_with_split_regions(args, filled_reg["Region"]):
            return []
        filled_reg["Region"] = rendering.fill_line_PCBT(filled_reg["Region"], args)
        filled_reg["Label"] = rendering.fill_line_PCBT(filled_reg["Label"], args)
        filled_reg["Region"] = region_splits.apply_ttbar_b_enh_selection(
            filled_reg["Region"], args.ttbar_b_enh_sel
        )
        return _partition_b_enhanced_regions(args, filled_reg)

    reg_list = []
    for wp in wps:
        if region_splits.tagged_mlb_active(args, wp, pTbin):
            continue
        if region_splits.blep_score_parent_replaced(args, str(wp)) and not args.blep_score_split.wmax_categories:
            continue
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = rendering.fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp
        )
        filled_reg_pcbt["Label"] = rendering.fill_line_PCBT(
            filled_reg_pcbt["Label"], args, wp
        )
        filled_reg_pcbt["Region"] = region_splits.apply_ttbar_b_enh_selection(
            filled_reg_pcbt["Region"], args.ttbar_b_enh_sel
        )
        reg_list.extend(_partition_b_enhanced_regions(args, filled_reg_pcbt))
    return reg_list


def _partition_b_enhanced_regions(args, region: dict) -> list[dict]:
    categories = region_splits.active_ttbar_b_enh_partition(args)
    if not categories:
        return [region]
    output = []
    for category in categories:
        if not region_splits.blep_partition_keeps_region(args, region["Region"], category):
            continue
        child = region.copy()
        child["Region"] = region_splits.category_logical_region(child["Region"], category)
        child["Label"] = f"{child['Label']} — {category.label}"
        output.append(child)
    return output


def zll_enhanced_region_filler(args, pTbin, reg_dic, wps):
    """Render a Zll-enhanced region template."""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"] = rendering.fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"] = rendering.fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"] = rendering.fill_line(filled_reg["DataType"], args)

    if "FAIL" in filled_reg["Region"]:
        if region_splits.zll_score_parent_replaced(
            args, "FAILWP90", tuple(pTbin)
        ):
            return []
        filled_reg["Region"] = rendering.fill_line_PCBT(filled_reg["Region"], args)
        filled_reg["Label"] = rendering.fill_line_PCBT(filled_reg["Label"], args)
        return filled_reg

    reg_list = []
    for wp in wps:
        wp = str(wp)
        if region_splits.zll_hier3_parent_replaced(args, wp, tuple(pTbin)):
            continue
        if region_splits.zll_score_parent_replaced(args, f"PCBT{wp}", tuple(pTbin)):
            continue
        if region_splits.zll_raw_gn2_parent_replaced(args, wp, tuple(pTbin)):
            continue
        if region_splits.parent_zll_region_replaced_by_split(wp, args):
            continue
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = rendering.fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp
        )
        filled_reg_pcbt["Label"] = rendering.fill_line_PCBT(
            filled_reg_pcbt["Label"], args, wp
        )
        reg_list.append(filled_reg_pcbt)
    return reg_list


def cl_enhanced_region_filler(args, pTbin, pT_perm, reg_dic, wps):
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
    filled_reg["DataType"] = rendering.fill_line(filled_reg["DataType"], args)

    reg_list = []
    all_bins = wps.copy()
    all_bins.append("100")

    for wp1, wp2 in itertools.product(all_bins, repeat=2):
        wp1 = str(wp1)
        wp2 = str(wp2)
        if (_replace_muon_parent_with_gn2_regions(args, wp1, wp2)
                or region_splits.wprobe_score_parent_replaced(args, wp1, wp2)):
            continue
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = rendering.fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp1=wp1, wp2=wp2
        )
        filled_reg_pcbt["Label"] = filled_reg_pcbt["Label"].replace(
            "2 b-tagged", f"{wp1}_{wp2}"
        )
        filled_reg_pcbt["Binning"] = cl_enhanced_sv_mass_binning(wp1, wp2)
        filled_reg_pcbt["VariableTitle"] = cl_enhanced_variable_title(wp1, wp2)
        reg_list.append(filled_reg_pcbt)

    return reg_list


def split_region_blocks(args):
    regions = []
    if getattr(args, "fit_target", "data") == "asimov":
        data_type = "ASIMOV"
    else:
        data_type = "DATA"

    if args.fit_model.zll.enabled:
        score = args.zll_score_split
        if score:
            pts = score.pt_bins or tuple(tuple(v) for v in args.jet_pt.values())
            for parent in score.parents:
                for pt in pts:
                    for category in region_splits.zll_score_categories(args):
                        regions.append({
                            "Region": region_splits.zll_score_region_name(parent, category, pt),
                            "Type": "SIGNAL",
                            "Label": f"Zll {parent} {category}, [{pt[0]}-{pt[1]}] GeV",
                            "VariableTitle": "SV Mass [a.u.]",
                            "Binning": "-1000,0,3000,6000",
                            "DataType": data_type,
                        })
        raw = region_splits.zll_raw_gn2_split(args)
        if raw:
            pts = raw.pt_bins or tuple(tuple(v) for v in args.jet_pt.values())
            for pt in pts:
                for category in region_splits.zll_raw_gn2_categories(args):
                    regions.append({
                        "Region": region_splits.zll_raw_gn2_trex_region_name(category, pt),
                        "Type": "SIGNAL",
                        "Label": f"Zll PCBT65 raw GN2 {category}, [{pt[0]}-{pt[1]}] GeV",
                        "VariableTitle": "SV Mass [a.u.]",
                        "Binning": "-1000,0,3000,6000",
                        "DataType": data_type,
                    })
        hier3 = region_splits.zll_hier3_split(args)
        if hier3:
            pts = hier3.pt_bins or tuple(tuple(v) for v in args.jet_pt.values())
            for pt in pts:
                for category in region_splits.zll_hier3_categories(args):
                    regions.append({
                        "Region": region_splits.zll_hier3_trex_region_name(category, pt),
                        "Type": "SIGNAL",
                        "Label": f"Zll PCBT65 HIER3 {category}, [{pt[0]}-{pt[1]}] GeV",
                        "VariableTitle": "SV Mass [a.u.]",
                        "Binning": "-1000,0,3000,6000",
                        "DataType": data_type,
                    })
    if args.fit_model.ttbar_sl.enabled:
        score_split = getattr(
            args, "wprobe_score_split", getattr(args, "wprobe_d1c_split", None)
        )
        if score_split:
            for w1_wp, w2_wp in region_splits.wprobe_score_pairs(args):
                for w1_pt, w2_pt in rendering._w_probe_pt_pairs_from_args(args):
                    for category in region_splits.wprobe_score_categories(args):
                        regions.append({
                            "Region": region_splits.trex_wprobe_score_region_name(
                                w1_wp, w2_wp, category, w1_pt, w2_pt
                            ),
                            "Type": "SIGNAL",
                            "Label": (
                                f"c/l-enh. PCBT{w1_wp}/PCBT{w2_wp} {category}, "
                                f"W1 [{int(w1_pt[0])}-{int(w1_pt[1])}] GeV, "
                                f"W2 [{int(w2_pt[0])}-{int(w2_pt[1])}] GeV"
                            ),
                            "VariableTitle": cl_enhanced_variable_title(w1_wp, w2_wp),
                            "Binning": cl_enhanced_sv_mass_binning(w1_wp, w2_wp),
                            "DataType": data_type,
                        })
        blep_score = region_splits.blep_score_split(args)
        for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
            scheme = region_splits.active_electron_fail_split(args)
            if not (
                blep_score and region_splits.blep_score_parent_replaced(args, "100")
            ):
                split_bins = scheme.bins if scheme else ()
                for split_bin in split_bins:
                    suffix = region_splits.electron_fail_split_region_suffix(split_bin)
                    region_name = region_splits.apply_ttbar_b_enh_selection(
                        f"B_ENHANCED_SPLIT_PCBT100_{suffix}_{bin_lo}_{bin_hi}",
                        args.ttbar_b_enh_sel,
                    )
                    record = {
                            "Region": region_name,
                            "Type": "SIGNAL",
                            "Label": f"b-enh. PCBT100 {suffix}, [{bin_lo}-{bin_hi}] GeV",
                            "VariableTitle": "SV Mass [a.u.]",
                            "Binning": "-1000,0,2000,6000",
                            "DataType": data_type,
                    }
                    regions.extend(_partition_b_enhanced_regions(args, record))

            if not blep_score:
                continue
            for wp in blep_score.parents:
                for category in region_splits.blep_score_categories(args):
                    for mlb_bin in region_splits.blep_score_mlb_bins(args, wp):
                        mlb_suffix = None if mlb_bin is None else mlb_bin.key
                        region_name = region_splits.blep_score_trex_region_name(
                            args, wp, category, (bin_lo, bin_hi), mlb_suffix
                        )
                        mlb_label = "" if mlb_bin is None else f" {mlb_bin.label}"
                        regions.extend(_partition_b_enhanced_regions(args, {
                            "Region": region_name,
                            "Type": "SIGNAL",
                            "Label": (
                                f"b-enh. PCBT{wp} CvsB {category}{mlb_label}, "
                                f"[{bin_lo}-{bin_hi}] GeV"
                            ),
                            "VariableTitle": "SV Mass [a.u.]",
                            "Binning": "-1000,0,2000,6000",
                            "DataType": data_type,
                        }))

    if args.fit_model.ttbar_sl.enabled:
        for pt in getattr(args, "tagged_mlb_pt_bins", ()):
            for wp in args.tagged_mlb_parents:
                for split_bin in region_splits.ELECTRON_MLB_FOUR_BIN_SCHEME.bins:
                    regions.extend(_partition_b_enhanced_regions(args, {
                        "Region": region_splits.tagged_mlb_region(wp, split_bin, pt),
                        "Type": "SIGNAL", "Label": f"b-enh. PCBT{wp} {split_bin.label}, [{pt[0]}-{pt[1]}] GeV",
                        "VariableTitle": "SV Mass [a.u.]", "Binning": "-1000,0,2000,6000", "DataType": data_type,
                    }))

    seen_muon_regions = set()
    if args.fit_model.ttbar_sl.enabled:
        for w1_wp, w2_wp, gn2_state, _pair in rendering.muon_65wp_gn2_split_specs(args):
            for w1_pt, w2_pt in rendering._w_probe_pt_pairs_from_args(args):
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
    if not (
        region_splits.electron_fail_parent_replaced(args)
        or region_splits.blep_score_parent_replaced(args, "100")
    ):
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
