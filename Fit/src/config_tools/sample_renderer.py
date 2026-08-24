"""Sample block rendering for canonical PCBT config generation."""
from __future__ import annotations

import itertools
import re

from config_tools import region_splits
from config_tools import line_filler as rendering


def fill_sample_block(dict_list, args, wp="90"):
    """Render TREx Sample blocks from template dictionaries."""

    jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    zll_enhanced_list = []
    for samp_dic in dict_list:
        sample_name = samp_dic["Sample"]

        if "clenh_" in sample_name:
            # PCBT-only: only include 2B PCBT c/l-enhanced samples.
            if "clenh_2B_" in sample_name:
                lc_enhanced_list.append(samp_dic)
        elif _is_zll_sample_template(sample_name):
            zll_enhanced_list.append(samp_dic)
        else:
            b_enhanced_list.append(samp_dic)

    samples_list = []
    for value in jet_pt.values():
        for samp_dic in b_enhanced_list:
            b_samp_dic = b_enhanced_sample_filler(args, value, samp_dic, wp)
            if isinstance(b_samp_dic, list):
                samples_list.extend(b_samp_dic)
            else:
                samples_list.append(b_samp_dic)

    for value in jet_pt.values():
        for samp_dic in zll_enhanced_list:
            zll_samp_dic = zll_enhanced_sample_filler(args, value, samp_dic, wp)
            if isinstance(zll_samp_dic, list):
                samples_list.extend(zll_samp_dic)
            else:
                samples_list.append(zll_samp_dic)

    for pt_perm in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        for samp_dic in lc_enhanced_list:
            cl_samp_dic = cl_enhanced_sample_filler(args, jet_pt, pt_perm, samp_dic, wp)
            if isinstance(cl_samp_dic, list):
                samples_list.extend(cl_samp_dic)
            else:
                samples_list.append(cl_samp_dic)

    samples_list.extend(split_sample_blocks(args))
    return samples_list


def b_enhanced_sample_filler(args, pTbin, samp_dic, wp):
    """Render a b-enhanced or Zll-enhanced sample template."""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]

    wps = list(args.working_points)

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = rendering.fill_pt_range(samp_dic["Sample"], bin_lo, bin_hi)
    filled_samp["Title"] = rendering.fill_pt_range(samp_dic["Title"], bin_lo, bin_hi)
    filled_samp["Regions"] = rendering.fill_pt_range(samp_dic["Regions"], bin_lo, bin_hi)
    filled_samp["HistoNames"] = rendering.fill_pt_range(samp_dic["HistoNames"], bin_lo, bin_hi)

    if "fail" in filled_samp["Sample"]:
        if region_splits.zll_score_parent_replaced(args, "FAILWP90", tuple(pTbin)):
            return []
        if _replace_electron_fail_with_split_templates(args, filled_samp["Sample"]):
            return []
        fail_wp = rendering.get_fail_region_wp()
        filled_samp["Regions"] = rendering.fill_line_PCBT(filled_samp["Regions"], args)
        histo_name = rendering.fill_line(filled_samp["HistoNames"], args, fail_wp)
        histo_name = rendering._fail_histoname_to_untagged_pass(histo_name)
        filled_samp["HistoNames"] = rendering.fill_line_PCBT(histo_name, args, fail_wp)
        filled_samp["HistoFiles"] = rendering.fill_line(samp_dic["HistoFiles"], args, fail_wp)
        _apply_b_enhanced_selection(filled_samp, args)
        return _partition_b_enhanced_samples(args, filled_samp)

    samp_list = []
    for wpi in wps:
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = filled_samp_pcbt["Sample"].replace("pass", f"pass_pcbt{wpi}")
        filled_samp_pcbt["Regions"] = rendering.fill_line_PCBT(filled_samp_pcbt["Regions"], args, wpi)
        filled_samp_pcbt["HistoNames"] = rendering.fill_line(filled_samp_pcbt["HistoNames"], args, wpi)
        filled_samp_pcbt["HistoNames"] = rendering.fill_line_PCBT(filled_samp_pcbt["HistoNames"], args)
        filled_samp_pcbt["HistoFiles"] = rendering.fill_line(samp_dic["HistoFiles"], args, wpi)
        _apply_b_enhanced_selection(filled_samp_pcbt, args)
        samp_list.extend(_partition_b_enhanced_samples(args, filled_samp_pcbt))
    return samp_list


def _partition_b_enhanced_samples(args, sample: dict) -> list[dict]:
    categories = region_splits.active_ttbar_b_enh_partition(args)
    if not categories:
        return [sample]
    output = []
    for category in categories:
        child = sample.copy()
        child["Sample"] = f"{child['Sample']}_{category.token}"
        child["Regions"] = region_splits.category_logical_region(child["Regions"], category)
        child["HistoNames"] = region_splits.category_root_region(child["HistoNames"], category)
        child["Title"] = f"{child.get('Title', child['Sample'])} — {category.label}"
        output.append(child)
    return output


def zll_enhanced_sample_filler(args, pTbin, samp_dic, wp):
    """Render a Zll-enhanced sample template."""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]

    wps = list(args.working_points)

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = rendering.fill_pt_range(samp_dic["Sample"], bin_lo, bin_hi)
    filled_samp["Title"] = rendering.fill_pt_range(samp_dic["Title"], bin_lo, bin_hi)
    filled_samp["Regions"] = rendering.fill_pt_range(samp_dic["Regions"], bin_lo, bin_hi)
    filled_samp["HistoNames"] = rendering.fill_pt_range(samp_dic["HistoNames"], bin_lo, bin_hi)

    if "fail" in filled_samp["Sample"]:
        fail_wp = rendering.get_fail_region_wp()
        filled_samp["Regions"] = rendering.fill_line_PCBT(filled_samp["Regions"], args)
        histo_name = rendering.fill_line(filled_samp["HistoNames"], args, fail_wp)
        histo_name = rendering._fail_histoname_to_untagged_pass(histo_name)
        filled_samp["HistoNames"] = rendering.fill_line_PCBT(histo_name, args, fail_wp)
        filled_samp["HistoFiles"] = rendering.fill_line(samp_dic["HistoFiles"], args, fail_wp)
        return filled_samp

    samp_list = []
    for wpi in wps:
        wpi = str(wpi)
        if region_splits.zll_score_parent_replaced(args, f"PCBT{wpi}", tuple(pTbin)):
            continue
        if region_splits.parent_zll_region_replaced_by_split(wpi, args):
            continue
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = filled_samp_pcbt["Sample"].replace("pass", f"pass_pcbt{wpi}")
        filled_samp_pcbt["Regions"] = rendering.fill_line_PCBT(filled_samp_pcbt["Regions"], args, wpi)
        filled_samp_pcbt["HistoNames"] = rendering.fill_line(filled_samp_pcbt["HistoNames"], args, wpi)
        filled_samp_pcbt["HistoNames"] = rendering.fill_line_PCBT(filled_samp_pcbt["HistoNames"], args)
        filled_samp_pcbt["HistoFiles"] = rendering.fill_line(samp_dic["HistoFiles"], args, wpi)
        samp_list.append(filled_samp_pcbt)
    return samp_list


def cl_enhanced_sample_filler(args, pTbin, pT_perm, samp_dic, wp):
    """Render a c/l-enhanced PCBT sample template."""

    ptW1_lo = str(pTbin[pT_perm[1]][0])
    ptW1_hi = str(pTbin[pT_perm[1]][1])
    ptW2_lo = str(pTbin[pT_perm[0]][0])
    ptW2_hi = str(pTbin[pT_perm[0]][1])

    wps = list(args.working_points)

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = (
        f"{filled_samp['Sample']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )
    filled_samp["HistoFiles"] = rendering.fill_line(samp_dic["HistoFiles"], args, wp)

    pt_suff = f"_ptW1_{ptW1_lo}to{ptW1_hi}_ptW2_{ptW2_lo}to{ptW2_hi}"

    filled_samp["HistoNames"] = filled_samp["HistoNames"].replace(
        "SV_mass", f"SV_mass{pt_suff}"
    )
    filled_samp["HistoNames"] = rendering.fill_line(filled_samp["HistoNames"], args, wp)
    filled_samp["Regions"] = (
        f"{filled_samp['Regions']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )

    samp_list = []
    all_bins = wps.copy()
    all_bins.append("100")

    for wp_perm in itertools.product(all_bins, repeat=2):
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = rendering.fill_line_PCBT(
            filled_samp_pcbt["Sample"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        if (_replace_muon_parent_with_gn2_templates(args, filled_samp_pcbt["Sample"])
                or region_splits.wprobe_d1c_parent_replaced(
                    args, str(wp_perm[0]), str(wp_perm[1])
                )):
            continue
        filled_samp_pcbt["Regions"] = rendering.fill_line_PCBT(
            filled_samp_pcbt["Regions"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        filled_samp_pcbt["HistoNames"] = rendering.fill_line_PCBT(
            filled_samp_pcbt["HistoNames"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        samp_list.append(filled_samp_pcbt)

    return samp_list


def electron_split_suffixes(args):
    """Return enabled electron passPCBTWP100 split suffixes."""
    scheme = region_splits.active_electron_fail_split(args)
    if not scheme:
        return []
    return [
        region_splits.electron_fail_split_sample_suffix(split_bin)
        for split_bin in scheme.bins
    ]


def split_sample_blocks(args):
    samples = []

    if args.fit_model.zll.enabled:
        samples.extend(zll_split_sample_blocks(args))

    if not args.fit_model.ttbar_sl.enabled:
        return samples

    flavour_meta = {
        "b": ("b", "b-jets", 41),
        "c": ("c", "c-jets", 38),
        "l": ("light", "light-jets", 50),
    }
    for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
        scheme = region_splits.active_electron_fail_split(args)
        split_bins = scheme.bins if scheme else ()
        for split_bin in split_bins:
            suffix = region_splits.electron_fail_split_sample_suffix(split_bin)
            region_name = region_splits.apply_ttbar_b_enh_selection(
                f"B_ENHANCED_SPLIT_PCBT100_{suffix}_{bin_lo}_{bin_hi}",
                args.ttbar_b_enh_sel,
            )
            for flavour, (sample_flavour, title, color) in flavour_meta.items():
                record = {
                        "Sample": f"{sample_flavour}_jets_fail_split_{suffix}_{bin_lo}_{bin_hi}",
                        "Type": "BACKGROUND" if flavour != "b" else "SIGNAL",
                        "HistoFiles": rendering.fill_line("{MCsamples}", args),
                        "Title": f"{title} {suffix} [{bin_lo}-{bin_hi}] GeV",
                        "HistoNames": _electron_split_histoname(args, suffix, flavour, bin_lo, bin_hi),
                        "FillColor": color,
                        "LineColor": color,
                        "Regions": region_name,
                }
                samples.extend(_partition_b_enhanced_samples(args, record))
            data_record = {
                    "Sample": f"data_jets_fail_split_{suffix}_{bin_lo}_{bin_hi}",
                    "Type": "DATA",
                    "HistoFiles": rendering.fill_line("{data}", args),
                    "Title": "data",
                    "HistoNames": _electron_split_histoname(args, suffix, "", bin_lo, bin_hi),
                    "Regions": region_name,
            }
            samples.extend(_partition_b_enhanced_samples(args, data_record))

    colour = {"b": 41, "c": 38, "l": 50}
    emitted_data_samples = set()
    d1c = getattr(args, "wprobe_d1c_split", None)
    if d1c:
        for w1_wp, w2_wp in region_splits.wprobe_d1c_pairs(args):
            for w1_pt, w2_pt in rendering._w_probe_pt_pairs_from_args(args):
                for category in region_splits.wprobe_d1c_categories(args):
                    region_name = region_splits.trex_wprobe_d1c_region_name(
                        w1_wp, w2_wp, category, w1_pt, w2_pt
                    )
                    samples.append({
                        "Sample": region_splits.compact_wprobe_d1c_sample_name(
                            w1_wp, w2_wp, category, "data", w1_pt, w2_pt
                        ),
                        "Type": "DATA", "HistoFiles": rendering.fill_line("{data}", args),
                        "Title": "data",
                        "HistoNames": region_splits.wprobe_d1c_histoname(
                            args.reco_alg, w1_wp, w2_wp, category, None, w1_pt, w2_pt
                        ),
                        "Regions": region_name,
                    })
                    for pair in region_splits.W_PROBE_PAIR_FLAVOURS:
                        dominant = "b" if "b" in pair else "c" if "c" in pair else "l"
                        samples.append({
                            "Sample": region_splits.compact_wprobe_d1c_sample_name(
                                w1_wp, w2_wp, category, pair, w1_pt, w2_pt
                            ),
                            "Type": "BACKGROUND", "HistoFiles": rendering.fill_line("{MCsamples}", args),
                            "Title": f"{pair} PCBT{w1_wp}/PCBT{w2_wp} {category}",
                            "HistoNames": region_splits.wprobe_d1c_histoname(
                                args.reco_alg, w1_wp, w2_wp, category, pair, w1_pt, w2_pt
                            ),
                            "FillColor": colour[dominant], "LineColor": colour[dominant],
                            "Regions": region_name,
                        })
    for w1_wp, w2_wp, gn2_state, pair in rendering.muon_65wp_gn2_split_specs(args):
        for w1_pt, w2_pt in rendering._w_probe_pt_pairs_from_args(args):
            region_name = region_splits.trex_muon_region_name(w1_wp, w2_wp, gn2_state, w1_pt, w2_pt)
            data_sample_name = _muon_65wp_gn2_data_sample_name(
                w1_wp, w2_wp, gn2_state, w1_pt, w2_pt
            )
            if data_sample_name not in emitted_data_samples:
                emitted_data_samples.add(data_sample_name)
                samples.append(
                    {
                        "Sample": data_sample_name,
                        "Type": "DATA",
                        "HistoFiles": rendering.fill_line("{data}", args),
                        "Title": "data",
                        "HistoNames": _muon_65wp_gn2_data_histoname(
                            args, w1_wp, w2_wp, gn2_state, w1_pt, w2_pt
                        ),
                        "Regions": region_name,
                    }
                )
            sample_name = _muon_65wp_gn2_sample_name(w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt)
            dominant = "b" if "b" in pair else "c" if "c" in pair else "l"
            samples.append(
                {
                    "Sample": sample_name,
                    "Type": "BACKGROUND",
                    "HistoFiles": rendering.fill_line("{MCsamples}", args),
                    "Title": f"{pair} PCBT{w1_wp}/PCBT{w2_wp} {gn2_state}",
                    "HistoNames": _muon_65wp_gn2_histoname(args, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt),
                    "FillColor": colour[dominant],
                    "LineColor": colour[dominant],
                    "Regions": region_name,
                }
            )
    return samples


def zll_split_sample_blocks(args):
    samples = []
    colour = {"b": 41, "c": 38, "l": 50}
    title = {"b": "b-jets", "c": "c-jets", "l": "light-jets"}

    score = args.zll_score_split
    if score:
        pts = score.pt_bins or tuple(tuple(v) for v in args.jet_pt.values())
        for parent in score.parents:
            for pt in pts:
                for category in region_splits.zll_score_categories(args):
                    region_name = region_splits.zll_score_region_name(parent, category, pt)
                    for flavour in region_splits.ZLL_FLAVOURS:
                        samples.append({
                            "Sample": region_splits.zll_score_sample_name(flavour, parent, category, pt),
                            "Type": "SIGNAL" if flavour == "l" else "BACKGROUND",
                            "HistoFiles": rendering.fill_line("{Zll_MCsamples}", args),
                            "Title": f"{title[flavour]} {parent} {category} [{pt[0]}-{pt[1]}] GeV",
                            "HistoNames": region_splits.zll_score_histoname(args, parent, category, flavour, pt),
                            "FillColor": colour[flavour],
                            "LineColor": colour[flavour],
                            "Regions": region_name,
                        })
                    samples.append({
                        "Sample": region_splits.zll_score_sample_name("data", parent, category, pt),
                        "Type": "DATA",
                        "HistoFiles": rendering.fill_line("{Zll_data}", args),
                        "Title": "data",
                        "HistoNames": region_splits.zll_score_histoname(args, parent, category, None, pt),
                        "Regions": region_name,
                    })

    return samples


def _replace_electron_fail_with_split_templates(args, sample_name: str) -> bool:
    """Return True when an unsplit b-enhanced fail sample is decomposed by split templates."""
    if not region_splits.electron_fail_parent_replaced(args):
        return False
    return bool(re.match(r"^(b|c|light|data)_jets_fail_\d+_\d+$", sample_name))


def _is_zll_sample_template(sample_name: str) -> bool:
    """Return True for Zll sample templates, including legacy Zllenh names."""
    return (
        "Zllenh_" in sample_name
        or sample_name.startswith("Zll_")
        or sample_name.startswith("Zll")
    )


def _replace_muon_parent_with_gn2_templates(args, sample_name: str) -> bool:
    """Return True when an unsplit 65WP-side W-probe sample is decomposed by GN2 templates."""
    match = re.match(
        r"^clenh_PCBT(?P<w1>\d+)_PCBT(?P<w2>\d+)_(?P<kind>[bcl]{2}|data)_\d+_\d+$",
        sample_name,
    )
    if not match:
        return False
    w1_wp = match.group("w1")
    w2_wp = match.group("w2")
    return region_splits.muon_parent_replaced(args, w1_wp, w2_wp)


def _electron_split_histoname(args, suffix, flavour, bin_lo, bin_hi):
    histoname = region_splits.electron_split_histoname(
        args.reco_alg,
        suffix,
        flavour if flavour else None,
        (int(bin_lo), int(bin_hi)),
    )
    return region_splits.apply_ttbar_b_enh_selection(
        histoname, args.ttbar_b_enh_sel
    )


def _muon_65wp_gn2_histoname(args, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt):
    return region_splits.muon_histoname(
        args.reco_alg, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt
    )


def _muon_65wp_gn2_data_histoname(args, w1_wp, w2_wp, gn2_state, w1_pt, w2_pt):
    return region_splits.muon_histoname(
        args.reco_alg,
        w1_wp,
        w2_wp,
        gn2_state,
        None,
        w1_pt,
        w2_pt,
    )


def _muon_65wp_gn2_sample_name(
    w1_wp: str, w2_wp: str, gn2_state: str, pair: str, w1_pt: tuple[int, int], w2_pt: tuple[int, int]
) -> str:
    return region_splits.compact_muon_sample_name(
        w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt
    )


def _muon_65wp_gn2_data_sample_name(
    w1_wp: str, w2_wp: str, gn2_state: str, w1_pt: tuple[int, int], w2_pt: tuple[int, int]
) -> str:
    return region_splits.compact_muon_sample_name(
        w1_wp, w2_wp, gn2_state, "data", w1_pt, w2_pt
    )


def _apply_b_enhanced_selection(sample: dict, args) -> None:
    for key in ("Regions", "HistoNames"):
        if key in sample:
            sample[key] = region_splits.apply_ttbar_b_enh_selection(
                sample[key], args.ttbar_b_enh_sel
            )
