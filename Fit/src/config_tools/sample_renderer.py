"""Sample block rendering for canonical PCBT config generation."""
from __future__ import annotations

import itertools
import re

from config_tools import region_splits
from config_tools import line_filler as rendering
from config_tools import histonames
from config_tools import samples_utils


_FLAVOUR_STYLE = {
    "b": ("b", "b-jets", 41),
    "c": ("c", "c-jets", 38),
    "l": ("light", "light-jets", 50),
}
_PAIR_STYLE = {
    "bb": (41, None), "cc": (38, None), "cb": (30, "bc+cb"),
    "bc": (30, "bc+cb"), "lb": (29, "bl+lb"), "bl": (29, "bl+lb"),
    "ll": (45, None), "lc": (40, "lc+cl"), "cl": (39, "lc+cl"),
}


def _blep_templates():
    templates = []
    for state in ("pass", "fail"):
        for flavour, (sample_flavour, title, colour) in _FLAVOUR_STYLE.items():
            templates.append({
                "Sample": f"{sample_flavour}_jets_{state}_{{Bin_lo}}_{{Bin_hi}}",
                "Type": "SIGNAL" if state == "pass" and flavour == "b" else "BACKGROUND",
                "HistoFiles": "{MCsamples}",
                "Title": f"{title} [{{Bin_lo}}-{{Bin_hi}}] GeV",
                "HistoNames": (
                    f"pTSplits/Electron_basic_final_{{RECOALG}}_B_{state}WP{{WP}}_{flavour}/"
                    f"jet_bLep_SV_mass_pt{{Bin_lo}}to{{Bin_hi}}_"
                    f"Electron_basic_final_{{RECOALG}}_B_{state}WP{{WP}}_{flavour}"
                ),
                "FillColor": colour, "LineColor": colour,
                "Regions": f"B_ENHANCED_{state.upper()}_{{Bin_lo}}_{{Bin_hi}}",
            })
        templates.append({
            "Sample": f"data_jets_{state}_{{Bin_lo}}_{{Bin_hi}}", "Type": "DATA",
            "HistoFiles": "{data}",
            "Title": f"data [{{Bin_lo}}-{{Bin_hi}}] GeV" if state == "pass" else "data",
            "HistoNames": (
                f"pTSplits/Electron_basic_final_{{RECOALG}}_B_{state}WP{{WP}}/"
                f"jet_bLep_SV_mass_pt{{Bin_lo}}to{{Bin_hi}}_"
                f"Electron_basic_final_{{RECOALG}}_B_{state}WP{{WP}}"
            ),
            "Regions": f"B_ENHANCED_{state.upper()}_{{Bin_lo}}_{{Bin_hi}}",
        })
    return templates


def _wprobe_templates(tag_side_selection=None):
    templates = []
    prefix = (
        f"muonTagSide/{tag_side_selection}/"
        if tag_side_selection else ""
    )
    for pair, (colour, group) in _PAIR_STYLE.items():
        record = {
            "Sample": f"clenh_2B_{pair}", "Type": "BACKGROUND",
            "HistoFiles": "{MCsamples}", "Title": pair,
            "HistoNames": (
                f"{prefix}pTSplits/Muon_basic_final_{{RECOALG}}_B_2bTWP{{WP}}_{pair}/"
                f"jet_bLep_SV_mass_Muon_basic_final_{{RECOALG}}_B_2bTWP{{WP}}_{pair}"
            ),
            "FillColor": colour, "LineColor": colour, "Regions": "CL_ENHANCED_2B",
        }
        if group:
            record["Group"] = group
        templates.append(record)
    templates.append({
        "Sample": "clenh_2B_data", "Type": "DATA", "HistoFiles": "{data}",
        "Title": "data",
        "HistoNames": (
            f"{prefix}pTSplits/Muon_basic_final_{{RECOALG}}_B_2bTWP{{WP}}/"
            "jet_bLep_SV_mass_Muon_basic_final_{RECOALG}_B_2bTWP{WP}"
        ),
        "Regions": "CL_ENHANCED_2B",
    })
    return templates


def _zll_templates():
    templates = []
    for state in ("pass", "fail"):
        for flavour, (sample_flavour, title, colour) in _FLAVOUR_STYLE.items():
            templates.append({
                "Sample": f"Zll_{sample_flavour}_jets_{state}_{{Bin_lo}}_{{Bin_hi}}",
                "Type": "SIGNAL" if state == "pass" and flavour == "l" else "BACKGROUND",
                "HistoFiles": "{Zll_MCsamples}",
                "Title": f"{title} [{{Bin_lo}}-{{Bin_hi}}] GeV",
                "HistoNames": (
                    f"pTSplits/Zll_basic_final_{state}WP{{WP}}_{flavour}/"
                    f"jet1_SV_mass_pt{{Bin_lo}}to{{Bin_hi}}_"
                    f"Zll_basic_final_{state}WP{{WP}}_{flavour}"
                ),
                "FillColor": colour, "LineColor": colour,
                "Regions": f"Zll_{state.upper()}_{{Bin_lo}}_{{Bin_hi}}",
            })
        templates.append({
            "Sample": f"Zll_data_jets_{state}_{{Bin_lo}}_{{Bin_hi}}", "Type": "DATA",
            "HistoFiles": "{Zll_data}",
            "Title": f"data [{{Bin_lo}}-{{Bin_hi}}] GeV",
            "HistoNames": (
                f"pTSplits/Zll_basic_final_{state}WP{{WP}}/"
                f"jet1_SV_mass_pt{{Bin_lo}}to{{Bin_hi}}_Zll_basic_final_{state}WP{{WP}}"
            ),
            "Regions": f"Zll_{state.upper()}_{{Bin_lo}}_{{Bin_hi}}",
        })
    return templates


def build_samples(args):
    """Build maintained topology samples without name-based classification."""
    samples = []
    if args.fit_model.ttbar_sl.enabled:
        for pt in args.jet_pt.values():
            for template in _blep_templates():
                built = b_enhanced_sample_filler(args, pt, template, "90")
                samples.extend(built if isinstance(built, list) else [built])
        for pt_pair in itertools.combinations_with_replacement(args.jet_pt.keys(), 2):
            for template in _wprobe_templates(args.wprobe_norms.tag_side_selection):
                samples.extend(cl_enhanced_sample_filler(
                    args, args.jet_pt, pt_pair, template, "90"
                ))
    if args.fit_model.zll.enabled:
        for pt in args.jet_pt.values():
            for template in _zll_templates():
                built = zll_enhanced_sample_filler(args, pt, template, "90")
                samples.extend(built if isinstance(built, list) else [built])
    samples.extend(split_sample_blocks(args))
    from .blep_model import process_owned_samples
    return process_owned_samples(args, samples)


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
        if region_splits.tagged_mlb_active(args, wpi, pTbin):
            continue
        if region_splits.blep_score_parent_replaced(args, str(wpi)) and not args.blep_score_split.wmax_categories:
            continue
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
        if not region_splits.blep_partition_keeps_region(args, sample["Regions"], category):
            continue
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
        if region_splits.zll_score_parent_replaced(
            args, "FAILWP90", tuple(pTbin)
        ):
            return []
        fail_wp = rendering.get_fail_region_wp()
        filled_samp["Regions"] = rendering.fill_line_PCBT(filled_samp["Regions"], args)
        histo_name = rendering.fill_line(filled_samp["HistoNames"], args, fail_wp)
        histo_name = rendering._fail_histoname_to_untagged_pass(histo_name)
        filled_samp["HistoNames"] = rendering.fill_line_PCBT(histo_name, args, fail_wp)
        filled_samp["HistoFiles"] = rendering.fill_line(samp_dic["HistoFiles"], args, fail_wp)
        return _zll_source_background_samples(args, filled_samp)

    samp_list = []
    for wpi in wps:
        wpi = str(wpi)
        if region_splits.zll_hier3_parent_replaced(args, wpi, tuple(pTbin)):
            continue
        if region_splits.zll_score_parent_replaced(args, f"PCBT{wpi}", tuple(pTbin)):
            continue
        if region_splits.zll_raw_gn2_parent_replaced(args, wpi, tuple(pTbin)):
            continue
        if region_splits.parent_zll_region_replaced_by_split(wpi, args):
            continue
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = filled_samp_pcbt["Sample"].replace("pass", f"pass_pcbt{wpi}")
        filled_samp_pcbt["Regions"] = rendering.fill_line_PCBT(filled_samp_pcbt["Regions"], args, wpi)
        filled_samp_pcbt["HistoNames"] = rendering.fill_line(filled_samp_pcbt["HistoNames"], args, wpi)
        filled_samp_pcbt["HistoNames"] = rendering.fill_line_PCBT(filled_samp_pcbt["HistoNames"], args)
        filled_samp_pcbt["HistoFiles"] = rendering.fill_line(samp_dic["HistoFiles"], args, wpi)
        samp_list.extend(_zll_source_background_samples(args, filled_samp_pcbt))
    return samp_list


def _zll_source_background_samples(args, sample):
    """Separate primary Z+jets from fixed backgrounds for composition trials."""
    if (
        getattr(args, "zll_norms", None) is None
        or args.zll_norms.composition_model != "total_preserving_heavy_ratios"
        or str(sample.get("Type", "")).upper() == "DATA"
    ):
        return [sample]
    name = str(sample.get("Sample", ""))
    if not name.startswith("Zll_"):
        raise RuntimeError(f"Unexpected Zll sample name for source split: {name}")
    source = dict(sample)
    source["Sample"] = "Zll_source_" + name[len("Zll_"):]
    source["HistoFiles"] = samples_utils.zll_prediction_zjets_samples(args)
    background_samples = samples_utils.zll_prediction_background_samples(args)
    if not background_samples:
        raise RuntimeError("Total-preserving Zll composition requires nominal backgrounds")
    background = dict(sample)
    background["Sample"] = "Zll_background_" + name[len("Zll_"):]
    background["Type"] = "BACKGROUND"
    background["HistoFiles"] = background_samples
    background["Title"] = "background " + str(sample.get("Title", name))
    return [source, background]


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
                or region_splits.wprobe_score_parent_replaced(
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
        if not (
            region_splits.blep_score_split(args)
            and region_splits.blep_score_parent_replaced(args, "100")
        ):
            split_bins_to_render = split_bins
        else:
            split_bins_to_render = ()
        for split_bin in split_bins_to_render:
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

    for pt in getattr(args, "tagged_mlb_pt_bins", ()):
        for wp in args.tagged_mlb_parents:
            for split_bin in region_splits.ELECTRON_MLB_FOUR_BIN_SCHEME.bins:
                for flavour, (sample_flavour, title, color) in {**flavour_meta, "data": ("data", "data", 1)}.items():
                    samples.extend(_partition_b_enhanced_samples(args, {
                        "Sample": region_splits.tagged_mlb_sample(sample_flavour, wp, split_bin, pt),
                        "Type": "DATA" if flavour == "data" else ("SIGNAL" if flavour == "b" else "BACKGROUND"),
                        "HistoFiles": rendering.fill_line("{data}" if flavour == "data" else "{MCsamples}", args),
                        "Title": f"{title} PCBT{wp} {split_bin.label}",
                        "HistoNames": region_splits.tagged_mlb_histoname(args, wp, split_bin, None if flavour == "data" else flavour, pt),
                        "FillColor": color, "LineColor": color,
                        "Regions": region_splits.tagged_mlb_region(wp, split_bin, pt),
                    }))

    blep_score = region_splits.blep_score_split(args)
    if blep_score:
        for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
            for wp in blep_score.parents:
                for category in region_splits.blep_score_categories(args):
                    for mlb_bin in region_splits.blep_score_mlb_bins(args, wp):
                        mlb_suffix = None if mlb_bin is None else mlb_bin.key
                        region_name = region_splits.blep_score_trex_region_name(
                            args, wp, category, (bin_lo, bin_hi), mlb_suffix
                        )
                        for flavour, (sample_flavour, title, color) in flavour_meta.items():
                            samples.extend(_partition_b_enhanced_samples(args, {
                                "Sample": histonames.blep_score_sample_name(
                                    flavour, wp, category, (bin_lo, bin_hi), mlb_suffix
                                ),
                                "Type": "SIGNAL" if flavour == "b" else "BACKGROUND",
                                "HistoFiles": rendering.fill_line("{MCsamples}", args),
                                "Title": (
                                    f"{title} PCBT{wp} CvsB {category}"
                                    f" [{bin_lo}-{bin_hi}] GeV"
                                ),
                                "HistoNames": histonames.blep_score_histoname(
                                    args, wp, category, flavour,
                                    (bin_lo, bin_hi), mlb_suffix,
                                ),
                                "FillColor": color,
                                "LineColor": color,
                                "Regions": region_name,
                            }))
                        samples.extend(_partition_b_enhanced_samples(args, {
                            "Sample": histonames.blep_score_sample_name(
                                "data", wp, category, (bin_lo, bin_hi), mlb_suffix
                            ),
                            "Type": "DATA",
                            "HistoFiles": rendering.fill_line("{data}", args),
                            "Title": "data",
                            "HistoNames": histonames.blep_score_histoname(
                                args, wp, category, None,
                                (bin_lo, bin_hi), mlb_suffix,
                            ),
                            "Regions": region_name,
                        }))

    colour = {"b": 41, "c": 38, "l": 50}
    emitted_data_samples = set()
    score_split = getattr(
        args, "wprobe_score_split", getattr(args, "wprobe_d1c_split", None)
    )
    if score_split:
        for w1_wp, w2_wp in region_splits.wprobe_score_pairs(args):
            for w1_pt, w2_pt in rendering._w_probe_pt_pairs_from_args(args):
                for category in region_splits.wprobe_score_categories(args):
                    region_name = region_splits.trex_wprobe_score_region_name(
                        w1_wp, w2_wp, category, w1_pt, w2_pt
                    )
                    samples.append({
                        "Sample": region_splits.compact_wprobe_score_sample_name(
                            w1_wp, w2_wp, category, "data", w1_pt, w2_pt
                        ),
                        "Type": "DATA", "HistoFiles": rendering.fill_line("{data}", args),
                        "Title": "data",
                        "HistoNames": region_splits.wprobe_score_histoname(
                            args.reco_alg, w1_wp, w2_wp, category, None, w1_pt, w2_pt
                        ),
                        "Regions": region_name,
                    })
                    for pair in region_splits.W_PROBE_PAIR_FLAVOURS:
                        dominant = "b" if "b" in pair else "c" if "c" in pair else "l"
                        samples.append({
                            "Sample": region_splits.compact_wprobe_score_sample_name(
                                w1_wp, w2_wp, category, pair, w1_pt, w2_pt
                            ),
                            "Type": "BACKGROUND", "HistoFiles": rendering.fill_line("{MCsamples}", args),
                            "Title": f"{pair} PCBT{w1_wp}/PCBT{w2_wp} {category}",
                            "HistoNames": region_splits.wprobe_score_histoname(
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
                        samples.extend(_zll_source_background_samples(args, {
                            "Sample": region_splits.zll_score_sample_name(flavour, parent, category, pt),
                            "Type": "SIGNAL" if flavour == "l" else "BACKGROUND",
                            "HistoFiles": rendering.fill_line("{Zll_MCsamples}", args),
                            "Title": f"{title[flavour]} {parent} {category} [{pt[0]}-{pt[1]}] GeV",
                            "HistoNames": region_splits.zll_score_histoname(args, parent, category, flavour, pt),
                            "FillColor": colour[flavour],
                            "LineColor": colour[flavour],
                            "Regions": region_name,
                        }))
                    samples.append({
                        "Sample": region_splits.zll_score_sample_name("data", parent, category, pt),
                        "Type": "DATA",
                        "HistoFiles": rendering.fill_line("{Zll_data}", args),
                        "Title": "data",
                        "HistoNames": region_splits.zll_score_histoname(args, parent, category, None, pt),
                        "Regions": region_name,
                        })

    raw = region_splits.zll_raw_gn2_split(args)
    if raw:
        pts = raw.pt_bins or tuple(tuple(v) for v in args.jet_pt.values())
        tagger = region_splits.normalize_zll_gn2_tagger(
            getattr(args, "zll_parent_tagger", "GN2v01")
        )
        for pt in pts:
            for category in region_splits.zll_raw_gn2_categories(args):
                logical_region = region_splits.zll_raw_gn2_trex_region_name(category, pt)
                for flavour in region_splits.ZLL_FLAVOURS:
                    samples.extend(_zll_source_background_samples(args, {
                        "Sample": region_splits.zll_raw_gn2_sample_name(args, flavour, category, pt),
                        "Type": "SIGNAL" if flavour == "l" else "BACKGROUND",
                        "HistoFiles": rendering.fill_line("{Zll_MCsamples}", args),
                        "Title": f"{title[flavour]} PCBT65 raw GN2 {category} [{pt[0]}-{pt[1]}] GeV",
                        "HistoNames": region_splits.zll_raw_gn2_histoname(args, category, flavour, pt),
                        "FillColor": colour[flavour], "LineColor": colour[flavour],
                        "Regions": logical_region,
                    }))
                samples.append({
                    "Sample": region_splits.zll_raw_gn2_sample_name(args, "data", category, pt),
                    "Type": "DATA",
                    "HistoFiles": rendering.fill_line("{Zll_data}", args),
                    "Title": "data",
                    "HistoNames": region_splits.zll_raw_gn2_histoname(args, category, None, pt),
                    "Regions": logical_region,
                })

    hier3 = region_splits.zll_hier3_split(args)
    if hier3:
        pts = hier3.pt_bins or tuple(tuple(v) for v in args.jet_pt.values())
        for pt in pts:
            for category in region_splits.zll_hier3_categories(args):
                logical_region = region_splits.zll_hier3_trex_region_name(category, pt)
                for flavour in region_splits.ZLL_FLAVOURS:
                    samples.extend(_zll_source_background_samples(args, {
                        "Sample": region_splits.zll_hier3_sample_name(flavour, category, pt),
                        "Type": "SIGNAL" if flavour == "l" else "BACKGROUND",
                        "HistoFiles": rendering.fill_line("{Zll_MCsamples}", args),
                        "Title": f"{title[flavour]} PCBT65 HIER3 {category} [{pt[0]}-{pt[1]}] GeV",
                        "HistoNames": region_splits.zll_hier3_histoname(category, flavour, pt),
                        "FillColor": colour[flavour],
                        "LineColor": colour[flavour],
                        "Regions": logical_region,
                    }))
                samples.append({
                    "Sample": region_splits.zll_hier3_sample_name("data", category, pt),
                    "Type": "DATA",
                    "HistoFiles": rendering.fill_line("{Zll_data}", args),
                    "Title": "data",
                    "HistoNames": region_splits.zll_hier3_histoname(category, None, pt),
                    "Regions": logical_region,
                })

    return samples


def _replace_electron_fail_with_split_templates(args, sample_name: str) -> bool:
    """Return True when an unsplit b-enhanced fail sample is decomposed by split templates."""
    if not (
        region_splits.electron_fail_parent_replaced(args)
        or region_splits.blep_score_parent_replaced(args, "100")
    ):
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
