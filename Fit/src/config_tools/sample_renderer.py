"""Sample block rendering for canonical PCBT config generation."""

from __future__ import annotations

from dataclasses import dataclass
import itertools
import re

from config_tools import region_splits


@dataclass(frozen=True)
class SampleRenderHelpers:
    fill_line: callable
    fill_line_pcbt: callable
    fill_pt_range: callable
    fail_region_wp: callable
    fail_histoname_to_untagged_pass: callable
    w_probe_pt_pairs_from_args: callable
    muon_65wp_gn2_split_specs: callable
    zll_65wp_gn2_split_specs: callable
    zll_100_mzj_split_specs: callable
    zll_100_gn2_split_specs: callable


def fill_sample_block(dict_list, args, helpers: SampleRenderHelpers, wp="90"):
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
            b_samp_dic = b_enhanced_sample_filler(args, value, samp_dic, helpers, wp)
            if isinstance(b_samp_dic, list):
                samples_list.extend(b_samp_dic)
            else:
                samples_list.append(b_samp_dic)

    for value in jet_pt.values():
        for samp_dic in zll_enhanced_list:
            zll_samp_dic = zll_enhanced_sample_filler(args, value, samp_dic, helpers, wp)
            if isinstance(zll_samp_dic, list):
                samples_list.extend(zll_samp_dic)
            else:
                samples_list.append(zll_samp_dic)

    for pt_perm in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        for samp_dic in lc_enhanced_list:
            cl_samp_dic = cl_enhanced_sample_filler(args, jet_pt, pt_perm, samp_dic, helpers, wp)
            if isinstance(cl_samp_dic, list):
                samples_list.extend(cl_samp_dic)
            else:
                samples_list.append(cl_samp_dic)

    samples_list.extend(split_sample_blocks(args, helpers))
    return samples_list


def b_enhanced_sample_filler(args, pTbin, samp_dic, helpers: SampleRenderHelpers, wp):
    """Render a b-enhanced or Zll-enhanced sample template."""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = helpers.fill_pt_range(samp_dic["Sample"], bin_lo, bin_hi)
    filled_samp["Title"] = helpers.fill_pt_range(samp_dic["Title"], bin_lo, bin_hi)
    filled_samp["Regions"] = helpers.fill_pt_range(samp_dic["Regions"], bin_lo, bin_hi)
    filled_samp["HistoNames"] = helpers.fill_pt_range(samp_dic["HistoNames"], bin_lo, bin_hi)

    if "fail" in filled_samp["Sample"]:
        if _replace_electron_fail_with_mlb_templates(args, filled_samp["Sample"]):
            return []
        fail_wp = helpers.fail_region_wp()
        filled_samp["Regions"] = helpers.fill_line_pcbt(filled_samp["Regions"], args)
        histo_name = helpers.fill_line(filled_samp["HistoNames"], args, fail_wp)
        histo_name = helpers.fail_histoname_to_untagged_pass(histo_name)
        filled_samp["HistoNames"] = helpers.fill_line_pcbt(histo_name, args, fail_wp)
        filled_samp["HistoFiles"] = helpers.fill_line(samp_dic["HistoFiles"], args, fail_wp)
        return filled_samp

    samp_list = []
    for wpi in wps:
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = filled_samp_pcbt["Sample"].replace("pass", f"pass_pcbt{wpi}")
        filled_samp_pcbt["Regions"] = helpers.fill_line_pcbt(filled_samp_pcbt["Regions"], args, wpi)
        filled_samp_pcbt["HistoNames"] = helpers.fill_line(filled_samp_pcbt["HistoNames"], args, wpi)
        filled_samp_pcbt["HistoNames"] = helpers.fill_line_pcbt(filled_samp_pcbt["HistoNames"], args)
        filled_samp_pcbt["HistoFiles"] = helpers.fill_line(samp_dic["HistoFiles"], args, wpi)
        samp_list.append(filled_samp_pcbt)
    return samp_list


def zll_enhanced_sample_filler(args, pTbin, samp_dic, helpers: SampleRenderHelpers, wp):
    """Render a Zll-enhanced sample template."""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = helpers.fill_pt_range(samp_dic["Sample"], bin_lo, bin_hi)
    filled_samp["Title"] = helpers.fill_pt_range(samp_dic["Title"], bin_lo, bin_hi)
    filled_samp["Regions"] = helpers.fill_pt_range(samp_dic["Regions"], bin_lo, bin_hi)
    filled_samp["HistoNames"] = helpers.fill_pt_range(samp_dic["HistoNames"], bin_lo, bin_hi)

    if "fail" in filled_samp["Sample"]:
        fail_wp = helpers.fail_region_wp()
        filled_samp["Regions"] = helpers.fill_line_pcbt(filled_samp["Regions"], args)
        histo_name = helpers.fill_line(filled_samp["HistoNames"], args, fail_wp)
        histo_name = helpers.fail_histoname_to_untagged_pass(histo_name)
        filled_samp["HistoNames"] = helpers.fill_line_pcbt(histo_name, args, fail_wp)
        filled_samp["HistoFiles"] = helpers.fill_line(samp_dic["HistoFiles"], args, fail_wp)
        return filled_samp

    samp_list = []
    for wpi in wps:
        wpi = str(wpi)
        if region_splits.parent_zll_region_replaced_by_split(wpi, args):
            continue
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = filled_samp_pcbt["Sample"].replace("pass", f"pass_pcbt{wpi}")
        filled_samp_pcbt["Regions"] = helpers.fill_line_pcbt(filled_samp_pcbt["Regions"], args, wpi)
        filled_samp_pcbt["HistoNames"] = helpers.fill_line(filled_samp_pcbt["HistoNames"], args, wpi)
        filled_samp_pcbt["HistoNames"] = helpers.fill_line_pcbt(filled_samp_pcbt["HistoNames"], args)
        filled_samp_pcbt["HistoFiles"] = helpers.fill_line(samp_dic["HistoFiles"], args, wpi)
        samp_list.append(filled_samp_pcbt)
    return samp_list


def cl_enhanced_sample_filler(args, pTbin, pT_perm, samp_dic, helpers: SampleRenderHelpers, wp):
    """Render a c/l-enhanced PCBT sample template."""

    ptW1_lo = str(pTbin[pT_perm[1]][0])
    ptW1_hi = str(pTbin[pT_perm[1]][1])
    ptW2_lo = str(pTbin[pT_perm[0]][0])
    ptW2_hi = str(pTbin[pT_perm[0]][1])

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = (
        f"{filled_samp['Sample']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )
    filled_samp["HistoFiles"] = helpers.fill_line(samp_dic["HistoFiles"], args, wp)

    pt_suff = f"_ptW1_{ptW1_lo}to{ptW1_hi}_ptW2_{ptW2_lo}to{ptW2_hi}"

    filled_samp["HistoNames"] = filled_samp["HistoNames"].replace(
        "SV_mass", f"SV_mass{pt_suff}"
    )
    filled_samp["HistoNames"] = helpers.fill_line(filled_samp["HistoNames"], args, wp)
    filled_samp["Regions"] = (
        f"{filled_samp['Regions']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )

    samp_list = []
    all_bins = wps.copy()
    all_bins.append("100")

    for wp_perm in itertools.product(all_bins, repeat=2):
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = helpers.fill_line_pcbt(
            filled_samp_pcbt["Sample"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        if _replace_muon_parent_with_gn2_templates(args, filled_samp_pcbt["Sample"]):
            continue
        filled_samp_pcbt["Regions"] = helpers.fill_line_pcbt(
            filled_samp_pcbt["Regions"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        filled_samp_pcbt["HistoNames"] = helpers.fill_line_pcbt(
            filled_samp_pcbt["HistoNames"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        samp_list.append(filled_samp_pcbt)

    return samp_list


def electron_split_suffixes(args):
    """Return enabled electron passPCBTWP100 split suffixes."""
    suffixes = []
    if getattr(args, "enable_electron_mlb_splits", False):
        mode = getattr(args, "electron_mlb_split_mode", "none")
        if mode == "two_bin":
            suffixes.extend(["mLB_low", "mLB_high"])
        elif mode == "four_bin":
            suffixes.extend(region_splits.ELECTRON_MLB_STATES)
    suffixes.extend(
        region_splits.electron_100_gn2_specs(
            getattr(args, "electron_100_gn2_split_mode", "none")
        )
    )
    if getattr(args, "enable_electron_mult3_splits", False):
        mode = getattr(args, "electron_mult3_split_mode", "none")
        if mode == "two_bin":
            suffixes.extend(["HyPERScore_low", "HyPERScore_high"])
        elif mode == "four_bin":
            suffixes.extend(
                [
                    "mult3Score_0_025",
                    "mult3Score_025_05",
                    "mult3Score_05_075",
                    "mult3Score_075_1",
                ]
            )
    return suffixes


def split_sample_blocks(args, helpers: SampleRenderHelpers):
    samples = []

    if getattr(args, "has_zll_samples", False):
        samples.extend(zll_split_sample_blocks(args, helpers))

    if not getattr(args, "has_ttbar_sl_samples", False):
        return samples

    flavour_meta = {
        "b": ("b", "b-jets", 41),
        "c": ("c", "c-jets", 38),
        "l": ("light", "light-jets", 50),
    }
    for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
        for suffix in electron_split_suffixes(args):
            region_name = f"B_ENHANCED_SPLIT_PCBT100_{suffix}_{bin_lo}_{bin_hi}"
            for flavour, (sample_flavour, title, color) in flavour_meta.items():
                samples.append(
                    {
                        "Sample": f"{sample_flavour}_jets_fail_split_{suffix}_{bin_lo}_{bin_hi}",
                        "Type": "BACKGROUND" if flavour != "b" else "SIGNAL",
                        "HistoFiles": helpers.fill_line("{MCsamples}", args),
                        "Title": f"{title} {suffix} [{bin_lo}-{bin_hi}] GeV",
                        "HistoNames": _electron_split_histoname(args, suffix, flavour, bin_lo, bin_hi),
                        "FillColor": color,
                        "LineColor": color,
                        "Regions": region_name,
                    }
                )
            samples.append(
                {
                    "Sample": f"data_jets_fail_split_{suffix}_{bin_lo}_{bin_hi}",
                    "Type": "DATA",
                    "HistoFiles": helpers.fill_line("{data}", args),
                    "Title": "data",
                    "HistoNames": _electron_split_histoname(args, suffix, "", bin_lo, bin_hi),
                    "Regions": region_name,
                }
            )

    colour = {"b": 41, "c": 38, "l": 50}
    emitted_data_samples = set()
    for w1_wp, w2_wp, gn2_state, pair in helpers.muon_65wp_gn2_split_specs(args):
        for w1_pt, w2_pt in helpers.w_probe_pt_pairs_from_args(args):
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
                        "HistoFiles": helpers.fill_line("{data}", args),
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
                    "HistoFiles": helpers.fill_line("{MCsamples}", args),
                    "Title": f"{pair} PCBT{w1_wp}/PCBT{w2_wp} {gn2_state}",
                    "HistoNames": _muon_65wp_gn2_histoname(args, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt),
                    "FillColor": colour[dominant],
                    "LineColor": colour[dominant],
                    "Regions": region_name,
                }
            )
    return samples


def zll_split_sample_blocks(args, helpers: SampleRenderHelpers):
    samples = []
    colour = {"b": 41, "c": 38, "l": 50}
    title = {"b": "b-jets", "c": "c-jets", "l": "light-jets"}

    split_specs = [
        ("65", state) for state in helpers.zll_65wp_gn2_split_specs(args)
    ] + [
        ("100", state) for state in helpers.zll_100_mzj_split_specs(args)
    ] + [
        ("100", state) for state in helpers.zll_100_gn2_split_specs(args)
    ]

    for wp, state in split_specs:
        for pt in (tuple(v) for v in args.jet_pt.values()):
            region_name = region_splits.trex_zll_region_name(wp, state, pt)
            for flavour in region_splits.ZLL_FLAVOURS:
                samples.append(
                    {
                        "Sample": region_splits.compact_zll_sample_name(flavour, wp, state, pt),
                        "Type": "SIGNAL" if flavour == "l" else "BACKGROUND",
                        "HistoFiles": helpers.fill_line("{Zll_MCsamples}", args),
                        "Title": f"{title[flavour]} PCBT{wp} {state} [{pt[0]}-{pt[1]}] GeV",
                        "HistoNames": region_splits.zll_histoname(
                            wp,
                            state,
                            flavour,
                            pt,
                            tagger=getattr(args, "zll_gn2_tagger", "GN2v01"),
                        ),
                        "FillColor": colour[flavour],
                        "LineColor": colour[flavour],
                        "Regions": region_name,
                    }
                )
            samples.append(
                {
                    "Sample": region_splits.compact_zll_sample_name("data", wp, state, pt),
                    "Type": "DATA",
                    "HistoFiles": helpers.fill_line("{Zll_data}", args),
                    "Title": "data",
                    "HistoNames": region_splits.zll_histoname(
                        wp,
                        state,
                        None,
                        pt,
                        tagger=getattr(args, "zll_gn2_tagger", "GN2v01"),
                    ),
                    "Regions": region_name,
                }
            )
    return samples


def _replace_electron_fail_with_mlb_templates(args, sample_name: str) -> bool:
    """Return True when an unsplit b-enhanced fail sample is decomposed by mLB templates."""
    if not getattr(args, "enable_electron_mlb_splits", False):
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
    if not getattr(args, "enable_muon_65wp_gn2_splits", False):
        return False
    match = re.match(
        r"^clenh_PCBT(?P<w1>\d+)_PCBT(?P<w2>\d+)_(?P<kind>[bcl]{2}|data)_\d+_\d+$",
        sample_name,
    )
    if not match:
        return False
    w1_wp = match.group("w1")
    w2_wp = match.group("w2")
    return region_splits.is_active_muon_65wp_split_pair(
        w1_wp,
        w2_wp,
        getattr(args, "muon_65wp_split_wps", []) or [],
    )


def _electron_split_histoname(args, suffix, flavour, bin_lo, bin_hi):
    return region_splits.electron_split_histoname(
        args.reco_alg,
        suffix,
        flavour if flavour else None,
        (int(bin_lo), int(bin_hi)),
    )


def _muon_65wp_gn2_histoname(args, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt):
    return region_splits.muon_histoname(
        args.reco_alg, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt
    )


def _muon_65wp_gn2_data_histoname(args, w1_wp, w2_wp, gn2_state, w1_pt, w2_pt):
    region = (
        f"Muon_basic_final_{args.reco_alg}_B_"
        f"PCBTWP{w1_wp}_PCBTWP{w2_wp}_{gn2_state}"
    )
    return (
        f"pTSplits/{region}/"
        f"jet_bLep_SV_mass_ptW1_{int(w1_pt[0])}to{int(w1_pt[1])}_"
        f"ptW2_{int(w2_pt[0])}to{int(w2_pt[1])}_{region}"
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
