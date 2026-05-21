from messages import fail
import config_tools.samples_utils as samples_utils
import config_tools.effmc_utils as effmc_utils
import config_tools.yield_io as yield_io
from config_tools import region_splits
from config_tools import truth_reference
from config_tools import normfactor_policy
from config_tools import antisf_policy
from config_tools.parameter_policy import (
    build_poi_items as _build_poi_items,
    build_ttbar_sl_norm_factors as _build_ttbar_sl_norm_factors,
    build_zll_ptbin_norm_factors as _build_zll_ptbin_norm_factors,
    dedupe_preserve_order as _dedupe_preserve_order,
    has_zll_normfactor_samples as _has_zll_normfactor_samples,
    pcbt_wp_for_sf_param as _pcbt_wp_for_sf_param,
    sf_parameter_update as _sf_parameter_update,
    sf_reference_source as _sf_reference_source,
)
import itertools
import re

# CDI value cache to avoid repeated file reads
_CDI_SF_CACHE = {}
_TTBAR_NORM_TRUTH_CACHE = {}


def get_fail_region_wp() -> str:
    """Return the FastFrames PCBT bin used for untagged FAIL-region inputs.

    In the PCBT scheme the generated FAIL region reads the untagged bin:
    jets passing PCBTWP100, i.e. the complement of the tighter 90/85/77/70/65
    tagged bins. This bin is used for anti-SF construction, but generated
    TREx region names describe it as an inclusive WP90 fail region to avoid
    confusion with FastFrames' exclusive failPCBTWP90 histogram.
    """
    return "100"


def get_fail_region_name() -> str:
    """Return the TREx region suffix for the untagged inclusive-WP90 bin."""
    return "FAILWP90"


def _fail_histoname_to_untagged_pass(histo_name: str) -> str:
    """Map a FAIL-region histogram template to the explicit PCBTWP100 input."""
    fail_wp = get_fail_region_wp()
    return histo_name.replace(f"failWP{fail_wp}", f"passWP{fail_wp}")


def _get_cdi_sf_value(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    """Get CDI SF value for a specific flavor, WP, and pT bin.
    
    Handles binning mismatch by finding the CDI bin that best overlaps with the requested range.
    Returns 1.0 if the CDI cannot be read or the bin is not found.
    """
    from plot_tools.readCDI import get_cdi_sf_for_light_bin

    cache_key = (flavour, wp, bin_lo, bin_hi)
    if cache_key in _CDI_SF_CACHE:
        return _CDI_SF_CACHE[cache_key]

    try:
        sf = get_cdi_sf_for_light_bin(args, flavour, wp, bin_lo, bin_hi)
        if sf is None:
            print(f"WARNING: Could not find mapped CDI SF for {flavour}, WP={wp}, pT=[{bin_lo},{bin_hi}]")
            sf = 1.0
        else:
            print(f"INFO: Using mapped CDI SF={sf:.6f} for {flavour}, WP={wp}, pT=[{bin_lo},{bin_hi}]")
        _CDI_SF_CACHE[cache_key] = sf
        return sf
    except Exception as e:
        print(f"WARNING: Failed to read CDI for {flavour}, WP={wp}: {e}")
        return 1.0


def _w_probe_pt_pairs_from_args(args) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """Return W1/W2 pT pairs in the same order used by CL sample filling."""
    return region_splits.w_probe_pt_pairs_from_jet_pt(args.jet_pt)


def _muon_65wp_gn2_sample_name(
    w1_wp: str, w2_wp: str, gn2_state: str, pair: str, w1_pt: tuple[int, int], w2_pt: tuple[int, int]
) -> str:
    return region_splits.compact_muon_sample_name(
        w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt
    )


def _ttbar_norm_truth_value(args, norm_name: str) -> float:
    """Return pseudo-data/nominal yield ratio for native ttbar SL norm blocks."""
    cache_key = (
        getattr(args, "input_dir", ""),
        getattr(args, "fit_target", ""),
        getattr(args, "alt_mc_source", ""),
        norm_name,
    )
    if cache_key in _TTBAR_NORM_TRUTH_CACHE:
        return _TTBAR_NORM_TRUTH_CACHE[cache_key]

    ratio = normfactor_policy.ttbar_norm_truth_value(args, norm_name)
    _TTBAR_NORM_TRUTH_CACHE[cache_key] = ratio
    return ratio


def _light_sf_param_name(args, wp: str, bin_lo: int, bin_hi: int) -> str:
    """Return the light-jet SF symbol used in expressions for a given WP."""
    wp_str = str(wp)
    return f"SFl_pcbt{wp_str}_{bin_lo}_{bin_hi}"


def _merge_samples_value(existing_samples, new_samples):
    """Merge two TRExFitter Samples field values into a single de-duplicated string."""

    def _split(samples_value):
        if samples_value is None:
            return []
        if isinstance(samples_value, (list, tuple)):
            parts = []
            for item in samples_value:
                parts.extend(_split(item))
            return parts
        return [s.strip() for s in str(samples_value).split(",") if s.strip()]

    merged = _dedupe_preserve_order(_split(existing_samples) + _split(new_samples))
    return ", ".join(merged)


def _append_logged_zll_norms(normfa_list, norm_blocks, scope: str):
    for norm_block in norm_blocks:
        normfa_list.append(norm_block)
        state = "Constant" if norm_block.get("Constant", False) else "Floating"
        print(
            f"INFO: Applying {scope} norm {norm_block['NormFactor']} = "
            f"{norm_block.get('Nominal', 1.0):.6f} ({state})"
        )


def _truth_sf_source_regime(args) -> str:
    return truth_reference.source_regime(args)


def _truth_sf_source_samples(args, regime: str, source_kind: str) -> list[str]:
    return truth_reference.source_samples(args, regime, source_kind)


def _is_asimov(args) -> bool:
    return getattr(args, "fit_target", "data") == "asimov"


def _zjets_only_for_truth(args) -> bool:
    return truth_reference.source_regime(args) == "zll"


def _truth_sf_ratio_pcbt(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    return truth_reference.truth_sf_ratio_pcbt(args, flavour, wp, bin_lo, bin_hi)


def _per_flavor_total_yield_ratio(args, flavour: str, bin_lo: int, bin_hi: int) -> float:
    """Compute alt/nominal total yield ratio for a Zll flavor pT bin."""
    return yield_io.total_zll_yield_ratio(
        args,
        flavour,
        bin_lo,
        bin_hi,
        zjets_only=_zjets_only_for_truth(args),
        sample_blocks=getattr(args, "_generated_sample_blocks", None),
    )


def fill_job_block(jobdict, args, wp="90"):
    """read the job block settings and add the custom values
    and write into the final config"""
    job_block = jobdict.copy()

    # PCBT-only workflow: always generate PCBt-style job name and POI list
    job_block["Job"] = job_block["Job"] + "_PCBT" + f"_{args.reco_alg}_{args.fit_name}"
    job_block["Job"] = job_block["Job"].replace("{WP}", "")
    if _is_asimov(args):
        job_block["Job"] = job_block["Job"] + "_Asimov"

    poi_string = ",".join(_build_poi_items(args))
    job_block["POI"] = poi_string
    job_block["RankingPOIName"] = poi_string

    job_block["HistoPath"] = fill_line(jobdict["HistoPath"], args, wp)
    job_block["Label"] = fill_line(jobdict["Label"], args, wp)
    job_block["OutputDir"] = fill_line(jobdict["OutputDir"], args, wp)
    return job_block


def fill_fit_block(fitdict, args):
    """read the fit block settings and write to final config"""
    fit_block = fitdict.copy()

    pois = ",".join(_build_poi_items(args))
    if getattr(args, 'do_lhscan', True):
        fit_block["doLHscan"] = pois
    else:
        # Comment out the LH scan line in the generated config by prefixing
        # the key with '#'. The writer will emit this as a commented line.
        fit_block["#doLHscan"] = pois
    return fit_block

def fill_region_block(dict_list, args):
    """read the region block settings
    and fill fit parameter values"""

    jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    Zll_enhanced_list = []
    for reg_dic in dict_list:
        if "B_ENHANCED" in reg_dic["Region"]:
            b_enhanced_list.append(reg_dic)
        elif "Zll_ENHANCED" in reg_dic["Region"]:
            Zll_enhanced_list.append(reg_dic)
        else:
            # PCBT-only: only include the PCBt-style c/l-enhanced regions
            if "CL_ENHANCED_2B" in reg_dic["Region"]:
                lc_enhanced_list.append(reg_dic)

    wps = args.working_points["wp"]

    regions_list = []
    # b-enhanced loop
    for key, value in jet_pt.items():
        for reg_dic in b_enhanced_list:
            b_reg_dic = b_enhanced_region_filler(args, value, reg_dic, wps)
            if isinstance(b_reg_dic, list):
                for reg in b_reg_dic:
                    regions_list.append(reg)
            else:
                regions_list.append(b_reg_dic)
    # Zll-enhanced loop            
    for key, value in jet_pt.items():
        for reg_dic in Zll_enhanced_list:
            Zll_reg_dic = Zll_enhanced_region_filler(args, value, reg_dic, wps)
            if isinstance(Zll_reg_dic, list):
                for reg in Zll_reg_dic:
                    regions_list.append(reg)
            else:
                regions_list.append(Zll_reg_dic)

    # cl-enhanced permutations
    for pT_perm in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        for reg_dic in lc_enhanced_list:
            cl_reg_dic = cl_enhanced_region_filler(args, jet_pt, pT_perm, reg_dic, wps)
            if isinstance(cl_reg_dic, list):
                for reg in cl_reg_dic:
                    regions_list.append(reg)
            else:
                regions_list.append(cl_reg_dic)

    regions_list.extend(split_region_blocks(args))
    return regions_list


def b_enhanced_region_filler(args, pTbin, reg_dic, wps):
    """return a b-enhanced region dictionary
    which is properly filled with PCBT settings"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"]     = fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"]    = fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)
    
    # PCBt: pass regions expand per WP; FAIL is the explicit untagged bin.
    if "FAIL" in filled_reg["Region"]:
        filled_reg["Region"] = fill_line_PCBT(filled_reg["Region"], args)
        filled_reg["Label"] = fill_line_PCBT(filled_reg["Label"], args)
        return filled_reg
    reg_list = []
    for wp in wps:
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp
        )
        filled_reg_pcbt["Label"] = fill_line_PCBT(
            filled_reg_pcbt["Label"], args, wp
        )
        reg_list.append(filled_reg_pcbt)
    return reg_list


def Zll_enhanced_region_filler(args, pTbin, reg_dic, wps):
    """return a Zll-enhanced region dictionary
    which is properly filled with PCBT settings"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"]     = fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"]    = fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)
    
    # PCBt: pass regions expand per WP; FAIL is the explicit untagged bin.
    if "FAIL" in filled_reg["Region"]:
        filled_reg["Region"] = fill_line_PCBT(filled_reg["Region"], args)
        filled_reg["Label"] = fill_line_PCBT(filled_reg["Label"], args)
        return filled_reg
    reg_list = []
    for wp in wps:
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp
        )
        filled_reg_pcbt["Label"] = fill_line_PCBT(
            filled_reg_pcbt["Label"], args, wp
        )
        reg_list.append(filled_reg_pcbt)
    return reg_list

def cl_enhanced_region_filler(args, pTbin, pT_perm, reg_dic, wps):
    """return a c/l-enhanced region dictionary
    which is properly filled with PCBT settings"""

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
    filled_reg["DataType"] = fill_line(filled_reg["DataType"], args)

    reg_list = []
    all_bins = wps.copy()
    all_bins.append("100")

    for wp_perm in itertools.product(all_bins, repeat=2):
        wp1, wp2 = str(wp_perm[0]), str(wp_perm[1])

        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp1=wp1, wp2=wp2
        )
        filled_reg_pcbt["Label"] = filled_reg_pcbt["Label"].replace(
            "2 b-tagged", f"{wp1}_{wp2}"
        )

        filled_reg_pcbt["Binning"] = cl_enhanced_sv_mass_binning(wp1, wp2)

        reg_list.append(filled_reg_pcbt)

    return reg_list


def electron_split_suffixes(args):
    """Return enabled electron passPCBTWP100 split suffixes."""
    suffixes = []
    if getattr(args, "enable_electron_mlb_splits", False):
        mode = getattr(args, "electron_mlb_split_mode", "none")
        if mode == "low_high":
            suffixes.extend(["mLB_low", "mLB_high"])
        elif mode == "four_bin":
            suffixes.extend(["mLB_0_60", "mLB_60_100", "mLB_100_150", "mLB_150_inf"])
    if getattr(args, "enable_electron_mult3_splits", False):
        mode = getattr(args, "electron_mult3_split_mode", "none")
        if mode == "low_high":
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


def muon_gn2_split_specs(args):
    """Deprecated single-side GN2 diagnostic splits.

    Fit-ready muon split regions use `muon_65wp_gn2_split_specs`, preserving
    pair flavour and the original PCBTWP naming convention.
    """
    return []


def muon_65wp_gn2_split_specs(args):
    """Return enabled pair-preserving 65WP raw-GN2 split specs.

    Each spec is `(w1_wp, w2_wp, gn2_state, pair_flavour)`.  The 65WP side
    is split using the corresponding raw GN2 probe alias in FastFrames.
    """
    return region_splits.muon_65wp_gn2_specs(
        getattr(args, "enable_muon_65wp_gn2_splits", False),
        getattr(args, "muon_65wp_split_wps", []) or [],
    )


def split_region_blocks(args):
    regions = []
    data_type = "ASIMOV" if _is_asimov(args) else "DATA"
    if getattr(args, "has_ttbar_sl_samples", False):
        for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
            for suffix in electron_split_suffixes(args):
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
        for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
            seen_muon_split_regions = set()
            for w1_wp, w2_wp, gn2_state, _pair in muon_65wp_gn2_split_specs(args):
                # Keep the TREx region pT suffix convention aligned with the
                # existing CL-enhanced W1/W2 region expansion.
                for w1_pt, w2_pt in _w_probe_pt_pairs_from_args(args):
                    if w1_pt[0] != bin_lo or w1_pt[1] != bin_hi:
                        continue
                    region_name = region_splits.trex_muon_region_name(
                        w1_wp, w2_wp, gn2_state, w1_pt, w2_pt
                    )
                    if region_name in seen_muon_split_regions:
                        continue
                    seen_muon_split_regions.add(region_name)
                    regions.append(
                        {
                            "Region": region_name,
                            "Type": "SIGNAL",
                            "Label": (
                                f"c/l-enh. PCBT{w1_wp}/PCBT{w2_wp} {gn2_state}, "
                                f"W1 [{w1_pt[0]}-{w1_pt[1]}] GeV, "
                                f"W2 [{w2_pt[0]}-{w2_pt[1]}] GeV"
                            ),
                            "VariableTitle": "SV Mass [a.u.]",
                            "LogScale": True,
                            "Binning": "-1000,0,2000,6000",
                            "DataType": data_type,
                        }
                    )
    return regions


def _electron_split_histoname(args, suffix, flavour, bin_lo, bin_hi):
    base = f"Electron_basic_final_{args.reco_alg}_B_passPCBTWP100_{suffix}"
    region = f"{base}_{flavour}" if flavour else base
    return (
        f"pTSplits/{region}/"
        f"jet_bLep_HyPER_SV_mass_pt{bin_lo}to{bin_hi}_{region}"
    )


def _muon_split_histoname(args, base, state, side, flavour):
    region = f"Muon_basic_final_{args.reco_alg}_B_passPCBTWP100_{base}_{state}_{side}{flavour}"
    variable = f"jet_{side}_{args.reco_alg}_SV_mass"
    return f"NOSYS/{region}/{variable}_{region}"


def _muon_65wp_gn2_histoname(args, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt):
    return region_splits.muon_histoname(
        args.reco_alg, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt
    )


def split_sample_blocks(args):
    samples = []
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
                        "HistoFiles": fill_line("{MCsamples}", args),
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
                    "HistoFiles": fill_line("{data}", args),
                    "Title": "data",
                    "HistoNames": _electron_split_histoname(args, suffix, "", bin_lo, bin_hi),
                    "Regions": region_name,
                }
            )

    colour = {"b": 41, "c": 38, "l": 50}
    for w1_wp, w2_wp, gn2_state, pair in muon_65wp_gn2_split_specs(args):
        for w1_pt, w2_pt in _w_probe_pt_pairs_from_args(args):
            region_name = region_splits.trex_muon_region_name(
                w1_wp, w2_wp, gn2_state, w1_pt, w2_pt
            )
            sample_name = _muon_65wp_gn2_sample_name(w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt)
            dominant = "b" if "b" in pair else "c" if "c" in pair else "l"
            samples.append(
                {
                    "Sample": sample_name,
                    "Type": "BACKGROUND",
                    "HistoFiles": fill_line("{MCsamples}", args),
                    "Title": f"{pair} PCBT{w1_wp}/PCBT{w2_wp} {gn2_state}",
                    "HistoNames": _muon_65wp_gn2_histoname(args, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt),
                    "FillColor": colour[dominant],
                    "LineColor": colour[dominant],
                    "Regions": region_name,
                }
            )
    return samples



def fill_sample_block(dict_list, args, wp="90"):
    """read the sample block settings and write to final config"""

    jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    Zll_enhanced_list =[]
    for samp_dic in dict_list:
        if "clenh_" in samp_dic["Sample"]:
            # PCBT-only: only include 2B PCBt c/l-enhanced samples
            if "clenh_2B_" in samp_dic["Sample"]:
                lc_enhanced_list.append(samp_dic)
        elif "Zllenh_" in samp_dic["Sample"]:
            Zll_enhanced_list.append(samp_dic)
        else:
            b_enhanced_list.append(samp_dic)

    samples_list = []
    # b-enhanced loop
    for key, value in jet_pt.items():
        for samp_dic in b_enhanced_list:
            b_samp_dic = b_enhanced_sample_filler(args, value, samp_dic, wp)
            if isinstance(b_samp_dic, list):
                samples_list.extend(b_samp_dic)
            else:
                samples_list.append(b_samp_dic)
    # Zll-enhanced loop
    for key, value in jet_pt.items():
        for samp_dic in Zll_enhanced_list:
            Zll_samp_dic = b_enhanced_sample_filler(args, value, samp_dic, wp) #b_enhanced sample filler should work here
            if isinstance(Zll_samp_dic, list):
                samples_list.extend(Zll_samp_dic)
            else:
                samples_list.append(Zll_samp_dic)

    # cl-enhanced permutations
    for pT_perm in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        for samp_dic in lc_enhanced_list:
            cl_samp_dic = cl_enhanced_sample_filler(args, jet_pt, pT_perm, samp_dic, wp)
            if isinstance(cl_samp_dic, list):
                for samp in cl_samp_dic:
                    samples_list.append(samp)
            else:
                samples_list.append(cl_samp_dic)
    samples_list.extend(split_sample_blocks(args))
    return samples_list


def b_enhanced_sample_filler(args, pTbin, samp_dic, wp):
    """return a sample for b-enhanced reg dictionary
    which is properly filled with PCBT settings"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = fill_pt_range(samp_dic["Sample"], bin_lo, bin_hi)
    filled_samp["Title"] = fill_pt_range(samp_dic["Title"], bin_lo, bin_hi)
    filled_samp["Regions"] = fill_pt_range(samp_dic["Regions"], bin_lo, bin_hi)
    filled_samp["HistoNames"] = fill_pt_range(samp_dic["HistoNames"], bin_lo, bin_hi)

    # PCBT-only sample filling. Pass samples are expanded per tight WP.
    # FAIL samples are the untagged bin and read the PCBTWP100 pass histograms
    # directly; there is no intermediate failPCBTWP90 -> passPCBTWP100 remap.
    if "fail" in filled_samp["Sample"]:
        fail_wp = get_fail_region_wp()
        filled_samp["Regions"] = fill_line_PCBT(filled_samp["Regions"], args)
        histo_name = fill_line(filled_samp["HistoNames"], args, fail_wp)
        histo_name = _fail_histoname_to_untagged_pass(histo_name)
        filled_samp["HistoNames"] = fill_line_PCBT(histo_name, args, fail_wp)
        filled_samp["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, fail_wp)
        return filled_samp
    samp_list = []
    for wpi in wps:
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = filled_samp_pcbt["Sample"].replace("pass", f"pass_pcbt{wpi}")
        filled_samp_pcbt["Regions"] = fill_line_PCBT(filled_samp_pcbt["Regions"], args, wpi)
        filled_samp_pcbt["HistoNames"] = fill_line(filled_samp_pcbt["HistoNames"], args, wpi)
        filled_samp_pcbt["HistoNames"] = fill_line_PCBT(filled_samp_pcbt["HistoNames"], args)
        filled_samp_pcbt["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, wpi)
        samp_list.append(filled_samp_pcbt)
    return samp_list
#can just use the same fn as b_enhanced sample filler for Zll here
def cl_enhanced_sv_mass_binning(wp1: str, wp2: str) -> str:
    if str(wp1) == "100" or str(wp2) == "100":
        return "-1000,0,10000,26000"
    return "-1000,26000"


def cl_enhanced_sample_filler(args, pTbin, pT_perm, samp_dic, wp):
    """return a sample for c/l-enhanced reg dictionary
    which is properly filled with PCBT settings"""

    ptW1_lo = str(pTbin[pT_perm[1]][0])
    ptW1_hi = str(pTbin[pT_perm[1]][1])
    ptW2_lo = str(pTbin[pT_perm[0]][0])
    ptW2_hi = str(pTbin[pT_perm[0]][1])

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = (
        f"{filled_samp['Sample']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )
    filled_samp["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, wp)

    pt_suff = f"_ptW1_{ptW1_lo}to{ptW1_hi}_ptW2_{ptW2_lo}to{ptW2_hi}"

    filled_samp["HistoNames"] = filled_samp["HistoNames"].replace(
        "SV_mass", f"SV_mass{pt_suff}"
    )
    filled_samp["HistoNames"] = fill_line(filled_samp["HistoNames"], args, wp)
    filled_samp["Regions"] = (
        f"{filled_samp['Regions']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )

    samp_list = []
    all_bins = wps.copy()
    all_bins.append("100")

    for wp_perm in itertools.product(all_bins, repeat=2):
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = fill_line_PCBT(
            filled_samp_pcbt["Sample"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        filled_samp_pcbt["Regions"] = fill_line_PCBT(
            filled_samp_pcbt["Regions"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        filled_samp_pcbt["HistoNames"] = fill_line_PCBT(
            filled_samp_pcbt["HistoNames"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        samp_list.append(filled_samp_pcbt)

    return samp_list

def fill_normfa_block_pcbt(dict_list, args):
    """read the norm factor block settings
    for the PCTB fit and write to final config"""

    jet_pt = args.jet_pt

    SF_list = []
    SquareSF_list = []
    AntiSF_list = []
    SquareAntiSF_list = []
    for norm_dic in dict_list:
        if norm_dic["NormFactor"].startswith("SF"):
            SF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("SquaredSF"):
            SquareSF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("SquaredAntiSF"):
            SquareAntiSF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("Anti"):
            AntiSF_list.append(norm_dic)
        else:
            fail(f"NormFactor named {norm_dic['NormFactor']} format not allowed")

    wps = args.working_points["wp"]

    normfa_list = []
    # here we deal with the SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SF")[2]
            created_blocks_by_name = {}
            for wp in wps:
                filled_normfactor_pcbt = filled_normfactor.copy()
                wp_param = _pcbt_wp_for_sf_param(args, jet_flavour, wp)
                normfactor_name = (
                    f"{filled_normfactor_pcbt['NormFactor']}_pcbt{wp_param}_{bin_lo}_{bin_hi}"
                )
                samples_list = filled_normfactor_pcbt["Samples"]
                filled_sample_list = pt_binned_samples_list(
                    args,
                    "SF",
                    jet_pt,
                    samples_list,
                    jet_flavour,
                    bin_lo,
                    bin_hi,
                    wp,
                )
                # If multiple WP bins map onto the same parameter name (e.g. merged light 65/70),
                # attach all relevant samples to the first created NormFactor block instead of
                # defining the same NormFactor twice.
                if normfactor_name in created_blocks_by_name:
                    existing_block = created_blocks_by_name[normfactor_name]
                    existing_block["Samples"] = _merge_samples_value(
                        existing_block.get("Samples"), filled_sample_list
                    )
                    continue

                # Default behaviour for other flavours / WPs
                filled_normfactor_pcbt["NormFactor"] = normfactor_name
                filled_normfactor_pcbt["Samples"] = filled_sample_list
                # Optional explicit constraint for the 65-0 light SF. This is
                # independent of the tail-bin merge; when the bins are merged,
                # no distinct SFl_65_0 parameter is emitted to constrain.
                if not (getattr(args, "merge_SFl_65_70_PCBT", False) and jet_flavour == "l" and wp == "65"):
                    if (
                        jet_flavour == "l"
                        and wp == "65"
                        and getattr(args, "fix_SFl_65_0_to_one", False)
                    ):
                        filled_normfactor_pcbt["Max"] = 1
                        filled_normfactor_pcbt["Min"] = 1

                filled_normfactor_pcbt.update(
                    _sf_parameter_update(
                        args,
                        jet_flavour,
                        lambda: _get_cdi_sf_value(args, jet_flavour, wp, bin_lo, bin_hi),
                        lambda: _truth_sf_ratio_pcbt(args, jet_flavour, wp, bin_lo, bin_hi),
                    )
                )
                
                normfa_list.append(filled_normfactor_pcbt)
                created_blocks_by_name[normfactor_name] = filled_normfactor_pcbt
                # NOTE: merged per-flavour Norm_cl blocks are handled later
                # in the per-flavor normalization sections. Do not create
                # Norm_cl_pcbt* blocks here to avoid duplicate / partial
                # sample lists.

    # here we deal with the Anti SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in AntiSF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("AntiSF")[2]
            filled_normfactor["NormFactor"] = (
                f"{filled_normfactor['NormFactor']}_{bin_lo}_{bin_hi}"
            )
            samples_list = filled_normfactor["Samples"]
            filled_sample_list = pt_binned_samples_list(
                args,
                "AntiSF",
                jet_pt,
                samples_list,
                jet_flavour,
                bin_lo,
                bin_hi,
            )
            filled_normfactor["Samples"] = filled_sample_list
            AntiSF_PCBT = get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi)
            # If user requested fixing heavy-flavour SFs to CDI, evaluate
            # the AntiSF expression numerically using CDI SF values and
            # emit a constant Nominal for the AntiSF block. This makes the
            # AntiSF a fixed number consistent with the CDI heavy-flavour SFs
            # (per-WP CDI if available; falls back to 1.0 where missing).
            # Keep AntiSF as an expression even when CDI-fix is requested.
            # The per-WP SF parameters (SFb/SFc) are fixed to CDI elsewhere,
            # so the expression will evaluate to the CDI-consistent AntiSF.
            # If user requested fixing heavy-flavour SFs to CDI, evaluate
            # the AntiSF expression numerically using per-WP CDI SF values
            # and emit a constant Nominal for the AntiSF block. Otherwise
            # keep the Expression template so the fit will evaluate it.
            sf_source = _sf_reference_source(args, jet_flavour)
            if sf_source == "cdi":
                try:
                    numerator = 1.0
                    pass_yields = {}
                    fail_wp = max([str(x) for x in wps], key=lambda x: int(x))
                    for wp in wps:
                        wp_str = str(wp)
                        n_pass_i, _ = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                            jet_flavour, args, wp_str, bin_lo, bin_hi
                        )
                        pass_yields[wp_str] = float(n_pass_i)
                    _, n_fail = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                        jet_flavour, args, fail_wp, bin_lo, bin_hi
                    )
                    denom = sum(float(v) for v in pass_yields.values()) + float(n_fail)
                    anti_eff = (float(n_fail) / denom) if denom > 0 else 1e-6
                    for wp in wps:
                        wp_str = str(wp)
                        coeff = (float(pass_yields.get(wp_str, 0.0)) / denom) if denom > 0 else 0.0
                        cdi_sf = _get_cdi_sf_value(args, jet_flavour, wp_str, bin_lo, bin_hi)
                        numerator -= float(cdi_sf) * coeff

                    if anti_eff <= 0:
                        print(
                            f"WARNING: anti_eff <= 0 while computing numeric AntiSF for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] (anti_eff={anti_eff}); using 1e-6"
                        )
                        anti_eff = 1e-6

                    antisf_val = numerator / float(anti_eff)
                    # Debug: log numeric AntiSF for verification
                    try:
                        print(
                            f"INFO: computed numeric AntiSF={antisf_val:.6f} for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] "
                            f"(numerator={numerator:.6f}, anti_eff={anti_eff:.6f})"
                        )
                    except Exception:
                        pass
                    # Keep the Expression for clarity while emitting a constant
                    filled_normfactor["Expression"] = AntiSF_PCBT
                    # Do not emit a numeric Nominal when fixed to CDI; keep only
                    # the Expression and mark the block as Constant for TREx.
                    filled_normfactor.pop("Nominal", None)
                    filled_normfactor["Constant"] = "TRUE"
                except Exception as exc:
                    print(f"WARNING: failed to compute numeric AntiSF for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] ({exc}); falling back to expression")
                    filled_normfactor["Expression"] = AntiSF_PCBT
                    # Still mark as Constant when the source SF is fixed.
                    filled_normfactor.pop("Nominal", None)
                    filled_normfactor["Constant"] = "TRUE"
                normfa_list.append(filled_normfactor)
            elif sf_source in ("constant", "one"):
                filled_normfactor["Expression"] = AntiSF_PCBT
                filled_normfactor.pop("Nominal", None)
                filled_normfactor["Constant"] = "TRUE"
                normfa_list.append(filled_normfactor)
            else:
                filled_normfactor["Expression"] = AntiSF_PCBT
                # Ensure Expression-based AntiSF is not marked as constant
                filled_normfactor.pop("Constant", None)
                normfa_list.append(filled_normfactor)

    # here we deal with the Square SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SquareSF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SquaredSF")[2]
            created_blocks_by_name = {}
            for wp in wps:
                filled_normfactor_pcbt = filled_normfactor.copy()
                wp_param = _pcbt_wp_for_sf_param(args, jet_flavour, wp)
                normfactor_name = (
                    f"{filled_normfactor_pcbt['NormFactor']}_pcbt{wp_param}_{bin_lo}_{bin_hi}"
                )
                samples_list = filled_normfactor_pcbt["Samples"]
                filled_normfactor_pcbt["Samples"] = (
                    f"{filled_normfactor_pcbt['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
                )
                filled_normfactor_pcbt["Samples"] = fill_line_PCBT(
                    filled_normfactor_pcbt["Samples"], args, wp1=wp, wp2=wp
                )
                if normfactor_name in created_blocks_by_name:
                    existing_block = created_blocks_by_name[normfactor_name]
                    existing_block["Samples"] = _merge_samples_value(
                        existing_block.get("Samples"), filled_normfactor_pcbt["Samples"]
                    )
                    continue

                filled_normfactor_pcbt["NormFactor"] = normfactor_name
                filled_normfactor_pcbt["Expression"] = fill_line(
                    filled_normfactor_pcbt["Expression"], args, wp, bin_lo, bin_hi
                )
                filled_normfactor_pcbt["Expression"] = filled_normfactor_pcbt[
                    "Expression"
                ].replace("SFb", f"SFb_pcbt{wp}_{bin_lo}_{bin_hi}")
                filled_normfactor_pcbt["Expression"] = filled_normfactor_pcbt[
                    "Expression"
                ].replace("SFc", f"SFc_pcbt{wp}_{bin_lo}_{bin_hi}")
                filled_normfactor_pcbt["Expression"] = filled_normfactor_pcbt[
                    "Expression"
                ].replace(
                    "SFl",
                    f"SFl_pcbt{_pcbt_wp_for_sf_param(args, 'l', wp)}_{bin_lo}_{bin_hi}",
                )
                normfa_list.append(filled_normfactor_pcbt)
                created_blocks_by_name[normfactor_name] = filled_normfactor_pcbt

    # here we deal with the Square AntiSF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SquareAntiSF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SquaredAntiSF")[2]
            filled_normfactor["NormFactor"] = (
                f"{filled_normfactor['NormFactor']}_{bin_lo}_{bin_hi}"
            )
            filled_normfactor["Samples"] = (
                f"{filled_normfactor['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
            )
            filled_normfactor["Samples"] = fill_line_PCBT(
                filled_normfactor["Samples"], args, wp1="100", wp2="100"
            )
            AntiSFSquared_PCBT = get_antiSF_pcbt(
                args, wps, jet_flavour, bin_lo, bin_hi, option=2
            )
            # If user requested fixing heavy-flavour SFs to CDI, compute the
            # numeric squared AntiSF and emit it as a constant. Otherwise
            # keep the expression template.
            sf_source = _sf_reference_source(args, jet_flavour)
            if sf_source == "cdi":
                try:
                    numerator = 1.0
                    pass_yields = {}
                    fail_wp = max([str(x) for x in wps], key=lambda x: int(x))
                    for wp in wps:
                        wp_str = str(wp)
                        n_pass_i, _ = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                            jet_flavour, args, wp_str, bin_lo, bin_hi
                        )
                        pass_yields[wp_str] = float(n_pass_i)
                    _, n_fail = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                        jet_flavour, args, fail_wp, bin_lo, bin_hi
                    )
                    denom = sum(float(v) for v in pass_yields.values()) + float(n_fail)
                    anti_eff = (float(n_fail) / denom) if denom > 0 else 1e-6
                    for wp in wps:
                        wp_str = str(wp)
                        coeff = (float(pass_yields.get(wp_str, 0.0)) / denom) if denom > 0 else 0.0
                        cdi_sf = _get_cdi_sf_value(args, jet_flavour, wp_str, bin_lo, bin_hi)
                        numerator -= float(cdi_sf) * coeff

                    if anti_eff <= 0:
                        print(
                            f"WARNING: anti_eff <= 0 while computing numeric SquaredAntiSF for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] (anti_eff={anti_eff}); using 1e-6"
                        )
                        anti_eff = 1e-6

                    antisf_val = numerator / float(anti_eff)
                    antisf_sq = float(antisf_val) * float(antisf_val)
                    # Debug: log numeric Squared AntiSF for verification
                    try:
                        print(
                            f"INFO: computed numeric SquaredAntiSF={antisf_sq:.6f} for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] "
                            f"(numerator={numerator:.6f}, anti_eff={anti_eff:.6f})"
                        )
                    except Exception:
                        pass
                    # Keep the Squared Expression for clarity while emitting a constant
                    filled_normfactor["Expression"] = AntiSFSquared_PCBT
                    # Do not emit a numeric Nominal for squared AntiSF when fixed
                    filled_normfactor.pop("Nominal", None)
                    filled_normfactor["Constant"] = "TRUE"
                except Exception as exc:
                    print(f"WARNING: failed to compute numeric SquaredAntiSF for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] ({exc}); falling back to expression")
                    filled_normfactor["Expression"] = AntiSFSquared_PCBT
                    # Still mark as Constant when the source SF is fixed.
                    filled_normfactor.pop("Nominal", None)
                    filled_normfactor["Constant"] = "TRUE"
                normfa_list.append(filled_normfactor)
            elif sf_source in ("constant", "one"):
                filled_normfactor["Expression"] = AntiSFSquared_PCBT
                filled_normfactor.pop("Nominal", None)
                filled_normfactor["Constant"] = "TRUE"
                normfa_list.append(filled_normfactor)
            else:
                filled_normfactor["Expression"] = AntiSFSquared_PCBT
                # Ensure SquaredAntiSF expression blocks are not marked constant
                filled_normfactor.pop("Constant", None)
                normfa_list.append(filled_normfactor)

    # ttbar SL simultaneous-calibration normalization factors.
    # These target only the electron b-lep-probe samples and muon W-probe
    # flavour-combination samples; they intentionally do not match Zll or data.
    args.ttbar_norm_truth_value = lambda norm_name: _ttbar_norm_truth_value(args, norm_name)
    normfa_list.extend(_build_ttbar_sl_norm_factors(args))

    has_zll_norms = _has_zll_normfactor_samples(args)
    if has_zll_norms:
        norm_blocks = _build_zll_ptbin_norm_factors(
            args,
            lambda flav, lo, hi: _per_flavor_total_yield_ratio(args, flav, lo, hi),
        )
        _append_logged_zll_norms(normfa_list, norm_blocks, "per-flavor pT-bin")
    return normfa_list


def get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi, option=1, yield_reader=None):
    """return string for antiSF expression
    in the case of a PCBT fit"""
    reader = yield_reader or antisf_policy.default_yield_reader
    return antisf_policy.build_antisf_expression(
        args, wps, jet_flavour, bin_lo, bin_hi, option=option, yield_reader=reader
    )



def pt_binned_samples_list(
    args, which_sf, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi, wp=""
):
    """check sample list associated to a norm factor
    return a list that accounts for flavour and pt of jet"""

    filled_sample_list = ""
    for samp in samples_list:
        if samp.startswith("clenh_"):
            if which_sf == "SF":
                # PCBt-only: handle 2B c/l-enhanced SF samples
                if samp.startswith("clenh_2B"):
                    mod_samp = two_dimension_flavour_SF(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
            if which_sf == "AntiSF":
                # PCBt-only: handle 1B antiSF samples mapped to 100 WP partner
                if samp.startswith("clenh_1B"):
                    mod_samp = two_dimension_flavour_AntiSF(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, "100"
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
        else:
            if "pass" in samp:
                samp = samp.replace("pass", f"pass_pcbt{wp}")
            entry = f"{samp}_{bin_lo}_{bin_hi}"
            filled_sample_list = f"{filled_sample_list},{entry}" if filled_sample_list else entry
            if which_sf == "AntiSF" and samp.endswith("_jets_fail") and electron_split_suffixes(args):
                split_entry = f"{samp}_split_*_{bin_lo}_{bin_hi}"
                filled_sample_list = f"{filled_sample_list},{split_entry}"
    split_samples = muon_65wp_gn2_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, wp
    )
    if split_samples:
        filled_sample_list = _merge_samples_value(filled_sample_list, split_samples)
    return filled_sample_list


def muon_65wp_gn2_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi, wp=""):
    """Samples for 65WP raw-GN2 split regions that inherit existing SF/AntiSF blocks."""
    if not getattr(args, "enable_muon_65wp_gn2_splits", False):
        return ""

    target_pt = (int(bin_lo), int(bin_hi))
    samples = []
    for w1_wp, w2_wp, gn2_state, pair in muon_65wp_gn2_split_specs(args):
        w1_flavour, w2_flavour = pair[0], pair[1]
        for w1_pt, w2_pt in _w_probe_pt_pairs_from_args(args):
            sample = _muon_65wp_gn2_sample_name(w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt)
            if (
                which_sf == "SF"
                and str(wp) == w1_wp
                and jet_flavour == w1_flavour
                and target_pt == w1_pt
            ):
                samples.append(sample)
            if (
                which_sf == "SF"
                and str(wp) == w2_wp
                and jet_flavour == w2_flavour
                and target_pt == w2_pt
            ):
                samples.append(sample)
            if (
                which_sf == "AntiSF"
                and w1_wp == get_fail_region_wp()
                and jet_flavour == w1_flavour
                and target_pt == w1_pt
            ):
                samples.append(sample)
            if (
                which_sf == "AntiSF"
                and w2_wp == get_fail_region_wp()
                and jet_flavour == w2_flavour
                and target_pt == w2_pt
            ):
                samples.append(sample)
    return ", ".join(_dedupe_preserve_order(samples))


def attach_wps_pcbt_perms(
    args, perm_samples, samp, pt_perms, wp, which_jet, same_flav_pcbt=False
):
    """If Cumulative fit it will add to the sample list samp attaching the pt bins
    permutations string. If PCBT it will add all the WP permutations allowed"""

    samples_string = perm_samples
    # PCBT-only: attach all WP permutations (including the virtual '100' bin)
    wps = args.working_points["wp"]
    all_bins = wps.copy()
    all_bins.append("100")
    for wpi in all_bins:
        if same_flav_pcbt is True and wp == wpi:
            continue
        samp_copy = f"{samp}"
        if which_jet == "first":
            samp_copy = fill_line_PCBT(samp_copy, args, wp1=wp, wp2=wpi)
        if which_jet == "second":
            samp_copy = fill_line_PCBT(samp_copy, args, wp1=wpi, wp2=wp)
        samples_string = samples_string + f"{samp_copy}_{pt_perms},"

    return samples_string


def two_dimension_flavour_SF(args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp=""):
    """check is flavour couple is ff, fxf or ffx"""
    samp_split = samp.split("_")
    flav_couple = samp_split[2]
    flav_match = [
        index for index, character in enumerate(flav_couple) if character == jet_flavour
    ]
    perm_samples = ""

    # this can be bl, bc, cb, cl, lb, lc
    if len(flav_couple) == 2 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for key, value in jet_pt.items():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "first"
                )
        if flav_match[0] == 1:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "second"
                )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo < value[0]:
                continue
            pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
            perm_samples = attach_wps_pcbt_perms(
                args,
                perm_samples,
                samp,
                pt_perms,
                wp,
                "first",
                same_flav_pcbt=True,
            )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if value[0] < bin_lo:
                continue
            pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
            perm_samples = attach_wps_pcbt_perms(
                args,
                perm_samples,
                samp,
                pt_perms,
                wp,
                "second",
                same_flav_pcbt=True,
            )

    # this can be bxl, blx, bxc, bcx, cxb, cbx, cxl, clx, lxb, lbx, lxc, lcx
    # position of x does not matter, only one solution
    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for key, value in jet_pt.items():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "first"
                )
        if flav_match[0] == 1:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "second"
                )

    ##bxb, bbx, cxc, ccx, lxl, llx
    # x position can either be 1 or 2
    # moreover its position is targe flavour+1
    if len(flav_couple) == 3 and len(flav_match) == 2:
        x_position = flav_couple.index("x")
        for match in flav_match:
            if x_position == match + 1 and match == 0:
                for key, value in jet_pt.items():
                    if bin_lo < value[0]:
                        continue
                    pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                    perm_samples = attach_wps_pcbt_perms(
                        args, perm_samples, samp, pt_perms, wp, "first"
                    )
            if x_position == match + 1 and match == 1:
                for key, value in jet_pt.items():
                    if value[0] < bin_lo:
                        continue
                    pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                    perm_samples = attach_wps_pcbt_perms(
                        args, perm_samples, samp, pt_perms, wp, "second"
                    )

    return perm_samples


def two_dimension_flavour_AntiSF(
    args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp=""
):
    """check is flavour couple is ff, fxf or ffx"""
    samp_split = samp.split("_")
    flav_couple = samp_split[2]
    flav_match = [
        index for index, character in enumerate(flav_couple) if character == jet_flavour
    ]
    perm_samples = ""

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo == value[0]:
                continue
            if bin_lo < value[0]:
                continue
            pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
            perm_samples = attach_wps_pcbt_perms(
                args, perm_samples, samp, pt_perms, wp, "first"
            )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo == value[0]:
                continue
            if value[0] < bin_lo:
                continue
            pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
            perm_samples = attach_wps_pcbt_perms(
                args, perm_samples, samp, pt_perms, wp, "second"
            )

    # this can be bxl, blx, bxc, bcx, cxb, cbx, cxl, clx, lxb, lbx, lxc, lcx
    # position of jet that failed tagging is either 0 or 2
    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for key, value in jet_pt.items():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "first"
                )
        if flav_match[0] == 2:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "second"
                )

    ##bxb, bbx, cxc, ccx, lxl, llx
    # x position can either be 1 or 2
    # moreover its position is targe flavour+1
    if len(flav_couple) == 3 and len(flav_match) == 2:
        x_position = flav_couple.index("x")
        for match in flav_match:
            if x_position != match + 1 and match == 0:
                for key, value in jet_pt.items():
                    if bin_lo < value[0]:
                        continue
                    pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                    perm_samples = attach_wps_pcbt_perms(
                        args, perm_samples, samp, pt_perms, wp, "first"
                    )
            if x_position != match + 1 and match == 2:
                for key, value in jet_pt.items():
                    if value[0] < bin_lo:
                        continue
                    pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                    perm_samples = attach_wps_pcbt_perms(
                        args, perm_samples, samp, pt_perms, wp, "second"
                    )

    return perm_samples


def fill_pt_range(line, bin_lo, bin_hi):
    """replace low and hig pt values"""
    if "{Bin_lo}" in line:
        line = line.replace("{Bin_lo}", str(bin_lo))
    if "{Bin_hi}" in line:
        line = line.replace("{Bin_hi}", str(bin_hi))
    return line


def fill_line(line, args, wp=90, bin_lo=-99, bin_hi=-99):
    """replace WP, input and output dir with arguments values"""
    #print("ARGS.SAMPLES AT FILL TIME:", args.samples)

    if "{RECOALG}" in line:
        line = line.replace("{RECOALG}", args.reco_alg)
    if "{WP}" in line:
        line = line.replace("{WP}", wp)
    if "{input_dir}" in line:
        line = line.replace("{input_dir}", args.input_dir)
        line = line.replace("all", "splitByPt")
    if "{fit_dir}" in line:
        line = line.replace("{fit_dir}", args.fit_dir)
    if "{EFFMCB}" in line:
        effmc, _ = effmc_utils.get_mc_eff_pt_sim("b", args, wp, bin_lo, bin_hi)
        line = line.replace("{EFFMCB}", effmc)
    if "{EFFMCC}" in line:
        effmc, _ = effmc_utils.get_mc_eff_pt_sim("c", args, wp, bin_lo, bin_hi)
        line = line.replace("{EFFMCC}", effmc)
    if "{EFFMCL}" in line:
        effmc, _ = effmc_utils.get_mc_eff_pt_sim("l", args, wp, bin_lo, bin_hi)
        line = line.replace("{EFFMCL}", effmc)
            
    if "{MCsamples}" in line:
        line = line.replace(
            "{MCsamples}",
            samples_utils.ttbar_prediction_samples(args),
        )
        
    if "{Zll_MCsamples}" in line:
        line = line.replace(
            "{Zll_MCsamples}",
            samples_utils.zll_prediction_samples(args),
        )

    if "{Zll_Z_jets_only}" in line:
        line = line.replace(
            "{Zll_Z_jets_only}",
            samples_utils.zll_prediction_zjets_samples(args),
        )

    if "{Zll_other_bkg}" in line:
        line = line.replace(
            "{Zll_other_bkg}",
            samples_utils.zll_prediction_background_samples(args),
        )

    if "{data}" in line:
        line = line.replace("{data}", samples_utils.ttbar_data_samples(args))
    if "{alt_MC}" in line:
        line = line.replace("{alt_MC}", samples_utils.ttbar_data_samples(args))
            
    if "{Zll_data}" in line:
        line = line.replace("{Zll_data}", samples_utils.zll_data_samples(args))
    if "{Zll_fake_data}" in line:
        line = line.replace("{Zll_fake_data}", samples_utils.zll_data_samples(args))
        
    if "{data_type}" in line:
        if _is_asimov(args):
            line = line.replace("{data_type}", "ASIMOV")
        else:
            line = line.replace("{data_type}", "DATA")
    return line


def fill_line_PCBT(line, args, wp="90", wp1="-99", wp2="-99"):
    """special replacement conditions that only apply to PCBT"""

    if "PASS" in line:
        line = line.replace("PASS", f"PASSPCBT{wp}")
    if "FAIL" in line:
        line = line.replace("FAIL", get_fail_region_name())
    if "anti-tagged" in line:
        line = line.replace("anti-tagged", "inclusive WP90 fail")
    elif "tagged" in line:
        line = line.replace("tagged", f"tagged PCBT{wp}")
    if "passWP" in line:
        line = line.replace("passWP", "passPCBTWP")
    if "failWP" in line:
        line = line.replace("failWP", "failPCBTWP")
    if "CL_ENHANCED_2B" in line:
        line = line.replace("CL_ENHANCED_2B", f"CL_ENHANCED_PCBT{wp1}_PCBT{wp2}")
    if "clenh_0B" in line:
        line = line.replace("clenh_0B", f"clenh_PCBT{wp1}_PCBT{wp2}")
    if "clenh_1B" in line:
        line = line.replace("clenh_1B", f"clenh_PCBT{wp1}_PCBT{wp2}")
        line = line.replace("x", "")
    if "clenh_2B" in line:
        line = line.replace("clenh_2B", f"clenh_PCBT{wp1}_PCBT{wp2}")
    if "2bTWP90" in line:
        line = line.replace("2bTWP90", f"PCBTWP{wp1}_PCBTWP{wp2}")
    return line
