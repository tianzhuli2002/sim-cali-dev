from messages import fail
import config_tools.samples_utils as samples_utils
import config_tools.effmc_utils as effmc_utils
import itertools
import re
import os
import copy


def _dedupe_preserve_order(items):
    seen = set()
    out = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        out.append(item)
    return out


def _pt_pairs_from_args(args):
    """Return ordered (lo, hi) pT pairs from args.jet_pt.

    Supports both explicit bin pairs and nested lists of pairs.
    """

    pt_pairs = []
    jet_pt = getattr(args, "jet_pt", {}) or {}
    for key in jet_pt:
        values = jet_pt[key]
        if not values:
            continue
        if isinstance(values[0], list):
            for pair in values:
                if len(pair) >= 2:
                    pt_pairs.append((pair[0], pair[1]))
        elif len(values) >= 2:
            pt_pairs.append((values[0], values[1]))

    if not pt_pairs:
        pt_pairs = [(20, 300)]
    return pt_pairs


def _pcbt_wp_for_sf_param(args, jet_flavour: str, wp: str) -> str:
    """Map a PCBT WP bin to the SF parameter WP label.

    If enabled, merges the two loosest PCBT light-jet bins (70-65% and 65-0%)
    onto a single parameter (use the 70 label).
    """

    if (
        getattr(args, "doPCBT", False)
        and getattr(args, "merge_SFl_65_70_PCBT", False)
        and jet_flavour == "l"
        and wp in ("70", "65")
    ):
        return "70"
    return wp


def _should_float_flavour(args, flavour: str) -> bool:
    """Decide whether a flavour's normalization should be floated.

    Behavior:
    - If `args.float_flavour_norms_list` is a non-empty list, float only flavours
      present in that list.
    - Otherwise fall back to the legacy boolean `args.float_flavour_norms`.
    """
    # Prefer explicit list when provided
    lst = getattr(args, "float_flavour_norms_list", None)
    if lst:
        try:
            return str(flavour) in [s.strip() for s in lst]
        except Exception:
            return False
    return getattr(args, "float_flavour_norms", False)


def _should_float_merged_cl(args) -> bool:
    """Return True if merged c+l Norm_cl should be floated (if either c or l is floated)."""
    return _should_float_flavour(args, "c") or _should_float_flavour(args, "l")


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


def _as_trex_histofile_stem(file_value: str) -> str:
    """Convert a user-provided ROOT file (path/URL/stem) into a TREx HistoFiles stem.

    With SplitHistoFiles=True, TRExFitter opens: HistoPath + "/" + HistoFiles + ".root".
    So we must return only the file stem (no directories, no trailing .root).
    """
    file_value = (file_value or "").strip()
    if not file_value:
        return ""

    if file_value.startswith("root://"):
        file_value = file_value.rsplit("/", 1)[-1]
    elif "/" in file_value:
        file_value = os.path.basename(file_value)

    if file_value.endswith(".root"):
        file_value = file_value[: -len(".root")]
    return file_value


_TRUTH_SF_CACHE = {}


def _truth_sf_ratio_pcbt(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    """Compute a truth SF ratio for Zll as eff_alt/eff_nom.

    Intended for closure tests where pseudo-data corresponds to an alternative
    Zll generator (currently Powheg) and the prediction is the nominal Zll.

    If the Powheg sample is not present in the settings sample list, this will
    temporarily add it for the purpose of computing the ratio.
    """

    cache_key = (
        getattr(args, "input_dir", ""),
        getattr(args, "samples", ""),
        getattr(args, "isRun2", False),
        getattr(args, "doPCBT", False),
        getattr(args, "reco_alg", ""),
        flavour,
        wp,
        int(bin_lo),
        int(bin_hi),
    )
    if cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[cache_key]

    args_eff = copy.copy(args)
    samples_raw = getattr(args_eff, "samples", "") or ""
    tokens = [s.strip() for s in samples_raw.split(",") if s.strip()]

    # If requested, restrict truth-SF computation to Z+jets only.
    if getattr(args_eff, "truth_zjets_only", False):
        tokens = [s for s in tokens if "Zll_Z_jets" in s]

    # Ensure nominal and Powheg variants are available for the ratio.
    # This is intentionally conservative (only touches Zll Z+jets tokens).
    if not any("Zll_Z_jets" in s for s in tokens):
        tokens.append("Zll_Z_jets")
    if not any("Zll_Z_jets_Powheg" in s for s in tokens):
        tokens.append("Zll_Z_jets_Powheg")

    args_eff.samples = ",".join(_dedupe_preserve_order(tokens))

    try:
        eff_nom_str, _ = effmc_utils.get_mc_eff_pt_sim(
            flavour, args_eff, wp, bin_lo, bin_hi, zll_alt=False
        )
        eff_alt_str, _ = effmc_utils.get_mc_eff_pt_sim(
            flavour, args_eff, wp, bin_lo, bin_hi, zll_alt=True
        )
        eff_nom = float(eff_nom_str)
        eff_alt = float(eff_alt_str)
        if eff_nom <= 0:
            raise ZeroDivisionError("Nominal efficiency is <= 0")
        ratio = eff_alt / eff_nom
    except Exception as exc:
        # Keep generator robust; if truth SF can't be computed,
        # fall back to 1.0 and let the user proceed.
        print(
            f"WARNING: failed to compute truth SF ratio for flavour='{flavour}', WP='{wp}', "
            f"pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0

    _TRUTH_SF_CACHE[cache_key] = ratio
    return ratio


def _global_norm_yield_ratio(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    """Compute a global normalization factor as the yield ratio of events passing WP.
    
    This is pass_events_alt / pass_events_nom (not efficiency, just raw event counts).
    If flavour=='all', computes the total yield across b, c, and l flavors combined.
    Used to scale the overall prediction to match the Powheg (alt) yield before
    per-WP SFs are applied.
    """
    
    yield_cache_key = (
        "yield",
        getattr(args, "input_dir", ""),
        getattr(args, "samples", ""),
        getattr(args, "isRun2", False),
        getattr(args, "doPCBT", False),
        getattr(args, "reco_alg", ""),
        flavour,
        wp,
        int(bin_lo),
        int(bin_hi),
    )
    if yield_cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[yield_cache_key]
    
    args_eff = copy.copy(args)
    samples_raw = getattr(args_eff, "samples", "") or ""
    tokens = [s.strip() for s in samples_raw.split(",") if s.strip()]
    
    # If requested, restrict computation to Z+jets only.
    if getattr(args_eff, "truth_zjets_only", False):
        tokens = [s for s in tokens if "Zll_Z_jets" in s]
    
    # Ensure nominal and Powheg variants are available
    if not any("Zll_Z_jets" in s for s in tokens):
        tokens.append("Zll_Z_jets")
    if not any("Zll_Z_jets_Powheg" in s for s in tokens):
        tokens.append("Zll_Z_jets_Powheg")
    
    args_eff.samples = ",".join(_dedupe_preserve_order(tokens))
    
    try:
        # Read histograms directly via ROOT
        import ROOT as root
        
        nom_file = root.TFile.Open(
            f"{args_eff.input_dir}/Zll_Z_jets_run2.root", "READ"
        )
        alt_file = root.TFile.Open(
            f"{args_eff.input_dir}/Zll_Z_jets_Powheg_run2.root", "READ"
        )
        
        if not nom_file or not alt_file:
            raise RuntimeError("Could not open input files for yield ratio")
        
        # If flavour=='all', sum over b, c, l; otherwise use single flavor
        flavors_to_sum = ['b', 'c', 'l'] if flavour == 'all' else [flavour]
        
        pass_nom_total = 0.0
        pass_alt_total = 0.0
        
        for flav in flavors_to_sum:
            # Build histogram name: NOSYS/Zll_basic_final_passPCBTWP{wp}_{flav}/jet1_pt_...
            pass_dir_name = f"Zll_basic_final_passPCBTWP{wp}_{flav}"
            pass_hist_name = f"jet1_pt_{pass_dir_name}"
            
            nom_pass_hist = nom_file.Get(f"NOSYS/{pass_dir_name}/{pass_hist_name}")
            alt_pass_hist = alt_file.Get(f"NOSYS/{pass_dir_name}/{pass_hist_name}")
            
            if not nom_pass_hist or not alt_pass_hist:
                raise RuntimeError(f"Could not find histograms: NOSYS/{pass_dir_name}/{pass_hist_name}")
            
            bin_lo_idx = nom_pass_hist.FindBin(bin_lo)
            bin_hi_idx = nom_pass_hist.FindBin(bin_hi)
            
            pass_nom_total += nom_pass_hist.Integral(bin_lo_idx, bin_hi_idx)
            pass_alt_total += alt_pass_hist.Integral(bin_lo_idx, bin_hi_idx)
        
        if pass_nom_total <= 0:
            raise ZeroDivisionError("Nominal total pass events <= 0")
        
        ratio = pass_alt_total / pass_nom_total
        
        nom_file.Close()
        alt_file.Close()
        
    except Exception as exc:
        print(
            f"WARNING: failed to compute global norm yield ratio for flavour='{flavour}', WP='{wp}', "
            f"pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0
    
    _TRUTH_SF_CACHE[yield_cache_key] = ratio
    return ratio


def _per_flavor_total_yield_ratio(args, flavour: str, bin_lo: int, bin_hi: int) -> float:
    """Compute total yield ratio for a specific flavor (all events, not just passing a WP).
    
    This is total_events_alt / total_events_nom for the given flavor.
    Used for per-flavor normalization factors to account for flavor composition differences
    between Powheg and nominal.
    """
    
    total_yield_cache_key = (
        "total_yield",
        getattr(args, "input_dir", ""),
        flavour,
        int(bin_lo),
        int(bin_hi),
    )
    if total_yield_cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[total_yield_cache_key]
    
    try:
        import ROOT as root
        
        nom_file = root.TFile.Open(
            f"{args.input_dir}/Zll_Z_jets_run2.root", "READ"
        )
        alt_file = root.TFile.Open(
            f"{args.input_dir}/Zll_Z_jets_Powheg_run2.root", "READ"
        )
        
        if not nom_file or not alt_file:
            raise RuntimeError("Could not open input files for total yield ratio")
        
        # Get total histogram (before any WP selection): Zll_basic_final_{flav}
        basic_dir = f"Zll_basic_final_{flavour}"
        basic_hist = f"jet1_pt_{basic_dir}"
        
        nom_h = nom_file.Get(f"NOSYS/{basic_dir}/{basic_hist}")
        alt_h = alt_file.Get(f"NOSYS/{basic_dir}/{basic_hist}")
        
        if not nom_h or not alt_h:
            raise RuntimeError(f"Could not find total histograms: NOSYS/{basic_dir}/{basic_hist}")
        
        bin_lo_idx = nom_h.FindBin(bin_lo)
        bin_hi_idx = nom_h.FindBin(bin_hi)
        
        total_nom = nom_h.Integral(bin_lo_idx, bin_hi_idx)
        total_alt = alt_h.Integral(bin_lo_idx, bin_hi_idx)
        
        if total_nom <= 0:
            raise ZeroDivisionError(f"Nominal total events <= 0 for flavor {flavour}")
        
        ratio = total_alt / total_nom
        
        nom_file.Close()
        alt_file.Close()
        
    except Exception as exc:
        print(
            f"WARNING: failed to compute total yield ratio for flavour='{flavour}', "
            f"pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0
    
    _TRUTH_SF_CACHE[total_yield_cache_key] = ratio
    return ratio


def _per_flavor_nominal_yield(args, flavour: str, bin_lo: int, bin_hi: int, wp: str | None = None) -> float:
    """Return the nominal (baseline) total yield for a flavour in a pT range.

    If `wp` is provided, sum pass+fail histograms for that WP; otherwise use the
    total basic histogram for the flavour. Returns 0 on error.
    """
    try:
        import ROOT as root

        run_tag = "run2" if getattr(args, "isRun2", False) else "run3"
        nom_file = root.TFile.Open(f"{args.input_dir}/Zll_Z_jets_{run_tag}.root", "READ")
        if not nom_file:
            raise RuntimeError("Could not open nominal Zll file for yield lookup")

        bin_lo_idx = None
        bin_hi_idx = None
        total = 0.0

        if wp is None:
            basic_dir = f"Zll_basic_final_{flavour}"
            hist_name = f"jet1_pt_{basic_dir}"
            nom_h = nom_file.Get(f"NOSYS/{basic_dir}/{hist_name}")
            if not nom_h:
                raise RuntimeError(f"Could not find histogram NOSYS/{basic_dir}/{hist_name}")
            bin_lo_idx = nom_h.FindBin(bin_lo)
            bin_hi_idx = nom_h.FindBin(bin_hi)
            total = nom_h.Integral(bin_lo_idx, bin_hi_idx)
        else:
            pass_dir = f"Zll_basic_final_passPCBTWP{wp}_{flavour}"
            fail_dir = f"Zll_basic_final_failPCBTWP{wp}_{flavour}"
            pass_hist = f"jet1_pt_{pass_dir}"
            fail_hist = f"jet1_pt_{fail_dir}"
            nom_pass = nom_file.Get(f"NOSYS/{pass_dir}/{pass_hist}")
            nom_fail = nom_file.Get(f"NOSYS/{fail_dir}/{fail_hist}")
            if not nom_pass or not nom_fail:
                raise RuntimeError("Could not find pass/fail histograms for nominal yield lookup")
            bin_lo_idx = nom_pass.FindBin(bin_lo)
            bin_hi_idx = nom_pass.FindBin(bin_hi)
            total = nom_pass.Integral(bin_lo_idx, bin_hi_idx) + nom_fail.Integral(bin_lo_idx, bin_hi_idx)

        nom_file.Close()
        return float(total)
    except Exception:
        return 0.0


def _per_flavor_wp_yield_ratio(
    args, flavour: str, wp: str, bin_lo: int, bin_hi: int
) -> float:
    """Compute total yield ratio for a specific flavor and WP.

    This is (pass+fail)_alt / (pass+fail)_nom for the given flavor and WP.
    Used for per-flavor, per-WP normalization factors.
    """

    total_yield_cache_key = (
        "total_yield_wp",
        getattr(args, "input_dir", ""),
        flavour,
        str(wp),
        int(bin_lo),
        int(bin_hi),
    )
    if total_yield_cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[total_yield_cache_key]

    try:
        import ROOT as root

        run_tag = "run2" if getattr(args, "isRun2", False) else "run3"
        nom_file = root.TFile.Open(
            f"{args.input_dir}/Zll_Z_jets_{run_tag}.root", "READ"
        )
        alt_file = root.TFile.Open(
            f"{args.input_dir}/Zll_Z_jets_Powheg_{run_tag}.root", "READ"
        )

        if not nom_file or not alt_file:
            raise RuntimeError("Could not open input files for per-WP total yield ratio")

        pass_dir = f"Zll_basic_final_passPCBTWP{wp}_{flavour}"
        fail_dir = f"Zll_basic_final_failPCBTWP{wp}_{flavour}"
        pass_hist = f"jet1_pt_{pass_dir}"
        fail_hist = f"jet1_pt_{fail_dir}"

        nom_pass = nom_file.Get(f"NOSYS/{pass_dir}/{pass_hist}")
        nom_fail = nom_file.Get(f"NOSYS/{fail_dir}/{fail_hist}")
        alt_pass = alt_file.Get(f"NOSYS/{pass_dir}/{pass_hist}")
        alt_fail = alt_file.Get(f"NOSYS/{fail_dir}/{fail_hist}")

        if not nom_pass or not nom_fail or not alt_pass or not alt_fail:
            raise RuntimeError(
                "Could not find pass/fail histograms for per-WP total yield ratio"
            )

        bin_lo_idx = nom_pass.FindBin(bin_lo)
        bin_hi_idx = nom_pass.FindBin(bin_hi)

        total_nom = (
            nom_pass.Integral(bin_lo_idx, bin_hi_idx)
            + nom_fail.Integral(bin_lo_idx, bin_hi_idx)
        )
        total_alt = (
            alt_pass.Integral(bin_lo_idx, bin_hi_idx)
            + alt_fail.Integral(bin_lo_idx, bin_hi_idx)
        )

        if total_nom <= 0:
            raise ZeroDivisionError(
                f"Nominal total events <= 0 for flavor {flavour}, WP {wp}"
            )

        ratio = total_alt / total_nom

        nom_file.Close()
        alt_file.Close()

    except Exception as exc:
        print(
            f"WARNING: failed to compute per-WP total yield ratio for flavour='{flavour}', "
            f"WP='{wp}', pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0

    _TRUTH_SF_CACHE[total_yield_cache_key] = ratio
    return ratio


def fill_job_block(jobdict, args, wp="90"):
    """read the job block settings and add the custom values
    and write into the final config"""
    job_block = jobdict.copy()

    # if PCBT WP then only one fit is needed
    if args.doPCBT is True:
        job_block["Job"] = job_block["Job"] + "_PCBT" + f"_{args.reco_alg}_{args.fit_name}"
        job_block["Job"] = job_block["Job"].replace("{WP}", "")
        if args.fitasimov is True:
            job_block["Job"] = job_block["Job"] + "_Asimov"
        elif args.fitherwig is True or args.fitPowheg is True:
            job_block["Job"] = job_block["Job"] + "_altMC"
        
        # POI must always be define so picking a safe one
        # loosest_wp = args.working_points["wp"][0]
        # jetpt = args.jet_pt
        # pt1 = str(jetpt["pt1"][0])
        # pt2 = str(jetpt["pt1"][1])
        # job_block["POI"] = f"SFb_pcbt{loosest_wp}_{pt1}_{pt2},SFl_pcbt{loosest_wp}_{pt1}_{pt2},SFc_pcbt{loosest_wp}_{pt1}_{pt2}"
        
        wps = args.working_points["wp"]

        # decide which flavours to include
        # adjust the condition to whatever actually encodes your POI choice
        if args.noSFc:
            flavours = ("b", "l")     # exclude c
        else:
            flavours = ("b", "l", "c")
        if args.fitLCali:
            flavours = ("l")

        # collect jet_pt entries like pt1, pt2, pt3, ... and sort by the number
        pt_items = []
        for k, v in args.jet_pt.items():
            m = re.fullmatch(r"pt(\d+)", k)
            pt_items.append((int(m.group(1)), v[0], v[1]))

        pt_items.sort(key=lambda x: x[0])

        poi_items = []
        for wp_i in wps:
            for _, pt_low, pt_high in pt_items:
                for flav in flavours:
                    wp_param = _pcbt_wp_for_sf_param(args, flav, wp_i)
                    poi_items.append(f"SF{flav}_pcbt{wp_param}_{pt_low}_{pt_high}")
        # Optionally include floated per-flavour normalization factors in POI
        if getattr(args, 'float_flavour_norms', False) or getattr(args, 'float_flavour_norms_list', []):
            norm_items = []
            # Per-WP per-pt norms
            if getattr(args, 'per_flavor_norm_wp', False):
                for wp_i in wps:
                    for _, pt_low, pt_high in pt_items:
                        if getattr(args, 'merge_cl_norms', False):
                            norm_items.append(f"Norm_b_pcbt{wp_i}_{pt_low}_{pt_high}")
                            norm_items.append(f"Norm_cl_pcbt{wp_i}_{pt_low}_{pt_high}")
                        else:
                            norm_items.append(f"Norm_b_pcbt{wp_i}_{pt_low}_{pt_high}")
                            norm_items.append(f"Norm_c_pcbt{wp_i}_{pt_low}_{pt_high}")
                            norm_items.append(f"Norm_l_pcbt{wp_i}_{pt_low}_{pt_high}")
            # Per-pT-bin norms
            elif getattr(args, 'per_flavor_norm_ptbins', False):
                for _, pt_low, pt_high in pt_items:
                    if getattr(args, 'merge_cl_norms', False):
                        norm_items.append(f"Norm_b_{pt_low}_{pt_high}")
                        norm_items.append(f"Norm_cl_{pt_low}_{pt_high}")
                    else:
                        norm_items.append(f"Norm_b_{pt_low}_{pt_high}")
                        norm_items.append(f"Norm_c_{pt_low}_{pt_high}")
                        norm_items.append(f"Norm_l_{pt_low}_{pt_high}")
            # Global per-flavour norms
            elif getattr(args, 'per_flavor_norm', False):
                if getattr(args, 'merge_cl_norms', False):
                    norm_items.append("Norm_b")
                    norm_items.append("Norm_cl")
                else:
                    norm_items.append("Norm_b")
                    norm_items.append("Norm_c")
                    norm_items.append("Norm_l")
            else:
                # Fall back to overall Norm. if nothing else requested
                norm_items.append("Norm.")

            # Prepend norms so they appear adjacent in correlation plots
            poi_items = norm_items + poi_items

        job_block["POI"] = ",".join(_dedupe_preserve_order(poi_items))

        job_block["RankingPOIName"] = job_block["POI"]

    # otherwise we run one fit for each wp
    else:
        job_block["Job"] = fill_line(jobdict["Job"], args, wp)

    if args.split is False:
        job_block["Job"] = job_block["Job"] + "_inclusive"

    job_block["HistoPath"] = fill_line(jobdict["HistoPath"], args, wp)
    job_block["Label"] = fill_line(jobdict["Label"], args, wp)
    job_block["OutputDir"] = fill_line(jobdict["OutputDir"], args, wp)
    return job_block


def fill_fit_block(fitdict, args):
    """read the fit block settings and write to final config"""
    fit_block = fitdict.copy()

    wps = args.working_points["wp"]

    # collect jet_pt entries like pt1, pt2, pt3, ... and sort by the number
    pt_items = []
    for k, v in args.jet_pt.items():
        m = re.fullmatch(r"pt(\d+)", k)
        pt_items.append((int(m.group(1)), v[0], v[1]))

    pt_items.sort(key=lambda x: x[0])  # sort by pt index

    if args.noSFc:
        flavs = ("b", "l")  # exclude c
    else:
        flavs = ("b", "l", "c")
        
    lhscan_items = []
    for wp_i in wps:
        for _, pt_low, pt_high in pt_items:
            for flav in flavs:
                wp_param = _pcbt_wp_for_sf_param(args, flav, wp_i)
                lhscan_items.append(f"SF{flav}_pcbt{wp_param}_{pt_low}_{pt_high}")
    fit_block["doLHscan"] = ",".join(["Norm."] + _dedupe_preserve_order(lhscan_items))
    return fit_block

def fill_region_block(dict_list, args):
    """read the region block settings
    and fill fit parameter values"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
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
            if args.doPCBT:
                if "CL_ENHANCED_2B" in reg_dic["Region"]:
                    lc_enhanced_list.append(reg_dic)
            else:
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

    return regions_list


def b_enhanced_region_filler(args, pTbin, reg_dic, wps):
    """return a b-enhanced region dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"]     = fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"]    = fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)
    
    if args.doPCBT:
        if "FAIL" in filled_reg["Region"]:
            # if args.float_PCBT_antiSF is False:
            #    filled_reg["Type"] = "VALIDATION"
            filled_reg["Region"]    = fill_line_PCBT(filled_reg["Region"], args)
            filled_reg["Label"]     = fill_line_PCBT(filled_reg["Label"], args)
            return filled_reg
        else:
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
    else:
        return filled_reg


def Zll_enhanced_region_filler(args, pTbin, reg_dic, wps):
    """return a Zll-enhanced region dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"]     = fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"]    = fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)
    
    if args.doPCBT:
        if "FAIL" in filled_reg["Region"]:
            # if args.float_PCBT_antiSF is False:
            #    filled_reg["Type"] = "VALIDATION"
            filled_reg["Region"]    = fill_line_PCBT(filled_reg["Region"], args)
            filled_reg["Label"]     = fill_line_PCBT(filled_reg["Label"], args)
            return filled_reg
        else:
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
    else:
        return filled_reg


def cl_enhanced_region_filler(args, pTbin, pT_perm, reg_dic, wps):
    """return a c/l-enhanced region dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    ptW1_lo = str(pTbin[pT_perm[1]][0])
    ptW1_hi = str(pTbin[pT_perm[1]][1])
    ptW2_lo = str(pTbin[pT_perm[0]][0])
    ptW2_hi = str(pTbin[pT_perm[0]][1])
    filled_reg = reg_dic.copy()
    filled_reg["Region"] = (
        f"{filled_reg['Region']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )
    filled_reg["Label"] = f"{filled_reg['Label']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)

    if args.doPCBT:
        reg_list = []
        all_bins = wps.copy()
        all_bins.append("100")
        for wp_perm in itertools.product(all_bins, repeat=2):
            filled_reg_pcbt = filled_reg.copy()
            # if (wp_perm[0]=="100" or wp_perm[1] == "100") and args.float_PCBT_antiSF is False:
            #    filled_reg_pcbt["Type"] = "VALIDATION"
            filled_reg_pcbt["Region"] = fill_line_PCBT(
                filled_reg_pcbt["Region"], args, wp1=wp_perm[0], wp2=wp_perm[1]
            )
            filled_reg_pcbt["Label"] = filled_reg_pcbt["Label"].replace(
                "2 b-tagged", f"{wp_perm[0]}_{wp_perm[1]}"
            )
            reg_list.append(filled_reg_pcbt)
        return reg_list
    else:
        return filled_reg


def fill_sample_block(dict_list, args, wp="90"):
    """read the sample block settings and write to final config"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
        jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    Zll_enhanced_list =[]
    for samp_dic in dict_list:
        if "clenh_" in samp_dic["Sample"]:
            if args.doPCBT:
                if "clenh_2B_" in samp_dic["Sample"]:
                    lc_enhanced_list.append(samp_dic)
            else:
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
                for samp in b_samp_dic:
                    samples_list.append(samp)
            else:
                samples_list.append(b_samp_dic)
    # Zll-enhanced loop
    for key, value in jet_pt.items():
        for samp_dic in Zll_enhanced_list:
            Zll_samp_dic = b_enhanced_sample_filler(args, value, samp_dic, wp) #b_enhanced sample filler should work here
            if isinstance(Zll_samp_dic, list):
                for samp in Zll_samp_dic:
                    samples_list.append(samp)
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
    return samples_list


def b_enhanced_sample_filler(args, pTbin, samp_dic, wp):
    """return a sample for b-enhanced reg dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = fill_pt_range(samp_dic["Sample"], bin_lo, bin_hi)
    filled_samp["Title"] = fill_pt_range(samp_dic["Title"], bin_lo, bin_hi)
    filled_samp["Regions"] = fill_pt_range(samp_dic["Regions"], bin_lo, bin_hi)
    filled_samp["HistoNames"] = fill_pt_range(samp_dic["HistoNames"], bin_lo, bin_hi)

    if args.doPCBT:
        if "fail" in filled_samp["Sample"]:
            filled_samp["Regions"] = fill_line_PCBT(filled_samp["Regions"], args)
            filled_samp["HistoNames"] = fill_line(
                filled_samp["HistoNames"], args, f"{wps[0]}"
            )
            filled_samp["HistoNames"] = fill_line_PCBT(filled_samp["HistoNames"], args)
            filled_samp["HistoFiles"] = fill_line(
                samp_dic["HistoFiles"], args, f"{wps[0]}"
            )
            return filled_samp
        else:
            samp_list = []
            for wpi in wps:
                filled_samp_pcbt = filled_samp.copy()
                filled_samp_pcbt["Sample"] = filled_samp_pcbt["Sample"].replace(
                    "pass", f"pass_pcbt{wpi}"
                )
                filled_samp_pcbt["Regions"] = fill_line_PCBT(
                    filled_samp_pcbt["Regions"], args, wpi
                )
                filled_samp_pcbt["HistoNames"] = fill_line(
                    filled_samp_pcbt["HistoNames"], args, wpi
                )
                filled_samp_pcbt["HistoNames"] = fill_line_PCBT(
                    filled_samp_pcbt["HistoNames"], args
                )
                filled_samp_pcbt["HistoFiles"] = fill_line(
                    samp_dic["HistoFiles"], args, wpi
                )
                samp_list.append(filled_samp_pcbt)
            return samp_list
    else:
        filled_samp["HistoNames"] = fill_line(filled_samp["HistoNames"], args, wp)
        filled_samp["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, wp)
        return filled_samp
#can just use the same fn as b_enhanced sample filler for Zll here

def cl_enhanced_sample_filler(args, pTbin, pT_perm, samp_dic, wp):
    """return a sample for c/l-enhanced reg dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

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
    pt_suff = ""
    if args.split is True:
        pt_suff = f"_ptW1_{ptW1_lo}to{ptW1_hi}_ptW2_{ptW2_lo}to{ptW2_hi}"
    filled_samp["HistoNames"] = filled_samp["HistoNames"].replace("SV_mass", f"SV_mass{pt_suff}")
    filled_samp["HistoNames"] = fill_line(filled_samp["HistoNames"], args, wp)
    filled_samp["Regions"] = (
        f"{filled_samp['Regions']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )

    if args.doPCBT:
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
    else:
        return filled_samp




def fill_normfa_block_pcbt(dict_list, args):
    """read the norm factor block settings
    for the PCTB fit and write to final config"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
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

                filled_normfactor_pcbt["NormFactor"] = normfactor_name
                filled_normfactor_pcbt["Samples"] = filled_sample_list
                # Apply L2T constraint first if enabled (takes priority).
                # If the user merged 65/70 light-jet SFs, do not apply 65-bin constraints
                # to the shared parameter.
                if not (getattr(args, "merge_SFl_65_70_PCBT", False) and jet_flavour == "l" and wp == "65"):
                    filled_normfactor_pcbt = apply_l2t_constraint(
                        filled_normfactor_pcbt, args, jet_flavour, wp, bin_lo, bin_hi
                    )
                    # Otherwise, apply float_SFlight_65WP constraint if enabled
                    if (
                        not args.apply_l2t_constraint
                        and jet_flavour == "l"
                        and wp == "65"
                        and args.float_SFlight_65WP is False
                    ):
                        filled_normfactor_pcbt["Max"] = 1
                        filled_normfactor_pcbt["Min"] = 1

                # Optional closure-test mode: fix b/c SFs to truth SF values.
                if (
                    getattr(args, "fix_SFbc_to_truth", False)
                    and jet_flavour in ("b", "c")
                ):
                    truth_sf = _truth_sf_ratio_pcbt(args, jet_flavour, wp, bin_lo, bin_hi)
                    filled_normfactor_pcbt["Nominal"] = float(f"{truth_sf:.6g}")
                    filled_normfactor_pcbt["Constant"] = "TRUE"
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
            # if args.float_PCBT_antiSF is False:
            # filled_normfactor["Constant"] = "True"
            # filled_normfactor["Max"] = 1
            # filled_normfactor["Min"] = 1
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
            filled_normfactor["Expression"] = AntiSF_PCBT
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
            # if args.float_PCBT_antiSF is False:
            # filled_normfactor["Constant"] = "True"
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
            filled_normfactor["Expression"] = AntiSFSquared_PCBT
            normfa_list.append(filled_normfactor)
    if args.noGlobalNorm:
        return normfa_list
    elif getattr(args, 'per_flavor_norm_wp', False):
        # Per-flavor normalization factors per WP (and pT bin)
        pt_pairs = _pt_pairs_from_args(args)

        wps = list(getattr(args, "working_points", {}).get("wp", []))
        if getattr(args, "only_wp", None):
            wps = [str(args.only_wp)]

        for wp in wps:
            for bin_lo, bin_hi in pt_pairs:
                if getattr(args, "merge_cl_norms", False):
                    # Keep b separate, merge c+l into Norm_cl
                    norm_val_b = _per_flavor_wp_yield_ratio(args, 'b', wp, bin_lo, bin_hi)
                    # Allow optionally floating per-flavor norms
                    if _should_float_flavour(args, 'b'):
                        flavor_norm_b = {
                            "NormFactor": f"Norm_b_pcbt{wp}_{bin_lo}_{bin_hi}",
                            "Min": 0.8,
                            "Max": 1.5,
                            "Nominal": 1.0,
                            "Constant": False,
                            "Samples": f"Zll_b_jets_pass_pcbt{wp}_{bin_lo}_{bin_hi}",
                        }
                    else:
                        flavor_norm_b = {
                            "NormFactor": f"Norm_b_pcbt{wp}_{bin_lo}_{bin_hi}",
                            "Min": 0.8,
                            "Max": 1.5,
                            "Nominal": norm_val_b,
                            "Constant": True,
                            "Samples": f"Zll_b_jets_pass_pcbt{wp}_{bin_lo}_{bin_hi}",
                        }
                    normfa_list.append(flavor_norm_b)
                    print(
                        f"INFO: Applying per-flavor per-WP norm Norm_b_pcbt{wp}_"
                        f"{bin_lo}_{bin_hi} = {flavor_norm_b['Nominal']:.6f} ({'Floating' if not flavor_norm_b.get('Constant', True) else 'Constant'})"
                    )

                    norm_val_c = _per_flavor_wp_yield_ratio(args, 'c', wp, bin_lo, bin_hi)
                    norm_val_l = _per_flavor_wp_yield_ratio(args, 'l', wp, bin_lo, bin_hi)
                    # Compute yield-weighted merged nominal (use nominal yields as weights)
                    yield_c = _per_flavor_nominal_yield(args, 'c', bin_lo, bin_hi, wp)
                    yield_l = _per_flavor_nominal_yield(args, 'l', bin_lo, bin_hi, wp)
                    try:
                        if (yield_c + yield_l) > 0:
                            merged_nominal = (norm_val_c * yield_c + norm_val_l * yield_l) / (
                                yield_c + yield_l
                            )
                        else:
                            merged_nominal = (norm_val_c + norm_val_l) / 2.0
                    except Exception:
                        merged_nominal = (norm_val_c + norm_val_l) / 2.0
                    if _should_float_merged_cl(args):
                        flavor_norm_cl = {
                            "NormFactor": f"Norm_cl_pcbt{wp}_{bin_lo}_{bin_hi}",
                            "Min": 0.8,
                            "Max": 1.5,
                            "Nominal": 1.0,
                            "Constant": False,
                            "Samples": (
                                f"Zll_c_jets_pass_pcbt{wp}_{bin_lo}_{bin_hi}, Zll_light_jets_pass_pcbt{wp}_{bin_lo}_{bin_hi}"
                            ),
                        }
                    else:
                        flavor_norm_cl = {
                            "NormFactor": f"Norm_cl_pcbt{wp}_{bin_lo}_{bin_hi}",
                            "Min": 0.8,
                            "Max": 1.5,
                            "Nominal": merged_nominal,
                            "Constant": True,
                            "Samples": (
                                f"Zll_c_jets_pass_pcbt{wp}_{bin_lo}_{bin_hi}, Zll_light_jets_pass_pcbt{wp}_{bin_lo}_{bin_hi}"
                            ),
                        }
                    normfa_list.append(flavor_norm_cl)
                    print(
                        f"INFO: Applying per-flavor per-WP merged norm Norm_cl_pcbt{wp}_"
                        f"{bin_lo}_{bin_hi} = {flavor_norm_cl['Nominal']:.6f} ({'Floating' if not flavor_norm_cl.get('Constant', True) else 'Constant'})"
                    )
                else:
                    for flav in ['b', 'c', 'l']:
                        norm_val = _per_flavor_wp_yield_ratio(args, flav, wp, bin_lo, bin_hi)

                        # Map flavor letter to sample name pattern
                        flav_pattern = "light" if flav == "l" else flav

                        # Determine whether to float this flavor's norm
                        is_constant = True
                        if getattr(args, 'float_flavour_norms', False):
                            is_constant = False
                        if flav == 'l' and getattr(args, 'float_light_norm_factors', False):
                            is_constant = False

                        nominal_val = 1.0 if not is_constant else norm_val

                        flavor_norm = {
                            "NormFactor": f"Norm_{flav}_pcbt{wp}_{bin_lo}_{bin_hi}",
                            "Min": 0.8,
                            "Max": 1.5,
                            "Nominal": nominal_val,
                            "Samples": (
                                f"Zll_{flav_pattern}_jets_pass_pcbt{wp}_{bin_lo}_{bin_hi}"
                            ),
                        }
                        if is_constant:
                            flavor_norm["Constant"] = True

                        normfa_list.append(flavor_norm)
                        const_str = "Constant" if is_constant else "Floating"
                        print(
                            f"INFO: Applying per-flavor per-WP norm Norm_{flav}_pcbt{wp}_"
                            f"{bin_lo}_{bin_hi} = {flavor_norm['Nominal']:.6f} ({const_str})"
                        )

        # Optionally add global per-flavor norms (Norm_b, Norm_c, Norm_l) on top of per-WP norms
        if getattr(args, 'apply_global_flavor_norm', False):
            pt_pairs = _pt_pairs_from_args(args)
            bin_lo, bin_hi = pt_pairs[0][0], pt_pairs[-1][1]

            for flav in ['b', 'c', 'l']:
                norm_val = _per_flavor_total_yield_ratio(args, flav, bin_lo, bin_hi)
                flav_pattern = "light" if flav == "l" else flav

                flavor_norm = {
                    "NormFactor": f"Norm_{flav}",
                    "Min": 0.8,
                    "Max": 1.5,
                    "Nominal": norm_val,
                    "Constant": True,
                    "Samples": f"Zll_{flav_pattern}_jets*",
                }
                normfa_list.append(flavor_norm)
                print(f"INFO: Applying global per-flavor norm Norm_{flav} = {norm_val:.6f} (Constant)")

        return normfa_list
    elif getattr(args, 'per_flavor_norm_ptbins', False):
        # Per-flavor normalization factors per pT bin
        pt_pairs = _pt_pairs_from_args(args)

        for bin_lo, bin_hi in pt_pairs:
            if getattr(args, "merge_cl_norms", False):
                # Keep b separate, merge c+l
                norm_val_b = _per_flavor_total_yield_ratio(args, 'b', bin_lo, bin_hi)
                if _should_float_flavour(args, 'b'):
                    flavor_norm_b = {
                        "NormFactor": f"Norm_b_{bin_lo}_{bin_hi}",
                        "Min": 0.8,
                        "Max": 1.5,
                        "Nominal": 1.0,
                        "Constant": False,
                        "Samples": f"Zll_b_jets*_{bin_lo}_{bin_hi}",
                    }
                else:
                    flavor_norm_b = {
                        "NormFactor": f"Norm_b_{bin_lo}_{bin_hi}",
                        "Min": 0.8,
                        "Max": 1.5,
                        "Nominal": norm_val_b,
                        "Constant": True,
                        "Samples": f"Zll_b_jets*_{bin_lo}_{bin_hi}",
                    }
                normfa_list.append(flavor_norm_b)
                print(
                    f"INFO: Applying per-flavor pT-bin norm Norm_b_{bin_lo}_{bin_hi} = {flavor_norm_b['Nominal']:.6f} ({'Floating' if not flavor_norm_b.get('Constant', True) else 'Constant'})"
                )

                norm_val_c = _per_flavor_total_yield_ratio(args, 'c', bin_lo, bin_hi)
                norm_val_l = _per_flavor_total_yield_ratio(args, 'l', bin_lo, bin_hi)
                # Compute yield-weighted merged nominal using nominal yields
                yield_c = _per_flavor_nominal_yield(args, 'c', bin_lo, bin_hi, wp=None)
                yield_l = _per_flavor_nominal_yield(args, 'l', bin_lo, bin_hi, wp=None)
                try:
                    if (yield_c + yield_l) > 0:
                        merged_nominal = (norm_val_c * yield_c + norm_val_l * yield_l) / (
                            yield_c + yield_l
                        )
                    else:
                        merged_nominal = (norm_val_c + norm_val_l) / 2.0
                except Exception:
                    merged_nominal = (norm_val_c + norm_val_l) / 2.0
                if _should_float_merged_cl(args):
                    flavor_norm_cl = {
                        "NormFactor": f"Norm_cl_{bin_lo}_{bin_hi}",
                        "Min": 0.8,
                        "Max": 1.5,
                        "Nominal": 1.0,
                        "Constant": False,
                        "Samples": f"Zll_c_jets*_{bin_lo}_{bin_hi}, Zll_light_jets*_{bin_lo}_{bin_hi}",
                    }
                else:
                    flavor_norm_cl = {
                        "NormFactor": f"Norm_cl_{bin_lo}_{bin_hi}",
                        "Min": 0.8,
                        "Max": 1.5,
                        "Nominal": merged_nominal,
                        "Constant": True,
                        "Samples": f"Zll_c_jets*_{bin_lo}_{bin_hi}, Zll_light_jets*_{bin_lo}_{bin_hi}",
                    }
                normfa_list.append(flavor_norm_cl)
                print(
                    f"INFO: Applying per-flavor pT-bin merged norm Norm_cl_{bin_lo}_{bin_hi} = {flavor_norm_cl['Nominal']:.6f} ({'Floating' if not flavor_norm_cl.get('Constant', True) else 'Constant'})"
                )
            else:
                for flav in ['b', 'c', 'l']:
                    norm_val = _per_flavor_total_yield_ratio(args, flav, bin_lo, bin_hi)

                    # Map flavor letter to sample name pattern
                    flav_pattern = "light" if flav == "l" else flav

                    # Determine whether to float this flavor's norm
                    is_constant = True
                    if getattr(args, 'float_flavour_norms', False):
                        is_constant = False
                    if flav == 'l' and getattr(args, 'float_light_norm_factors', False):
                        is_constant = False

                    nominal_val = 1.0 if not is_constant else norm_val

                    flavor_norm = {
                        "NormFactor": f"Norm_{flav}_{bin_lo}_{bin_hi}",
                        "Min": 0.8,
                        "Max": 1.5,
                        "Nominal": nominal_val,
                        "Samples": f"Zll_{flav_pattern}_jets*_{bin_lo}_{bin_hi}",
                    }
                    if is_constant:
                        flavor_norm["Constant"] = True

                    normfa_list.append(flavor_norm)
                    const_str = "Constant" if is_constant else "Floating"
                    print(
                        f"INFO: Applying per-flavor pT-bin norm Norm_{flav}_{bin_lo}_{bin_hi} "
                        f"= {flavor_norm['Nominal']:.6f} ({const_str})"
                    )

        return normfa_list
    elif getattr(args, 'per_flavor_norm', False):
        # Per-flavor normalization factors (Norm_b, Norm_c, Norm_l)
        # Each applied only to its corresponding flavor samples
        pt_pairs = _pt_pairs_from_args(args)
        bin_lo, bin_hi = pt_pairs[0][0], pt_pairs[-1][1]

        if getattr(args, "merge_cl_norms", False):
            # Keep b separate, merge c+l into Norm_cl
            norm_val_b = _per_flavor_total_yield_ratio(args, 'b', bin_lo, bin_hi)
            norm_val_c = _per_flavor_total_yield_ratio(args, 'c', bin_lo, bin_hi)
            norm_val_l = _per_flavor_total_yield_ratio(args, 'l', bin_lo, bin_hi)
            merged_nominal = (norm_val_c + norm_val_l) / 2.0

            # Allow optionally floating global per-flavour norms
            if _should_float_flavour(args, 'b') or _should_float_merged_cl(args):
                # If either b is requested to float or merged c+l are requested,
                # produce floating entries for the relevant norms.
                flavor_norm_b = {
                    "NormFactor": f"Norm_b",
                    "Min": 0.8,
                    "Max": 1.5,
                    "Nominal": 1.0 if _should_float_flavour(args, 'b') else norm_val_b,
                    "Constant": not _should_float_flavour(args, 'b'),
                    "Samples": f"Zll_b_jets*",
                }
                flavor_norm_cl = {
                    "NormFactor": f"Norm_cl",
                    "Min": 0.8,
                    "Max": 1.5,
                    "Nominal": 1.0 if _should_float_merged_cl(args) else merged_nominal,
                    "Constant": not _should_float_merged_cl(args),
                    "Samples": f"Zll_c_jets*, Zll_light_jets*",
                }
            else:
                flavor_norm_b = {
                    "NormFactor": f"Norm_b",
                    "Min": 0.8,
                    "Max": 1.5,
                    "Nominal": norm_val_b,
                    "Constant": True,
                    "Samples": f"Zll_b_jets*",
                }
                flavor_norm_cl = {
                    "NormFactor": f"Norm_cl",
                    "Min": 0.8,
                    "Max": 1.5,
                    "Nominal": merged_nominal,
                    "Constant": True,
                    "Samples": f"Zll_c_jets*, Zll_light_jets*",
                }

            normfa_list.append(flavor_norm_b)
            print(f"INFO: Applying global per-flavor norm Norm_b = {flavor_norm_b['Nominal']:.6f} ({'Floating' if not flavor_norm_b.get('Constant', True) else 'Constant'})")
            normfa_list.append(flavor_norm_cl)
            print(f"INFO: Applying global per-flavor merged norm Norm_cl = {flavor_norm_cl['Nominal']:.6f} ({'Floating' if not flavor_norm_cl.get('Constant', True) else 'Constant'})")
        else:
            for flav in ['b', 'c', 'l']:
                norm_val = _per_flavor_total_yield_ratio(args, flav, bin_lo, bin_hi)

                # Map flavor letter to sample name pattern
                flav_pattern = "light" if flav == "l" else flav

                flavor_norm = {
                    "NormFactor": f"Norm_{flav}",
                    "Min": 0.8,
                    "Max": 1.5,
                    "Nominal": norm_val,
                    "Constant": True,
                    "Samples": f"Zll_{flav_pattern}_jets*",
                }
                normfa_list.append(flavor_norm)
                print(f"INFO: Applying global per-flavor norm Norm_{flav} = {norm_val:.6f} (Constant)")

        return normfa_list
    else:
        overall_norm = {
            "NormFactor": "Norm.",
            "Min": 0.8,
            "Max": 1.2,
            "Nominal": 1,
            "Samples": "*",
        }
        
        # If apply_global_norm_constant is enabled, set Nominal to precomputed value and fix it
        if getattr(args, 'apply_global_norm_constant', False):
            norm_val = getattr(args, 'global_norm_factor_value', 1.0)
            overall_norm["Nominal"] = norm_val
            overall_norm["Constant"] = True
            print(f"INFO: Applying global normalization factor as Constant: {norm_val}")

        normfa_list.append(overall_norm)
    return normfa_list


def get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi, option=1):
    """return string for antiSF expression
    in the case of a PCBT fit"""

    AntiSF_PCBT = "(1"
    anti_eff = 1
    for wp in wps:
        flav = jet_flavour.capitalize()
        wp_param = _pcbt_wp_for_sf_param(args, jet_flavour, wp)
        subtracted_terms = (
            f"-(SF{jet_flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}"
            + "*{EFFMC"
            + f"{flav}"
            + "})"
        )
        # keep EFFMC lookup keyed on the *bin* WP (not the possibly-merged parameter WP)
        subtracted_terms = fill_line(subtracted_terms, args, wp, bin_lo, bin_hi)
        effmc_i, _ = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wp, bin_lo, bin_hi)
        effmc_i = float(effmc_i)
        anti_eff = anti_eff - effmc_i
        AntiSF_PCBT += subtracted_terms
    anti_eff = f"{anti_eff:.4f}"
    normalise_antisf = f")/({anti_eff})"
    AntiSF_PCBT += normalise_antisf
    if option == 2:
        AntiSF_PCBT = "(" + AntiSF_PCBT + ")*(" + AntiSF_PCBT + ")"
    AntiSF_PCBT += ":"
    range_items = []
    for wp in wps:
        wp_param = _pcbt_wp_for_sf_param(args, jet_flavour, wp)
        range_items.append(
            f"SF{jet_flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}[1,0.1,3.0]"
        )
    AntiSF_PCBT += ",".join(_dedupe_preserve_order(range_items))
    return AntiSF_PCBT


def apply_l2t_constraint(filled_normfactor, args, jet_flavour, wp, bin_lo, bin_hi):
    """Apply Loose-to-Tight extrapolation constraint for 65-0% WP light-jets
    Uses 70-65% central value as nominal with L2T uncertainty.
    Only applies for pT-binned fits and light-jets."""
    
    # Only apply for light-jets in pT-binned fits
    if jet_flavour != 'l' or not args.split or not args.apply_l2t_constraint:
        return filled_normfactor
    
    # Only apply for the 65-0% WP (loosest WP)
    loosest_wp = args.working_points["wp"][-1]  # 65 is typically the last WP
    if wp != loosest_wp:
        return filled_normfactor
    
    # Get the uncertainty level for light-jets
    unc = args.l2t_unc_l
    
    # Calculate nominal and min/max based on uncertainty
    nominal = 1.0
    min_val = nominal * (1 - unc)
    max_val = nominal * (1 + unc)
    
    # Pin the parameter to nominal with constraint
    filled_normfactor["Nominal"] = nominal
    filled_normfactor["Min"] = min_val
    filled_normfactor["Max"] = max_val
    
    return filled_normfactor


def fill_normfa_block(dict_list, args, wp):
    """read the norm factor block settings and write to final config"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
        jet_pt = args.jet_pt

    SF_list = []
    SquareSF_list = []
    AntiSF_list = []
    for norm_dic in dict_list:
        if norm_dic["NormFactor"].startswith("SF"):
            SF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("Square"):
            SquareSF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("Anti"):
            AntiSF_list.append(norm_dic)
        else:
            fail(f"NormFactor named {norm_dic['NormFactor']} format not allowed")

    normfa_list = []
    # here we deal with the SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SF")[2]
            filled_normfactor["NormFactor"] = (
                f"{filled_normfactor['NormFactor']}_{bin_lo}_{bin_hi}"
            )
            samples_list = filled_normfactor["Samples"]
            filled_sample_list = pt_binned_samples_list(
                args, "SF", jet_pt, samples_list, jet_flavour, bin_lo, bin_hi
            )
            filled_normfactor["Samples"] = filled_sample_list

            if (
                getattr(args, "fix_SFbc_to_truth", False)
                and jet_flavour in ("b", "c")
            ):
                truth_sf = _truth_sf_ratio_pcbt(args, jet_flavour, str(wp), bin_lo, bin_hi)
                filled_normfactor["Nominal"] = float(f"{truth_sf:.6g}")
                filled_normfactor["Constant"] = "TRUE"
            normfa_list.append(filled_normfactor)

    # here we deal with the Square and SquareAnti SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SquareSF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SquaredSF")[2]
            filled_normfactor["NormFactor"] = (
                f"{filled_normfactor['NormFactor']}_{bin_lo}_{bin_hi}"
            )
            samples_list = filled_normfactor["Samples"]
            filled_sample_list = pt_binned_samples_list(
                args, "SquaredSF", jet_pt, samples_list, jet_flavour, bin_lo, bin_hi
            )
            filled_normfactor["Samples"] = (
                f"{filled_normfactor['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
            )
            filled_normfactor["Expression"] = fill_line(
                filled_normfactor["Expression"], args, wp, bin_lo, bin_hi
            )
            filled_normfactor["Expression"] = filled_normfactor["Expression"].replace(
                "SFb", f"SFb_{bin_lo}_{bin_hi}"
            )
            filled_normfactor["Expression"] = filled_normfactor["Expression"].replace(
                "SFc", f"SFc_{bin_lo}_{bin_hi}"
            )
            filled_normfactor["Expression"] = filled_normfactor["Expression"].replace(
                "SFl", f"SFl_{bin_lo}_{bin_hi}"
            )
            normfa_list.append(filled_normfactor)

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
                args, "AntiSF", jet_pt, samples_list, jet_flavour, bin_lo, bin_hi
            )
            filled_normfactor["Samples"] = filled_sample_list
            filled_normfactor["Expression"] = fill_line(
                filled_normfactor["Expression"], args, wp, bin_lo, bin_hi
            )
            filled_normfactor["Expression"] = filled_normfactor["Expression"].replace(
                "SFb", f"SFb_{bin_lo}_{bin_hi}"
            )
            filled_normfactor["Expression"] = filled_normfactor["Expression"].replace(
                "SFc", f"SFc_{bin_lo}_{bin_hi}"
            )
            filled_normfactor["Expression"] = filled_normfactor["Expression"].replace(
                "SFl", f"SFl_{bin_lo}_{bin_hi}"
            )
            normfa_list.append(filled_normfactor)
            
    if args.noGlobalNorm:
        return normfa_list
    else:
        overall_norm = {
            "NormFactor": "Norm.",
            "Min": 0.8,
            "Max": 1.2,
            "Nominal": 1,
            "Samples": "*",
        }
        
        # If apply_global_norm_constant is enabled, set Nominal to precomputed value and fix it
        if getattr(args, 'apply_global_norm_constant', False):
            norm_val = getattr(args, 'global_norm_factor_value', 1.0)
            overall_norm["Nominal"] = norm_val
            overall_norm["Constant"] = True
            print(f"INFO: Applying global normalization factor as Constant: {norm_val}")

        normfa_list.append(overall_norm)
    return normfa_list



def pt_binned_samples_list(
    args, which_sf, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi, wp=""
):
    """check sample list associated to a norm factor
    return a list that accounts for flavour and pt of jet"""

    filled_sample_list = ""
    for samp in samples_list:
        if samp.startswith("clenh_"):
            if which_sf == "SF":
                if args.doPCBT is True and samp.startswith("clenh_2B") is True:
                    mod_samp = two_dimension_flavour_SF(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                elif args.doPCBT is False:
                    mod_samp = two_dimension_flavour_SF(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
            if which_sf == "AntiSF":
                if args.doPCBT is True and samp.startswith("clenh_1B") is True:
                    mod_samp = two_dimension_flavour_AntiSF(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, "100"
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                if args.doPCBT is False:
                    mod_samp = two_dimension_flavour_AntiSF(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
        else:
            if "pass" in samp and args.doPCBT is True:
                samp = samp.replace("pass", f"pass_pcbt{wp}")
            # if "fail" in samp and args.doPCBT is True:
            #    samp = samp.replace("fail",f"fail_pcbt{wp}")
            filled_sample_list = f"{samp}_{bin_lo}_{bin_hi}"
    return filled_sample_list


def attach_wps_pcbt_perms(
    args, perm_samples, samp, pt_perms, wp, which_jet, same_flav_pcbt=False
):
    """If Cumulative fit it will add to the sample list samp attaching the pt bins
    permutations string. If PCBT it will add all the WP permutations allowed"""

    samples_string = perm_samples
    if args.doPCBT is False:
        samples_string = samples_string + f"{samp}_{pt_perms},"
    else:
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
            if bin_lo == value[0] and args.doPCBT is False:
                continue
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
                same_flav_pcbt=args.doPCBT,
            )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo == value[0] and args.doPCBT is False:
                continue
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
                same_flav_pcbt=args.doPCBT,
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
        if args.split is True:
            line = line.replace("all", "splitByPt")
    if "{fit_dir}" in line:
        line = line.replace("{fit_dir}", args.fit_dir)
    if "{EFFMCB}" in line:
        if args.split is True:
            effmc, _ = effmc_utils.get_mc_eff_pt_sim("b", args, wp, bin_lo, bin_hi)
            line = line.replace(
                "{EFFMCB}", effmc
            )
        else:
            line = line.replace("{EFFMCB}", effmc_utils.get_mc_eff_sim("b", args, wp))
    if "{EFFMCC}" in line:
        if args.split is True:
            effmc, _ = effmc_utils.get_mc_eff_pt_sim("c", args, wp, bin_lo, bin_hi)
            line = line.replace(
                "{EFFMCC}", effmc
            )
        else:
            line = line.replace("{EFFMCC}", effmc_utils.get_mc_eff_sim("c", args, wp))
    if "{EFFMCL}" in line:
        if args.split is True:
            effmc, _ = effmc_utils.get_mc_eff_pt_sim("l", args, wp, bin_lo, bin_hi)
            line = line.replace(
                "{EFFMCL}", effmc
            )
        else:
            line = line.replace("{EFFMCL}", effmc_utils.get_mc_eff_sim("l", args, wp))
            
    if "{MCsamples}" in line:
        line = line.replace(
            "{MCsamples}",
            samples_utils.extract_MC_samples(args.samples, args.split, args.isRun2),
        )
        
    if "{Zll_MCsamples}" in line:
        if args.fitPowheg:
            line = line.replace(
                "{Zll_MCsamples}",
                samples_utils.extract_Powheg(args.samples, args.split, args.isRun2),
            )
        else:
            line = line.replace(
                "{Zll_MCsamples}",
                samples_utils.extract_MC_Zll_samples(args.samples, args.split, args.isRun2),
            )
       
    if "{data}" in line:
        if args.fitherwig:
            print(args.samples, args.split, args.isRun2)
            line = line.replace(
                "{data}",
                samples_utils.extract_herwig(args.samples, args.split, args.isRun2),
            )
        else:
            line = line.replace(
                "{data}",
                samples_utils.extract_data(args.samples, args.split, args.isRun2),
            )
            
    if "{Zll_data}" in line:
        # Some templates use {Zll_data} for the Zll data sample. In closure tests
        # we often run with pseudo-data provided via args.zll_fake_data_file.
        # Prefer that when present.
        if getattr(args, "zll_fake_data_file", None):
            line = line.replace(
                "{Zll_data}", _as_trex_histofile_stem(args.zll_fake_data_file)
            )
        else:
            line = line.replace(
                "{Zll_data}",
                samples_utils.extract_Zll_data(args.samples, args.split, args.isRun2),
            )
    if "{Zll_fake_data}" in line:
        if getattr(args, "zll_fake_data_file", None):
            line = line.replace(
                "{Zll_fake_data}", _as_trex_histofile_stem(args.zll_fake_data_file)
            )
        else:
            line = line.replace(
                "{Zll_fake_data}",
                samples_utils.extract_Zll_fake_data(args.samples, args.split, args.isRun2),
            )
        
    if "{data_type}" in line:
        if args.fitasimov:
            line = line.replace("{data_type}", "ASIMOV")
        else:
            line = line.replace("{data_type}", "DATA")
    return line


def fill_line_PCBT(line, args, wp="90", wp1="-99", wp2="-99"):
    """special replacement conditions that only apply to PCBT"""

    wps = args.working_points["wp"]
    if "PASS" in line:
        line = line.replace("PASS", f"PASSPCBT{wp}")
    if "FAIL" in line:
        line = line.replace("FAIL", f"FAILPCBT{wps[0]}")
    if "tagged" in line:
        line = line.replace("tagged", f"tagged PCBT{wp}")
    if "anti-tagged" in line:
        line = line.replace("anti-tagged", f"anti-tagged PCBT{wps[0]}")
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
