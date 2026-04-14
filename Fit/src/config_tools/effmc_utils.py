import ROOT as root
import ctypes
import config_tools.samples_utils as samples_utils


def _pt_bin_indices_half_open(hist, bin_lo: int, bin_hi: int):
    """Return ROOT bin indices implementing [bin_lo, bin_hi) on a pT axis."""
    nbins = int(hist.GetNbinsX())
    lo_idx = int(hist.FindBin(bin_lo))
    hi_idx = int(hist.FindBin(bin_hi)) - 1
    lo_idx = max(1, min(lo_idx, nbins))
    hi_idx = max(0, min(hi_idx, nbins))
    return lo_idx, hi_idx


def _get_pass_fail_histos_ptsplits_zll(in_file, wp: str, flavour: str, bin_lo: int, bin_hi: int):
    """Return Zll pass/fail templates for a specific pT bin from pTSplits outputs.

    This supports the histogram layout used by the LCali templates, where pT is
    encoded in the histogram name (e.g. jet1_SV_mass_pt20to50_...).
    """

    wp = str(wp)
    flavour = str(flavour)

    pass_dir = f"pTSplits/Zll_basic_final_passPCBTWP{wp}_{flavour}"
    fail_dir = f"pTSplits/Zll_basic_final_failPCBTWP{wp}_{flavour}"

    pass_hist_nm = f"{pass_dir}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_Zll_basic_final_passPCBTWP{wp}_{flavour}"
    fail_hist_nm = f"{fail_dir}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_Zll_basic_final_failPCBTWP{wp}_{flavour}"

    pass_hist = in_file.Get(pass_hist_nm)
    fail_hist = in_file.Get(fail_hist_nm)

    if not pass_hist or pass_hist.IsZombie():
        raise RuntimeError(f"Failed to retrieve pass histogram: {pass_hist_nm}")
    if not fail_hist or fail_hist.IsZombie():
        raise RuntimeError(f"Failed to retrieve fail histogram: {fail_hist_nm}")

    return pass_hist, fail_hist


def get_mc_eff_pt(flavour, which_jet, args, wp, bin_lo, bin_hi):
    """computes MC pt-efficiency for different flavours
    in the b-enhanced region and c/l-enhanced region
    separately"""
    mc_samples = [
        i + ".root"
        for i in samples_utils.extract_MC_samples(
            args.samples, args.split, args.isRun2
        ).split(",")
    ]

    pass_events = 0
    total_events = 0
    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{args.input_dir}/{sample_name}", "READ")

        region_prefix = ""
        if "topLep" in which_jet:
            region_prefix = f"{which_jet}_pt_Electron_basic_final_B"
        elif "W" in which_jet:
            region_prefix = f"{which_jet}_pt_Muon_basic_final_B"
        else:
            print("Specify which jet to use in get_mc_eff")

        pass_hist_nm = f"NOSYS/jet_{region_prefix}_passWP{wp}_{flavour}"
        fail_hist_nm = f"NOSYS/jet_{region_prefix}_failWP{wp}_{flavour}"
        pass_hist = mc_file.Get(pass_hist_nm)
        fail_hist = mc_file.Get(fail_hist_nm)

        tot_hist = pass_hist.Clone()
        tot_hist.Add(fail_hist)

        lo_idx, hi_idx = _pt_bin_indices_half_open(pass_hist, int(bin_lo), int(bin_hi))
        if hi_idx >= lo_idx:
            pass_events += pass_hist.Integral(lo_idx, hi_idx)
            total_events += tot_hist.Integral(lo_idx, hi_idx)
    return f"{pass_events / total_events :.4f}"


# def get_mc_eff_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg=""):
#     """computes MC pt-efficiency for different flavours
#     considering both b-enhanced and c/l-enhanced regions"""
#     if reco_alg == "":
#         reco_alg = args.reco_alg

#     mc_samples = [
#         i + ".root"
#         for i in samples_utils.extract_MC_samples(
#             args.samples, args.split, args.isRun2
#         ).split(",")
#     ]

#     # if args.fitherwig:
#     #    base_name = "ttbar_herwig"
#     #    if args.isRun2:
#     #        base_name = base_name+"_run2.root"
#     #    else:
#     #        base_name = base_name+"_run3.root"
#     #    mc_samples = [base_name]

#     pass_events = 0
#     total_events = 0

#     for sample_name in mc_samples:

#         mc_file = root.TFile.Open(f"{args.input_dir}/{sample_name}", "READ")
#         print("===Debug===",mc_file.GetName())
#         if "Zll" not in sample_name:
#             region_prefix = f"bLep_{reco_alg}_pt_Electron_basic_final_{reco_alg}_B"
#             pass_hist_b, fail_hist_b = get_pass_fail_histos(
#                 region_prefix, mc_file, args, wp, flavour
#             )
#             region_prefix = f"W1_{reco_alg}_pt_Muon_basic_final_{reco_alg}_B"
#             pass_hist_cl1, fail_hist_cl1 = get_pass_fail_histos(
#                 region_prefix, mc_file, args, wp, flavour
#             )
#             region_prefix = f"W2_{reco_alg}_pt_Muon_basic_final_{reco_alg}_B"
#             pass_hist_cl2, fail_hist_cl2 = get_pass_fail_histos(
#                 region_prefix, mc_file, args, wp, flavour
#             )
#             pass_hist = pass_hist_b.Clone()
#             pass_hist.Add(pass_hist_cl1)
#             pass_hist.Add(pass_hist_cl2)

#             fail_hist = fail_hist_b.Clone()
#             fail_hist.Add(fail_hist_cl1)
#             fail_hist.Add(fail_hist_cl2)
#         else:
#             region_prefix = f"Zll_pt_basic_final"
#             pass_hist_zll, fail_hist_zll = get_pass_fail_histos(
#                 region_prefix, mc_file, args, wp, flavour
#             )
            
#             pass_hist = pass_hist_zll.Clone()
#             fail_hist = fail_hist_zll.Clone()
            

#         tot_hist = pass_hist.Clone()

#         tot_hist.Add(fail_hist)

#         pass_events += pass_hist.Integral(
#             pass_hist.FindBin(bin_lo), pass_hist.FindBin(bin_hi)
#         )

#         total_events += tot_hist.Integral(
#             tot_hist.FindBin(bin_lo), tot_hist.FindBin(bin_hi)
#         )

#         print("debug5")
#         print(f"pass_events: {pass_events}")
#         print(f"total_events: {total_events}")
#     print("final values")
#     print(f"pass_events: {pass_events}")
#     print(f"total_events: {total_events}")
#     return f"{pass_events / total_events :.4f}"



def get_mc_eff_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg="", zll_alt: bool = False):
    """computes MC pt-efficiency for different flavours
    considering both b-enhanced and c/l-enhanced regions"""
    if reco_alg == "":
        reco_alg = args.reco_alg

    # mc_samples = [
    #     i + ".root"
    #     for i in samples_utils.extract_MC_samples(
    #         args.samples, args.split, args.isRun2
    #     ).split(",")
    # ]
    mc_list = []

    mc_non_zll = samples_utils.extract_MC_samples(
        args.samples, args.split, args.isRun2
    )
    mc_zll = samples_utils.extract_MC_Zll_samples(
        args.samples, args.split, args.isRun2, isAlt=zll_alt
    )

    if mc_non_zll:
        mc_list += mc_non_zll.split(",")
    if mc_zll:
        mc_list += mc_zll.split(",")

    if not mc_list:
        raise RuntimeError("No MC samples resolved")

    mc_samples = [s + ".root" for s in mc_list]

    pass_events = 0
    total_events = 0

    var_pass = 0
    var_tot = 0

    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{args.input_dir}/{sample_name}", "READ")

        if "Zll" not in sample_name:
            region_prefix = f"bLep_{reco_alg}_pt_Electron_basic_final_{reco_alg}_B"
            pass_hist_b, fail_hist_b = get_pass_fail_histos(
                region_prefix, mc_file, args, wp, flavour
            )

            region_prefix = f"W1_{reco_alg}_pt_Muon_basic_final_{reco_alg}_B"
            pass_hist_cl1, fail_hist_cl1 = get_pass_fail_histos(
                region_prefix, mc_file, args, wp, flavour
            )

            region_prefix = f"W2_{reco_alg}_pt_Muon_basic_final_{reco_alg}_B"
            pass_hist_cl2, fail_hist_cl2 = get_pass_fail_histos(
                region_prefix, mc_file, args, wp, flavour
            )

            pass_hist = pass_hist_b.Clone()
            pass_hist.Add(pass_hist_cl1)
            pass_hist.Add(pass_hist_cl2)

            fail_hist = fail_hist_b.Clone()
            fail_hist.Add(fail_hist_cl1)
            fail_hist.Add(fail_hist_cl2)
        else:
            # Prefer pTSplits layout (used by LCali templates), where the pT bin
            # is encoded in the histogram name. Try the pTSplits layout first and
            # fall back to the legacy `pt_Zll_basic_final` jet1_pt layout if not
            # present (this matches the LCali input ROOT files layout).
            try:
                pass_hist_zll, fail_hist_zll = _get_pass_fail_histos_ptsplits_zll(
                    mc_file, wp, flavour, int(bin_lo), int(bin_hi)
                )
                pass_hist = pass_hist_zll.Clone()
                fail_hist = fail_hist_zll.Clone()
                use_ptsplits = True
            except Exception:
                # Fallback to legacy layout with a jet1_pt histogram binned in pT.
                region_prefix = "pt_Zll_basic_final"
                pass_hist_zll, fail_hist_zll = get_pass_fail_histos(
                    region_prefix, mc_file, args, wp, flavour
                )

                pass_hist = pass_hist_zll.Clone()
                fail_hist = fail_hist_zll.Clone()
                use_ptsplits = False

        tot_hist = pass_hist.Clone()
        tot_hist.Add(fail_hist)

        errP = ctypes.c_double(0.0)
        errT = ctypes.c_double(0.0)

        if use_ptsplits:
            # Here the histogram x-axis is SV mass, not pT. Integrate over all bins.
            pass_events += pass_hist.IntegralAndError(0, pass_hist.GetNbinsX(), errP)
            total_events += tot_hist.IntegralAndError(0, tot_hist.GetNbinsX(), errT)
        else:
            lo_idx, hi_idx = _pt_bin_indices_half_open(
                pass_hist, int(bin_lo), int(bin_hi)
            )
            if hi_idx >= lo_idx:
                pass_events += pass_hist.IntegralAndError(lo_idx, hi_idx, errP)
                total_events += tot_hist.IntegralAndError(lo_idx, hi_idx, errT)

        var_pass += errP.value**2
        var_tot += errT.value**2

        print(f"pass_events: {pass_events}")
        print(f"total_events: {total_events}")
    
    # stddev_eff = ((var_pass / (pass_events**2)) + (pass_events**2 * var_tot / (total_events**4)) - (2 * pass_events * var_pass / (total_events**3)))**0.5
    eff = pass_events / total_events
    stddev_eff = (eff * (1 - eff) / total_events) ** 0.5
    #stddev_eff = (eff*(1-eff)*var_tot / (total_events**2))**0.5

    print("final values")
    print(f"pass_events: {pass_events}")
    print(f"std_dev_pass: {var_pass**0.5 :.4f}")
    print(f"total_events: {total_events}")
    print(f"std_dev_total: {var_tot**0.5 :.4f}")
    print(f"stddev_eff: {stddev_eff :.6f}")
    print(f"efficiency: {eff :.6f} ± {stddev_eff :.6f}")
    return f"{eff :.6f}", f"{stddev_eff :.6f}"


def get_mc_pass_fail_yields_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg="", zll_alt: bool = False):
    """Return (N_pass, N_fail) raw yields for the given WP pT-bin slice.

    Reads the pTSplits Zll histogram layout.  Only Zll samples are read;
    non-Zll MC contributions are skipped.  Use zll_alt=True to read the
    MadGraph alternative sample instead of the nominal (Sherpa) sample.
    """
    if reco_alg == "":
        reco_alg = args.reco_alg

    mc_zll = samples_utils.extract_MC_Zll_samples(
        args.samples, args.split, args.isRun2, isAlt=zll_alt
    )
    mc_samples = [s + ".root" for s in mc_zll.split(",") if s.strip()] if mc_zll else []

    if not mc_samples:
        raise RuntimeError(
            f"get_mc_pass_fail_yields_pt_sim: no Zll samples found "
            f"(zll_alt={zll_alt}, samples={args.samples!r})"
        )

    pass_events = 0.0
    fail_events = 0.0

    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{args.input_dir}/{sample_name}", "READ")
        if not mc_file or mc_file.IsZombie():
            print(f"WARNING get_mc_pass_fail_yields_pt_sim: cannot open {args.input_dir}/{sample_name}")
            continue

        errP = ctypes.c_double(0.0)
        errF = ctypes.c_double(0.0)

        try:
            pass_hist, fail_hist = _get_pass_fail_histos_ptsplits_zll(
                mc_file, wp, flavour, int(bin_lo), int(bin_hi)
            )
            pass_events += pass_hist.IntegralAndError(0, pass_hist.GetNbinsX(), errP)
            fail_events += fail_hist.IntegralAndError(0, fail_hist.GetNbinsX(), errF)
        except Exception as exc:
            print(f"WARNING get_mc_pass_fail_yields_pt_sim: {sample_name} WP={wp} pT=[{bin_lo},{bin_hi}]: {exc}")
        finally:
            mc_file.Close()

    return float(pass_events), float(fail_events)


def get_mc_pass_fail_yields_pt_sim_allmc(flavour, args, wp, bin_lo, bin_hi, reco_alg=""):
    """Return (N_pass, N_fail) for a WP/pT slice across all MC samples.

    This uses the same sample resolution style as get_mc_eff_pt_sim and is
    used to build antiSF coefficients with a common denominator across all
    exclusive pass bins plus fail.
    """
    if reco_alg == "":
        reco_alg = args.reco_alg

    mc_list = []
    mc_non_zll = samples_utils.extract_MC_samples(args.samples, args.split, args.isRun2)
    mc_zll = samples_utils.extract_MC_Zll_samples(args.samples, args.split, args.isRun2, isAlt=False)

    if mc_non_zll:
        mc_list += mc_non_zll.split(",")
    if mc_zll:
        mc_list += mc_zll.split(",")

    mc_samples = [s + ".root" for s in mc_list if s.strip()]
    if not mc_samples:
        raise RuntimeError("get_mc_pass_fail_yields_pt_sim_allmc: no MC samples resolved")

    pass_events = 0.0
    fail_events = 0.0

    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{args.input_dir}/{sample_name}", "READ")
        if not mc_file or mc_file.IsZombie():
            print(f"WARNING get_mc_pass_fail_yields_pt_sim_allmc: cannot open {args.input_dir}/{sample_name}")
            continue

        if "Zll" not in sample_name:
            region_prefix = f"bLep_{reco_alg}_pt_Electron_basic_final_{reco_alg}_B"
            pass_hist_b, fail_hist_b = get_pass_fail_histos(region_prefix, mc_file, args, wp, flavour)

            region_prefix = f"W1_{reco_alg}_pt_Muon_basic_final_{reco_alg}_B"
            pass_hist_cl1, fail_hist_cl1 = get_pass_fail_histos(region_prefix, mc_file, args, wp, flavour)

            region_prefix = f"W2_{reco_alg}_pt_Muon_basic_final_{reco_alg}_B"
            pass_hist_cl2, fail_hist_cl2 = get_pass_fail_histos(region_prefix, mc_file, args, wp, flavour)

            pass_hist = pass_hist_b.Clone()
            pass_hist.Add(pass_hist_cl1)
            pass_hist.Add(pass_hist_cl2)

            fail_hist = fail_hist_b.Clone()
            fail_hist.Add(fail_hist_cl1)
            fail_hist.Add(fail_hist_cl2)

            lo_idx, hi_idx = _pt_bin_indices_half_open(pass_hist, int(bin_lo), int(bin_hi))
            if hi_idx >= lo_idx:
                pass_events += pass_hist.Integral(lo_idx, hi_idx)
                fail_events += fail_hist.Integral(lo_idx, hi_idx)
        else:
            try:
                pass_hist, fail_hist = _get_pass_fail_histos_ptsplits_zll(
                    mc_file, wp, flavour, int(bin_lo), int(bin_hi)
                )
                pass_events += pass_hist.Integral(0, pass_hist.GetNbinsX())
                fail_events += fail_hist.Integral(0, fail_hist.GetNbinsX())
            except Exception:
                region_prefix = "pt_Zll_basic_final"
                pass_hist, fail_hist = get_pass_fail_histos(region_prefix, mc_file, args, wp, flavour)
                lo_idx, hi_idx = _pt_bin_indices_half_open(pass_hist, int(bin_lo), int(bin_hi))
                if hi_idx >= lo_idx:
                    pass_events += pass_hist.Integral(lo_idx, hi_idx)
                    fail_events += fail_hist.Integral(lo_idx, hi_idx)

        mc_file.Close()

    return float(pass_events), float(fail_events)




def get_mc_eff(flavour, which_jet, args, wp):
    """computes MC efficiency for different flavours
    in the b-enhanced region and c/l-enhanced region
    separately"""
    mc_samples = [
        i + ".root"
        for i in samples_utils.extract_MC_samples(
            args.samples, args.split, args.isRun2
        ).split(",")
    ]

    pass_events = 0
    total_events = 0
    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{args.input_dir}/{sample_name}", "READ")

        region_prefix = ""
        if "topLep" in which_jet:
            region_prefix = f"{which_jet}_pt_Electron_basic_final_B"
        elif "W" in which_jet:
            region_prefix = f"{which_jet}_pt_Muon_basic_final_B"
        else:
            print("Specify which jet to use in get_mc_eff")

        pass_hist_nm = f"NOSYS/jet_{region_prefix}_passWP{wp}_{flavour}"
        fail_hist_nm = f"NOSYS/jet_{region_prefix}_failWP{wp}_{flavour}"
        pass_hist = mc_file.Get(pass_hist_nm)
        fail_hist = mc_file.Get(fail_hist_nm)

        tot_hist = pass_hist.Clone()
        tot_hist.Add(fail_hist)

        pass_events += pass_hist.Integral()
        total_events += tot_hist.Integral()
    return f"{pass_events / total_events :.4f}"


def get_mc_eff_sim(flavour, args, wp):
    """computes MC efficiency for different flavours
    considering both b-enhanced and c/l-enhanced regions"""
    mc_samples = [
        i + ".root"
        for i in samples_utils.extract_MC_samples(
            args.samples, args.split, args.isRun2
        ).split(",")
    ]
    
    pass_events = 0
    total_events = 0
    for sample_name in mc_samples:
        input_dir_eff = args.input_dir
        input_dir_eff = input_dir_eff.replace("splitByPt", "all")
        sample_name_eff = sample_name.replace("_splitByPt", "")

        mc_file = root.TFile.Open(f"{input_dir_eff}/{sample_name_eff}", "READ")
        
        region_prefix = "topLep_pt_Electron_basic_final_B"
        pass_hist_b, fail_hist_b = get_pass_fail_histos(
            region_prefix, mc_file, args, wp, flavour
        )
        region_prefix = "W1_pt_Muon_basic_final_B"
        pass_hist_cl1, fail_hist_cl1 = get_pass_fail_histos(
            region_prefix, mc_file, args, wp, flavour
        )
        region_prefix = "W2_pt_Muon_basic_final_B"
        pass_hist_cl2, fail_hist_cl2 = get_pass_fail_histos(
            region_prefix, mc_file, args, wp, flavour
        )
        
       

        pass_hist = pass_hist_b.Clone()
        pass_hist_b.Add(pass_hist_cl1)
        pass_hist_b.Add(pass_hist_cl2)

        fail_hist = fail_hist_b.Clone()
        fail_hist_b.Add(fail_hist_cl1)
        fail_hist_b.Add(fail_hist_cl2)

        tot_hist = pass_hist.Clone()
        tot_hist.Add(fail_hist)

        pass_events += pass_hist.Integral()
        total_events += tot_hist.Integral()
        
        region_prefix = "Zll_pt_basic_final"
        pass_hist_zll, fail_hist_zll = get_pass_fail_histos(
            region_prefix, mc_file, args, wp, flavour
        )
    return f"{pass_events / total_events :.4f}"


def get_pass_fail_histos(region_prefix, in_file, args, wp, flavour):
    """returns pass and fail histograms depending on region, flavour and WP"""

    if "W1" in region_prefix:
        flavour = f"W1{flavour}"

    if "W2" in region_prefix:
        flavour = f"W2{flavour}"

    # This codebase now only supports PCBT-based working points.
    which_wp = "PCBTWP"
    
    if "Electron" in region_prefix:
        region_dir = "Electron" + region_prefix.split("Electron", 1)[-1]
    elif "Muon" in region_prefix:
        region_dir = "Muon"     + region_prefix.split("Muon", 1)[-1]
    elif "Zll" in region_prefix:
        region_dir = "Zll"     + region_prefix.split("Zll", 1)[-1]

    if "Electron" in region_prefix or "Muon" in region_prefix:
        pass_hist_nm = f"NOSYS/{region_dir}_pass{which_wp}{wp}_{flavour}/jet_{region_prefix}_pass{which_wp}{wp}_{flavour}"
        fail_hist_nm = f"NOSYS/{region_dir}_fail{which_wp}{wp}_{flavour}/jet_{region_prefix}_fail{which_wp}{wp}_{flavour}"

    else: 
        pass_hist_nm = f"NOSYS/{region_dir}_pass{which_wp}{wp}_{flavour}/jet1_{region_prefix}_pass{which_wp}{wp}_{flavour}"
        fail_hist_nm = f"NOSYS/{region_dir}_fail{which_wp}{wp}_{flavour}/jet1_{region_prefix}_fail{which_wp}{wp}_{flavour}"

    print(f"Getting histograms {pass_hist_nm} and {fail_hist_nm}")
    print(f"from file {in_file.GetName()}")
    print(f"for flavour {flavour} and WP {wp}")
    print(f"for region {region_prefix}")

    pass_hist = in_file.Get(pass_hist_nm)
    fail_hist = in_file.Get(fail_hist_nm)
    
    if not pass_hist or pass_hist.IsZombie():
        raise RuntimeError(f"Failed to retrieve pass histogram: {pass_hist_nm}")
    if not fail_hist or fail_hist.IsZombie():
        raise RuntimeError(f"Failed to retrieve fail histogram: {fail_hist_nm}")
    
    return pass_hist, fail_hist
