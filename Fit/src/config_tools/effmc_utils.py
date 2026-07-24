import ctypes
import math
from config_tools import fit_paths
import config_tools.samples_utils as samples_utils
import config_tools.yield_io as yield_io
debug_effmc = True


def _root_module():
    try:
        import ROOT
    except ImportError as exc:
        raise RuntimeError("PyROOT is required for MC efficiency calculations") from exc
    return ROOT

def _pt_bin_indices_half_open(hist, bin_lo: int, bin_hi: int):
    """Return ROOT bin indices implementing [bin_lo, bin_hi) on a pT axis."""
    return yield_io.pt_bin_indices_half_open(hist, bin_lo, bin_hi)

def get_mc_eff_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg="", zll_alt: bool = False):
    """computes MC pt-efficiency for different flavours
    considering both b-enhanced and c/l-enhanced regions"""
    root = _root_module()
    if reco_alg == "":
        reco_alg = args.reco_alg

    mc_list = []

    mc_non_zll = samples_utils.extract_MC_samples(
        args.samples, args.isRun2
    )
    mc_zll = samples_utils.extract_MC_Zll_samples(
        args.samples, args.isRun2, isAlt=zll_alt
    )

    if mc_non_zll:
        mc_list += mc_non_zll.split(",")
    if mc_zll:
        mc_list += mc_zll.split(",")

    if not mc_list:
        raise RuntimeError("No MC samples resolved")

    mc_samples = [s + ".root" for s in mc_list]
    input_dir = fit_paths.input_dir_for_args(args)

    pass_events = 0
    total_events = 0

    var_pass = 0
    var_tot = 0

    for sample_name in mc_samples:
        filename = f"{input_dir}/{sample_name}"
        mc_file = root.TFile.Open(filename, "READ")
        if not mc_file or mc_file.IsZombie():
            raise RuntimeError(
                f"Cannot open MC efficiency input '{filename}' for flavour={flavour}, "
                f"WP={wp}, pT=[{bin_lo},{bin_hi})"
            )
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
            #print(pass)
        else:
            region_prefix = "pt_Zll_basic_final_{tagger}".format(
                tagger=getattr(args, "zll_tagger", "GN2v01")
            )
            pass_hist_zll, fail_hist_zll = get_pass_fail_histos(
                region_prefix, mc_file, args, wp, flavour
            )

            pass_hist = pass_hist_zll.Clone()
            fail_hist = fail_hist_zll.Clone()

        tot_hist = pass_hist.Clone()
        tot_hist.Add(fail_hist)

        errP = ctypes.c_double(0.0)
        errT = ctypes.c_double(0.0)

        lo_idx, hi_idx = _pt_bin_indices_half_open(
            pass_hist, int(bin_lo), int(bin_hi)
        )
        if hi_idx >= lo_idx:
            pass_events += pass_hist.IntegralAndError(lo_idx, hi_idx, errP)
            total_events += tot_hist.IntegralAndError(lo_idx, hi_idx, errT)

        var_pass += errP.value**2
        var_tot += errT.value**2
        mc_file.Close()

        if getattr(args, "debug_effmc", False):
            print(f"pass_events: {pass_events}")
            print(f"total_events: {total_events}")
    
    # stddev_eff = ((var_pass / (pass_events**2)) + (pass_events**2 * var_tot / (total_events**4)) - (2 * pass_events * var_pass / (total_events**3)))**0.5
    if not math.isfinite(total_events) or total_events <= 0:
        raise RuntimeError(
            f"Invalid MC efficiency denominator for flavour={flavour}, WP={wp}, "
            f"pT=[{bin_lo},{bin_hi}): total={total_events}, pass={pass_events}, "
            f"samples={mc_samples}"
        )
    if not math.isfinite(pass_events):
        raise RuntimeError(
            f"Non-finite MC pass yield for flavour={flavour}, WP={wp}, "
            f"pT=[{bin_lo},{bin_hi}): {pass_events}"
        )
    eff = pass_events / total_events
    stddev_eff = (eff * (1 - eff) / total_events) ** 0.5
    #stddev_eff = (eff*(1-eff)*var_tot / (total_events**2))**0.5

    if getattr(args, "debug_effmc", False):
        print("final values")
        print(f"pass_events: {pass_events}")
        print(f"std_dev_pass: {var_pass**0.5 :.4f}")
        print(f"total_events: {total_events}")
        print(f"std_dev_total: {var_tot**0.5 :.4f}")
        print(f"stddev_eff: {stddev_eff :.6f}")
        print(f"efficiency: {eff :.6f} ± {stddev_eff :.6f}")
    return f"{eff :.6f}", f"{stddev_eff :.6f}"


def get_mc_pass_fail_yields_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg="", zll_alt: bool = False):
    """Return (N_pass, N_fail) Zll yields for the given WP and pT slice.

    Zll is treated like the ttbar SL pT-efficiency inputs: read the
    tagger-aware jet1_pt histogram and integrate the requested pT bin.
    """
    root = _root_module()
    if reco_alg == "":
        reco_alg = args.reco_alg

    mc_zll = samples_utils.extract_MC_Zll_samples(
        args.samples, args.isRun2, isAlt=zll_alt
    )
    mc_samples = [s + ".root" for s in mc_zll.split(",") if s.strip()] if mc_zll else []

    if not mc_samples:
        raise RuntimeError(
            f"get_mc_pass_fail_yields_pt_sim: no Zll samples found "
            f"(zll_alt={zll_alt}, samples={args.samples!r})"
        )
    input_dir = fit_paths.input_dir_for_args(args)

    pass_events = 0.0
    fail_events = 0.0

    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{input_dir}/{sample_name}", "READ")
        if not mc_file or mc_file.IsZombie():
            raise RuntimeError(
                f"Cannot open Zll efficiency input '{input_dir}/{sample_name}' for "
                f"flavour={flavour}, WP={wp}, pT=[{bin_lo},{bin_hi})"
            )

        errP = ctypes.c_double(0.0)
        errF = ctypes.c_double(0.0)

        try:
            region_prefix = "pt_Zll_basic_final_{tagger}".format(
                tagger=getattr(args, "zll_tagger", "GN2v01")
            )
            pass_hist, fail_hist = get_pass_fail_histos(
                region_prefix, mc_file, args, wp, flavour
            )

            lo_idx, hi_idx = _pt_bin_indices_half_open(
                pass_hist, int(bin_lo), int(bin_hi)
            )
            if hi_idx >= lo_idx:
                pass_events += pass_hist.IntegralAndError(lo_idx, hi_idx, errP)
                fail_events += fail_hist.IntegralAndError(lo_idx, hi_idx, errF)
        except Exception as exc:
            raise RuntimeError(
                f"Failed Zll pass/fail lookup in '{input_dir}/{sample_name}' for "
                f"flavour={flavour}, WP={wp}, pT=[{bin_lo},{bin_hi}): {exc}"
            ) from exc
        finally:
            mc_file.Close()

    return float(pass_events), float(fail_events)


def get_mc_pass_fail_yields_pt_sim_allmc(flavour, args, wp, bin_lo, bin_hi, reco_alg=""):
    """Return (N_pass, N_fail) for a WP/pT slice across all MC samples.

    This uses the same sample resolution style as get_mc_eff_pt_sim and is
    used to build antiSF coefficients with a common denominator across all
    exclusive pass bins plus fail.
    """
    root = _root_module()
    if reco_alg == "":
        reco_alg = args.reco_alg

    mc_list = []
    mc_non_zll = samples_utils.extract_MC_samples(args.samples, args.isRun2)
    mc_zll = samples_utils.extract_MC_Zll_samples(args.samples, args.isRun2, isAlt=False)

    if mc_non_zll:
        mc_list += mc_non_zll.split(",")
    if mc_zll:
        mc_list += mc_zll.split(",")

    mc_samples = [s + ".root" for s in mc_list if s.strip()]
    if not mc_samples:
        raise RuntimeError("get_mc_pass_fail_yields_pt_sim_allmc: no MC samples resolved")
    input_dir = fit_paths.input_dir_for_args(args)

    pass_events = 0.0
    fail_events = 0.0

    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{input_dir}/{sample_name}", "READ")
        if not mc_file or mc_file.IsZombie():
            raise RuntimeError(
                f"Cannot open MC pass/fail input '{input_dir}/{sample_name}' for "
                f"flavour={flavour}, WP={wp}, pT=[{bin_lo},{bin_hi})"
            )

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
            region_prefix = "pt_Zll_basic_final_{tagger}".format(
                tagger=getattr(args, "zll_tagger", "GN2v01")
            )
            pass_hist, fail_hist = get_pass_fail_histos(
                region_prefix, mc_file, args, wp, flavour
            )
            lo_idx, hi_idx = _pt_bin_indices_half_open(
                pass_hist, int(bin_lo), int(bin_hi)
            )
            if hi_idx >= lo_idx:
                pass_events += pass_hist.Integral(lo_idx, hi_idx)
                fail_events += fail_hist.Integral(lo_idx, hi_idx)

        mc_file.Close()

    return float(pass_events), float(fail_events)




def get_pass_fail_histos(region_prefix, in_file, args, wp, flavour):
    """returns pass and fail histograms depending on region, flavour and WP"""
    return yield_io.get_pass_fail_histos(region_prefix, in_file, args, wp, flavour)
