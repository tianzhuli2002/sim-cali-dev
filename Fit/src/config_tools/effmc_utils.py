import ROOT as root
import ctypes
import config_tools.samples_utils as samples_utils
import config_tools.yield_io as yield_io
debug_effmc = True

def _pt_bin_indices_half_open(hist, bin_lo: int, bin_hi: int):
    """Return ROOT bin indices implementing [bin_lo, bin_hi) on a pT axis."""
    return yield_io.pt_bin_indices_half_open(hist, bin_lo, bin_hi)


def _get_pass_fail_histos_ptsplits_zll(
    in_file,
    wp: str,
    flavour: str,
    bin_lo: int,
    bin_hi: int,
    tagger: str = "GN2v01",
):
    """Return Zll pass/fail templates for a specific pT bin from pTSplits outputs.

    This supports the histogram layout used by the LCali templates, where pT is
    encoded in the histogram name (e.g. jet1_SV_mass_pt20to50_...).
    """

    return yield_io.get_zll_ptsplits_pass_fail_histos(
        in_file, wp, flavour, bin_lo, bin_hi, tagger
    )


def get_mc_eff_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg="", zll_alt: bool = False):
    """computes MC pt-efficiency for different flavours
    considering both b-enhanced and c/l-enhanced regions"""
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

    pass_events = 0
    total_events = 0

    var_pass = 0
    var_tot = 0

    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{args.input_dir}/{sample_name}", "READ")
        use_ptsplits = False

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
            # Prefer pTSplits layout (used by LCali templates), where the pT bin
            # is encoded in the histogram name. Try the pTSplits layout first and
            # fall back to the legacy `pt_Zll_basic_final` jet1_pt layout if not
            # present (this matches the LCali input ROOT files layout).
            try:
                pass_hist_zll, fail_hist_zll = _get_pass_fail_histos_ptsplits_zll(
                    mc_file,
                    wp,
                    flavour,
                    int(bin_lo),
                    int(bin_hi),
                    getattr(args, "zll_gn2_tagger", "GN2v01"),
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

        if getattr(args, "debug_effmc", False):
            print(f"pass_events: {pass_events}")
            print(f"total_events: {total_events}")
    
    # stddev_eff = ((var_pass / (pass_events**2)) + (pass_events**2 * var_tot / (total_events**4)) - (2 * pass_events * var_pass / (total_events**3)))**0.5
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
    """Return (N_pass, N_fail) raw yields for the given WP pT-bin slice.

    Reads the pTSplits Zll histogram layout.  Only Zll samples are read;
    non-Zll MC contributions are skipped.  Use zll_alt=True to read the
    MadGraph alternative sample instead of the nominal (Sherpa) sample.
    """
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
    mc_non_zll = samples_utils.extract_MC_samples(args.samples, args.isRun2)
    mc_zll = samples_utils.extract_MC_Zll_samples(args.samples, args.isRun2, isAlt=False)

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
                #print("Trying pTSplits histogram layout for Zll sample,mc_file:", sample_name)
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




def get_pass_fail_histos(region_prefix, in_file, args, wp, flavour):
    """returns pass and fail histograms depending on region, flavour and WP"""
    return yield_io.get_pass_fail_histos(region_prefix, in_file, args, wp, flavour)
