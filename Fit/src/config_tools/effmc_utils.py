import ROOT as root
import config_tools.samples_utils as samples_utils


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

        pass_events += pass_hist.Integral(
            pass_hist.FindBin(bin_lo), pass_hist.FindBin(bin_hi)
        )
        total_events += tot_hist.Integral(
            tot_hist.FindBin(bin_lo), tot_hist.FindBin(bin_hi)
        )
    return f"{pass_events / total_events :.4f}"


def get_mc_eff_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg=""):
    """computes MC pt-efficiency for different flavours
    considering both b-enhanced and c/l-enhanced regions"""
    if reco_alg == "":
        reco_alg = args.reco_alg

    mc_samples = [
        i + ".root"
        for i in samples_utils.extract_MC_samples(
            args.samples, args.split, args.isRun2
        ).split(",")
    ]

    # if args.fitherwig:
    #    base_name = "ttbar_herwig"
    #    if args.isRun2:
    #        base_name = base_name+"_run2.root"
    #    else:
    #        base_name = base_name+"_run3.root"
    #    mc_samples = [base_name]

    pass_events = 0
    total_events = 0

    for sample_name in mc_samples:

        mc_file = root.TFile.Open(f"{args.input_dir}/{sample_name}", "READ")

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

        tot_hist = pass_hist.Clone()

        tot_hist.Add(fail_hist)

        pass_events += pass_hist.Integral(
            pass_hist.FindBin(bin_lo), pass_hist.FindBin(bin_hi)
        )

        total_events += tot_hist.Integral(
            tot_hist.FindBin(bin_lo), tot_hist.FindBin(bin_hi)
        )

        print("debug5")
        print(f"pass_events: {pass_events}")
        print(f"total_events: {total_events}")
    print("final values")
    print(f"pass_events: {pass_events}")
    print(f"total_events: {total_events}")
    return f"{pass_events / total_events :.4f}"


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
    return f"{pass_events / total_events :.4f}"


def get_pass_fail_histos(region_prefix, in_file, args, wp, flavour):
    """returns pass and fail histograms depending on region, flavour and WP"""

    if "W1" in region_prefix:
        flavour = f"W1{flavour}"

    if "W2" in region_prefix:
        flavour = f"W2{flavour}"

    if args.doPCBT:
        which_wp = "PCBTWP"
    else:
        which_wp = "WP"
    
    if "Electron" in region_prefix:
        region_dir = "Electron" + region_prefix.split("Electron", 1)[-1]
    elif "Muon" in region_prefix:
        region_dir = "Muon"     + region_prefix.split("Muon", 1)[-1]

    pass_hist_nm = f"NOSYS/{region_dir}_pass{which_wp}{wp}_{flavour}/jet_{region_prefix}_pass{which_wp}{wp}_{flavour}"
    fail_hist_nm = f"NOSYS/{region_dir}_fail{which_wp}{wp}_{flavour}/jet_{region_prefix}_fail{which_wp}{wp}_{flavour}"

    print(f"Getting histograms {pass_hist_nm} and {fail_hist_nm}")
    print(f"from file {in_file.GetName()}")
    print(f"for flavour {flavour} and WP {wp}")
    print(f"for region {region_prefix}")

    pass_hist = in_file.Get(pass_hist_nm)
    fail_hist = in_file.Get(fail_hist_nm)
    return pass_hist, fail_hist
