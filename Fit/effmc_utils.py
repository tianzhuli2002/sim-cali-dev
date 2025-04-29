import ROOT as root
import samples_utils


def get_mc_eff_pt(flavour, which_jet, args, wp, bin_lo, bin_hi):
    """computes MC pt-efficiency for different flavours
    in the b-enhanced region and c/l-enhanced region
    separately"""
    mc_samples = [
        i + ".root"
        for i in samples_utils.extract_MC_samples(args.samples, args.split).split(",")
    ]

    pass_events = 0
    total_events = 0
    for sample_name in mc_samples:
        # Make sure the pT spectrum is from the inclusive file
        if args.split is True:
            input_dir_eff = args.input_dir
            input_dir_eff = input_dir_eff.replace("splitByPt", "all")
            sample_name_eff = sample_name.replace("_splitByPt", "")

        mc_file = root.TFile.Open(f"{input_dir_eff}/{sample_name_eff}", "READ")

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
    return str(pass_events / total_events)


def get_mc_eff_pt_sim(flavour, args, wp, bin_lo, bin_hi):
    """computes MC pt-efficiency for different flavours
    considering both b-enhanced and c/l-enhanced regions"""
    mc_samples = [
        i + ".root"
        for i in samples_utils.extract_MC_samples(args.samples, args.split).split(",")
    ]
    print(mc_samples)

    pass_events = 0
    total_events = 0
    for sample_name in mc_samples:
        # Make sure the pT spectrum is from the inclusive file
        if args.split is True:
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

        pass_events += pass_hist.Integral(
            pass_hist.FindBin(bin_lo), pass_hist.FindBin(bin_hi)
        )
        total_events += tot_hist.Integral(
            tot_hist.FindBin(bin_lo), tot_hist.FindBin(bin_hi)
        )
    return str(pass_events / total_events)


def get_mc_eff(flavour, which_jet, args, wp):
    """computes MC efficiency for different flavours
    in the b-enhanced region and c/l-enhanced region
    separately"""
    mc_samples = [
        i + ".root"
        for i in samples_utils.extract_MC_samples(args.samples, args.split).split(",")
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
    return str(pass_events / total_events)


def get_mc_eff_sim(flavour, args, wp):
    """computes MC efficiency for different flavours
    considering both b-enhanced and c/l-enhanced regions"""
    mc_samples = [
        i + ".root"
        for i in samples_utils.extract_MC_samples(args.samples, args.split).split(",")
    ]

    pass_events = 0
    total_events = 0
    for sample_name in mc_samples:
        input_dir_eff = args.input_dir
        input_dir_eff = input_dir_eff.replace("splitByPt", "all")
        sample_name_eff = sample_name.replace("_splitByPt", "")

        print(f"Opening {input_dir_eff}/{sample_name_eff}")
        mc_file = root.TFile.Open(f"{input_dir_eff}/{sample_name_eff}", "READ")

        region_prefix = "bLep_HyPER_pt_Electron_basic_final_B"
        pass_hist_b, fail_hist_b = get_pass_fail_histos(
            region_prefix, mc_file, args, wp, flavour
        )
        region_prefix = "W1_HyPER_pt_Muon_basic_final_B"
        pass_hist_cl1, fail_hist_cl1 = get_pass_fail_histos(
            region_prefix, mc_file, args, wp, flavour
        )
        region_prefix = "W2_HyPER_pt_Muon_basic_final_B"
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
    return str(pass_events / total_events)


def get_pass_fail_histos(region_prefix, in_file, args, wp, flavour):
    """returns pass and fail histograms depending on region, flavour and WP"""

    if "W1" in region_prefix:
        flavour = f"W1{flavour}"

    if "W2" in region_prefix:
        flavour = f"W2{flavour}"

    pass_hist_nm = f"NOSYS/jet_{region_prefix}_passWP{wp}_{flavour}"
    fail_hist_nm = f"NOSYS/jet_{region_prefix}_failWP{wp}_{flavour}"

    pass_hist = in_file.Get(pass_hist_nm)
    fail_hist = in_file.Get(fail_hist_nm)
    return pass_hist, fail_hist
