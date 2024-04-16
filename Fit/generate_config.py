from __future__ import print_function, division
import ROOT as root
import argparse
import os


def main():
    parser = argparse.ArgumentParser(description="Process some integers.")
    parser.add_argument(
        "--config",
        dest="config_file",
        type=open,
        required=True,
        metavar="config.txt",
        help="TXT file with config file structure",
    )
    parser.add_argument(
        "--wp",
        dest="wp",
        type=str,
        default="85",
        metavar="85",
        help="WP being calibrated",
    )
    parser.add_argument(
        "--input_dir",
        dest="input_dir",
        type=str,
        default="/eos/user/d/dbaronmo/FTAG/FastFramesOutputs/",
        metavar="/path/to/input/histo/files",
        help="Path to directory with input histograms",
    )
    parser.add_argument(
        "--config_dir",
        dest="config_dir",
        type=str,
        default="configs",
        metavar="configs",
        help="Name of directory that will contain the configs",
    )
    parser.add_argument(
        "--fit_dir",
        dest="fit_dir",
        type=str,
        default="trex_output",
        metavar="trex_output",
        help="Name of directory that will contain TRExFitter output",
    )
    args = parser.parse_args()

    read_config(args.config_file, args)


def read_config(config_file, args):
    """reads the input configuration file
    modifies the parameters and creates a trexfitter configs"""
    out_file_name = output_config(args)
    with config_file as in_file, open(out_file_name, "w") as out_file:
        for line in in_file:
            line = fill_line(line, args)
            out_file.write(line)


def fill_line(line, args):
    """replace WP, input and output dir with arguments values"""
    if "{WP}" in line:
        line = line.replace("{WP}", args.wp)
    if "{input_dir}" in line:
        line = line.replace("{input_dir}", args.input_dir)
    if "{fit_dir}" in line:
        line = line.replace("{fit_dir}", args.fit_dir)
    if "{EFFMCB}" in line:
        line = line.replace("{EFFMCB}", get_mc_eff_sim("b", args))
    if "{EFFMCC}" in line:
        line = line.replace("{EFFMCC}", get_mc_eff_sim("c", args))
    if "{EFFMCL}" in line:
        line = line.replace("{EFFMCL}", get_mc_eff_sim("l", args))

    return line


def get_mc_eff(flavour, which_jet, args):
    """computes MC efficiency for different flavours
    in the b-enhanced region and c/l-enhanced region
    separately"""
    ttbar_mc_file = root.TFile.Open(f"{args.input_dir}/ttbar_2018.root", "READ")

    region_prefix = ""
    if "topLep" in which_jet:
        region_prefix = f"{which_jet}_pt_Electron_basic_final_B"
    elif "W" in which_jet:
        region_prefix = f"{which_jet}_pt_Muon_basic_final_B"
    else:
        print("Specify which jet to use in get_mc_eff")

    pass_hist_nm = f"NOSYS/jet_{region_prefix}_passWP{args.wp}_{flavour}"
    fail_hist_nm = f"NOSYS/jet_{region_prefix}_failWP{args.wp}_{flavour}"
    pass_hist = ttbar_mc_file.Get(pass_hist_nm)
    fail_hist = ttbar_mc_file.Get(fail_hist_nm)

    tot_hist = pass_hist.Clone()
    tot_hist.Add(fail_hist)

    eff_mc = pass_hist.Integral() / tot_hist.Integral()
    return str(eff_mc)


def get_mc_eff_sim(flavour, args):
    """computes MC efficiency for different flavours
    considering both b-enhanced and c/l-enhanced regions"""
    ttbar_mc_file = root.TFile.Open(f"{args.input_dir}/ttbar_2018.root", "READ")

    region_prefix = "topLep_pt_Electron_basic_final_B"
    pass_hist_b, fail_hist_b = get_pass_fail_histos(
        region_prefix, ttbar_mc_file, args, flavour
    )
    region_prefix = "W1_pt_Muon_basic_final_B"
    pass_hist_cl1, fail_hist_cl1 = get_pass_fail_histos(
        region_prefix, ttbar_mc_file, args, flavour
    )
    region_prefix = "W2_pt_Muon_basic_final_B"
    pass_hist_cl2, fail_hist_cl2 = get_pass_fail_histos(
        region_prefix, ttbar_mc_file, args, flavour
    )

    pass_hist = pass_hist_b.Clone()
    pass_hist_b.Add(pass_hist_cl1)
    pass_hist_b.Add(pass_hist_cl2)

    fail_hist = fail_hist_b.Clone()
    fail_hist_b.Add(fail_hist_cl1)
    fail_hist_b.Add(fail_hist_cl2)

    tot_hist = pass_hist.Clone()
    tot_hist.Add(fail_hist)

    eff_mc = pass_hist.Integral() / tot_hist.Integral()
    return str(eff_mc)


def get_pass_fail_histos(region_prefix, in_file, args, flavour):
    """returns pass and fail histograms depending on region, flavour and WP"""

    if "W1" in region_prefix:
        flavour = f"W1{flavour}"

    if "W2" in region_prefix:
        flavour = f"W2{flavour}"

    pass_hist_nm = f"NOSYS/jet_{region_prefix}_passWP{args.wp}_{flavour}"
    fail_hist_nm = f"NOSYS/jet_{region_prefix}_failWP{args.wp}_{flavour}"

    pass_hist = in_file.Get(pass_hist_nm)
    fail_hist = in_file.Get(fail_hist_nm)
    return pass_hist, fail_hist


def output_config(args):
    """create trexfitter config output dir and generates its name"""
    if not os.path.exists(args.config_dir):
        os.makedirs(args.config_dir)
    out_file_name = f"{args.config_dir}/config_{args.wp}.config"
    return out_file_name


if __name__ == "__main__":
    main()
