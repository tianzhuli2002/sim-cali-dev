import samples_utils
import arguments_utils
import effmc_utils
import os
import yaml
import itertools


def main():
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    # Set input paramters to values given by settings.ini
    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        print("Please, provide settings.ini file")
        exit(1)

    if args.split is True:
        args.input_dir = args.input_dir + "/splitByPt/"
    else:
        args.input_dir = args.input_dir + "/all/"

    # Make some sanity checks about the samples passed
    samples_utils.check_samples(args.samples)

    # Read config file template
    dict_template = load_template(args.config_file, args)

    # Generate new config for given WP and pt binning
    wps = args.working_points["wp"]
    for wp in wps:
        print(f"=== Generating config for wp={wp}%...")
        build_config(dict_template, args, wp)


def load_template(config_file, args):
    """load the template configuration file
    and return a dictionary"""
    if args.split is False:
        config_file = config_file.replace("_pt_binned", "")

    with open(config_file, "r") as yaml_file:
        dict_template = yaml.load(yaml_file, Loader=yaml.FullLoader)
    return dict_template


def build_config(dict_template, args, wp):
    """read the input configuration file template
    modifies the parameters and creates a trexfitter config"""

    job_block = fill_job_block(dict_template["JobBlock"][0], args, wp)
    fit_block = fill_fit_block(dict_template["FitBlock"][0], args)
    region_block_list = fill_region_block(dict_template["RegionsBlock"], args)
    sample_block_list = fill_sample_block(dict_template["SamplesBlock"], args, wp)
    normfa_block_list = fill_normfa_block(dict_template["NormFactorBlock"], args, wp)

    out_file_name = output_config(args, wp)
    write_out_config(
        out_file_name,
        job_block,
        fit_block,
        region_block_list,
        sample_block_list,
        normfa_block_list,
    )


def fill_job_block(jobdict, args, wp):
    """read the job block settings and add the custom values
    and write into the final config"""
    job_block = jobdict.copy()

    job_block["Job"] = fill_line(jobdict["Job"], args, wp)
    if args.split is False:
        job_block["Job"] = job_block["Job"] + "_inclusive"
    job_block["HistoPath"] = fill_line(jobdict["HistoPath"], args, wp)
    job_block["Label"] = fill_line(jobdict["Label"], args, wp)
    job_block["OutputDir"] = fill_line(jobdict["OutputDir"], args, wp)
    return job_block


def fill_fit_block(fitdict, args):
    """read the fit block settings and write to final config"""
    return fitdict


def fill_region_block(dict_list, args):
    """read the region block settings
    and fill fit parameter values"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
        jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    for reg_dic in dict_list:
        if "B_ENHANCED" in reg_dic["Region"]:
            b_enhanced_list.append(reg_dic)
        else:
            lc_enhanced_list.append(reg_dic)

    regions_list = []
    # b-enhanced loop
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for reg_dic in b_enhanced_list:
            filled_reg = reg_dic.copy()
            filled_reg["Region"] = fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
            filled_reg["Label"] = fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
            regions_list.append(filled_reg)

    # cl-enhanced permutations
    for r in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        ptW1_lo = str(jet_pt[r[1]][0])
        ptW1_hi = str(jet_pt[r[1]][1])
        ptW2_lo = str(jet_pt[r[0]][0])
        ptW2_hi = str(jet_pt[r[0]][1])
        for reg_dic in lc_enhanced_list:
            filled_reg = reg_dic.copy()
            filled_reg["Region"] = (
                f"{filled_reg['Region']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
            )
            filled_reg["Label"] = (
                f"{filled_reg['Label']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
            )
            regions_list.append(filled_reg)
    return regions_list


def fill_sample_block(dict_list, args, wp):
    """read the sample block settings and write to final config"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
        jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    for samp_dic in dict_list:
        if "clenh_" in samp_dic["Sample"]:
            lc_enhanced_list.append(samp_dic)
        else:
            b_enhanced_list.append(samp_dic)

    samples_list = []
    # b-enhanced loop
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for samp_dic in b_enhanced_list:
            filled_samp = samp_dic.copy()
            filled_samp["Sample"] = fill_pt_range(samp_dic["Sample"], bin_lo, bin_hi)
            filled_samp["Title"] = fill_pt_range(samp_dic["Title"], bin_lo, bin_hi)
            filled_samp["Regions"] = fill_pt_range(samp_dic["Regions"], bin_lo, bin_hi)
            filled_samp["HistoNames"] = fill_pt_range(
                samp_dic["HistoNames"], bin_lo, bin_hi
            )
            filled_samp["HistoNames"] = fill_line(filled_samp["HistoNames"], args, wp)
            filled_samp["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, wp)
            samples_list.append(filled_samp)

    # cl-enhanced permutations
    for r in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        ptW1_lo = str(jet_pt[r[1]][0])
        ptW1_hi = str(jet_pt[r[1]][1])
        ptW2_lo = str(jet_pt[r[0]][0])
        ptW2_hi = str(jet_pt[r[0]][1])
        for samp_dic in lc_enhanced_list:
            filled_samp = samp_dic.copy()
            filled_samp["Sample"] = (
                f"{filled_samp['Sample']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
            )
            filled_samp["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, wp)
            pt_suff = ""
            if args.split is True:
                pt_suff = f"_ptW1_{ptW1_lo}to{ptW1_hi}_ptW2_{ptW2_lo}to{ptW2_hi}"
            filled_samp["HistoNames"] = f"{filled_samp['HistoNames']}{pt_suff}"
            filled_samp["HistoNames"] = fill_line(filled_samp["HistoNames"], args, wp)
            filled_samp["Regions"] = (
                f"{filled_samp['Regions']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
            )
            samples_list.append(filled_samp)
    return samples_list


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
            print(f"NormFactor named {norm_dic['NormFactor']} format not allowed")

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
                "SF", jet_pt, samples_list, jet_flavour, bin_lo, bin_hi
            )
            filled_normfactor["Samples"] = filled_sample_list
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
                "SquaredSF", jet_pt, samples_list, jet_flavour, bin_lo, bin_hi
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
                "AntiSF", jet_pt, samples_list, jet_flavour, bin_lo, bin_hi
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

    overall_norm = {
        "NormFactor": "Norm.",
        "Min": 0,
        "Max": 10,
        "Nominal": 1,
        "Samples": "*",
    }

    normfa_list.append(overall_norm)
    return normfa_list


def pt_binned_samples_list(which_sf, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi):
    """check sample list associated to a norm factor
    return a list that accounts for flavour and pt of jet"""

    filled_sample_list = ""
    for samp in samples_list:
        if samp.startswith("clenh_"):
            if which_sf == "SF":
                mod_samp = two_dimension_flavour_SF(
                    samp, jet_pt, jet_flavour, bin_lo, bin_hi
                )
                filled_sample_list = filled_sample_list + f",{mod_samp}"
            if which_sf == "AntiSF":
                mod_samp = two_dimension_flavour_AntiSF(
                    samp, jet_pt, jet_flavour, bin_lo, bin_hi
                )
                filled_sample_list = filled_sample_list + f",{mod_samp}"
        else:
            filled_sample_list = f"{samp}_{bin_lo}_{bin_hi}"
    return filled_sample_list


def two_dimension_flavour_SF(samp, jet_pt, jet_flavour, bin_lo, bin_hi):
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
                perm_samples = (
                    perm_samples + f"{samp}_{bin_lo}{bin_hi}_{value[0]}{value[1]},"
                )
        if flav_match[0] == 1:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                perm_samples = (
                    perm_samples + f"{samp}_{value[0]}{value[1]}_{bin_lo}{bin_hi},"
                )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo == value[0]:
                continue
            if bin_lo < value[0]:
                continue
            perm_samples = (
                perm_samples + f"{samp}_{bin_lo}{bin_hi}_{value[0]}{value[1]},"
            )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo == value[0]:
                continue
            if value[0] < bin_lo:
                continue
            perm_samples = (
                perm_samples + f"{samp}_{value[0]}{value[1]}_{bin_lo}{bin_hi},"
            )

    # this can be bxl, blx, bxc, bcx, cxb, cbx, cxl, clx, lxb, lbx, lxc, lcx
    # position of x does not matter, only one solution
    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for key, value in jet_pt.items():
                if bin_lo < value[0]:
                    continue
                perm_samples = (
                    perm_samples + f"{samp}_{bin_lo}{bin_hi}_{value[0]}{value[1]},"
                )
        if flav_match[0] == 1:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                perm_samples = (
                    perm_samples + f"{samp}_{value[0]}{value[1]}_{bin_lo}{bin_hi},"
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
                    perm_samples = (
                        perm_samples + f"{samp}_{bin_lo}{bin_hi}_{value[0]}{value[1]},"
                    )
            if x_position == match + 1 and match == 1:
                for key, value in jet_pt.items():
                    if value[0] < bin_lo:
                        continue
                    perm_samples = (
                        perm_samples + f"{samp}_{value[0]}{value[1]}_{bin_lo}{bin_hi},"
                    )

    return perm_samples


def two_dimension_flavour_AntiSF(samp, jet_pt, jet_flavour, bin_lo, bin_hi):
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
            perm_samples = (
                perm_samples + f"{samp}_{bin_lo}{bin_hi}_{value[0]}{value[1]},"
            )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo == value[0]:
                continue
            if value[0] < bin_lo:
                continue
            perm_samples = (
                perm_samples + f"{samp}_{value[0]}{value[1]}_{bin_lo}{bin_hi},"
            )

    # this can be bxl, blx, bxc, bcx, cxb, cbx, cxl, clx, lxb, lbx, lxc, lcx
    # position of jet that failed tagging is either 0 or 2
    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for key, value in jet_pt.items():
                if bin_lo < value[0]:
                    continue
                perm_samples = (
                    perm_samples + f"{samp}_{bin_lo}{bin_hi}_{value[0]}{value[1]},"
                )
        if flav_match[0] == 2:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                perm_samples = (
                    perm_samples + f"{samp}_{value[0]}{value[1]}_{bin_lo}{bin_hi},"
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
                    perm_samples = (
                        perm_samples + f"{samp}_{bin_lo}{bin_hi}_{value[0]}{value[1]},"
                    )
            if x_position != match + 1 and match == 2:
                for key, value in jet_pt.items():
                    if value[0] < bin_lo:
                        continue
                    perm_samples = (
                        perm_samples + f"{samp}_{value[0]}{value[1]}_{bin_lo}{bin_hi},"
                    )

    return perm_samples


def write_out_config(
    out_file_name,
    job_block,
    fit_block,
    region_block_list,
    sample_block_list,
    normfa_block_list,
):
    """take all the filled blocks and write them into output config"""
    write_block(out_file_name, job_block, "Job")
    write_block(out_file_name, fit_block, "Fit")
    for reg in region_block_list:
        write_block(out_file_name, reg, "Region")
    for samp in sample_block_list:
        write_block(out_file_name, samp, "Sample")
    for nf in normfa_block_list:
        write_block(out_file_name, nf, "NormFactor")


def write_block(out_file_name, block_dict, first_block_line):
    """write blocks into a trex-fitter config file"""

    # Job block is the first to be written
    # other block are appended to the file created
    open_mode = "a"
    if first_block_line == "Job":
        open_mode = "w"

    with open(out_file_name, open_mode) as out_file:
        if first_block_line != "Job":
            out_file.write("\n")
        for keys, values in block_dict.items():
            if keys == first_block_line:
                line = f"{keys}: {values}\n"
            else:
                line = f"  {keys}: {values}\n"
            out_file.write(line)


def fill_pt_range(line, bin_lo, bin_hi):
    """replace low and hig pt values"""
    if "{Bin_lo}" in line:
        line = line.replace("{Bin_lo}", str(bin_lo))
    if "{Bin_hi}" in line:
        line = line.replace("{Bin_hi}", str(bin_hi))
    return line


def fill_line(line, args, wp, bin_lo=-99, bin_hi=-99):
    """replace WP, input and output dir with arguments values"""
    if "{WP}" in line:
        line = line.replace("{WP}", wp)
    if "{input_dir}" in line:
        line = line.replace("{input_dir}", args.input_dir)
    if "{fit_dir}" in line:
        line = line.replace("{fit_dir}", args.fit_dir)
    if "{EFFMCB}" in line:
        if args.split is True:
            line = line.replace(
                "{EFFMCB}", effmc_utils.get_mc_eff_pt_sim("b", args, wp, bin_lo, bin_hi)
            )
        else:
            line = line.replace("{EFFMCB}", effmc_utils.get_mc_eff_sim("b", args, wp))
    if "{EFFMCC}" in line:
        if args.split is True:
            line = line.replace(
                "{EFFMCC}", effmc_utils.get_mc_eff_pt_sim("c", args, wp, bin_lo, bin_hi)
            )
        else:
            line = line.replace("{EFFMCC}", effmc_utils.get_mc_eff_sim("c", args, wp))
    if "{EFFMCL}" in line:
        if args.split is True:
            line = line.replace(
                "{EFFMCL}", effmc_utils.get_mc_eff_pt_sim("l", args, wp, bin_lo, bin_hi)
            )
        else:
            line = line.replace("{EFFMCL}", effmc_utils.get_mc_eff_sim("l", args, wp))
    if "{MCsamples}" in line:
        line = line.replace(
            "{MCsamples}", samples_utils.extract_MC_samples(args.samples, args.split)
        )
    if "{data}" in line:
        line = line.replace(
            "{data}", samples_utils.extract_data(args.samples, args.split)
        )

    return line


def output_config(args, wp):
    """create trexfitter config output dir and generates its name"""
    if not os.path.exists(args.config_dir):
        os.makedirs(args.config_dir)
    out_file_name = f"{args.config_dir}/config_{wp}.config"
    fit_mode = ""
    if args.split is False:
        fit_mode = "_inclusive"
    out_file_name = f"{args.config_dir}/config_{wp}{fit_mode}.config"
    return out_file_name


if __name__ == "__main__":
    main()
