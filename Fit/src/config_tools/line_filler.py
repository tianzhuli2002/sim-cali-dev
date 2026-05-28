from messages import fail
import config_tools.samples_utils as samples_utils
import config_tools.effmc_utils as effmc_utils
import plot_tools.readCDI as readCDI
import itertools
from itertools import product
import re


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
        elif args.fitherwig is True:
            job_block["Job"] = job_block["Job"] + "_altMC"
        
        wps = args.working_points["wp"]

        # collect jet_pt entries like pt1, pt2, pt3, ... and sort by the number
        pt_items = []
        for k, v in args.jet_pt.items():
            m = re.fullmatch(r"pt(\d+)", k)
            pt_items.append((int(m.group(1)), v[0], v[1]))

        pt_items.sort(key=lambda x: x[0])  # sort by pt index

        job_block["POI"] = ",".join(
            f"SF{flav}_pcbt{wp}_{pt_low}_{pt_high}"
            for wp in wps
            for _, pt_low, pt_high in pt_items
            for flav in ("b", "l", "c")
        )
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

    flavs = ["b", "l", "c"]

    if args.fixed_SFcharm:
        flavs.remove("c")
    if args.fixed_SFbottom:
        flavs.remove("b")
    if args.fixed_SFlight:
        flavs.remove("l")

    if fit_block.get("doLHscan") == "SF":
        fit_block["doLHscan"] = ",".join(
            [
                f"SF{flav}_pcbt{wp}_{pt_low}_{pt_high}"
                for wp in wps
                for _, pt_low, pt_high in pt_items
                for flav in flavs
            ]
        )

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
    for reg_dic in dict_list:
        if "B_ENHANCED" in reg_dic["Region"]:
            b_enhanced_list.append(reg_dic)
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
            if "FAIL" in reg_dic["Region"]:
                for keySplitVar, valueSplitVar in args.bLep_split_var_bins.items():
                    b_reg_dic = b_enhanced_region_filler(args, value, reg_dic, wps, split_var_bin=valueSplitVar)
                    if isinstance(b_reg_dic, list):
                        for reg in b_reg_dic:
                            regions_list.append(reg)
                    else:
                        regions_list.append(b_reg_dic)
            else:
                b_reg_dic = b_enhanced_region_filler(args, value, reg_dic, wps)
                if isinstance(b_reg_dic, list):
                    for reg in b_reg_dic:
                        regions_list.append(reg)
                else:
                    regions_list.append(b_reg_dic)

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


def b_enhanced_region_filler(args, pTbin, reg_dic, wps, split_var_bin=None):
    """return a b-enhanced region dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    if split_var_bin is not None:
        split_var_lo = split_var_bin[0]
        split_var_hi = split_var_bin[1]
        filled_reg["Label"]     = fill_pt_split_var_range(args, reg_dic["Label"], bin_lo, bin_hi, split_var_lo, split_var_hi)
        filled_reg["Region"]    = fill_pt_split_var_range(args, reg_dic["Region"], bin_lo, bin_hi, split_var_lo, split_var_hi)
    else:
        filled_reg["Label"]     = fill_pt_split_var_range(args, reg_dic["Label"], bin_lo, bin_hi)
        filled_reg["Region"]    = fill_pt_split_var_range(args, reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)
    
    if args.doPCBT:
        if "FAIL" in filled_reg["Region"]:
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
            filled_reg_pcbt["Region"] = fill_line_PCBT(
                filled_reg_pcbt["Region"], args, wp1=wp_perm[0], wp2=wp_perm[1]
            )
            filled_reg_pcbt["Label"] = filled_reg_pcbt["Label"].replace(
                "2 b-tagged", f"{wp_perm[0]}_{wp_perm[1]}"
            )
            if float(wp_perm[0]) < 100 and float(wp_perm[1]) < 100:
                filled_reg_pcbt["Binning"] = "-1000,26000"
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
    for samp_dic in dict_list:
        if "clenh_" in samp_dic["Sample"]:
            if args.doPCBT:
                if "clenh_2B_" in samp_dic["Sample"]:
                    lc_enhanced_list.append(samp_dic)
            else:
                lc_enhanced_list.append(samp_dic)
        else:
            b_enhanced_list.append(samp_dic)

    samples_list = []
    # b-enhanced loop
    for key, value in jet_pt.items():
        for samp_dic in b_enhanced_list:
            is_data = "data" in samp_dic.get("Sample", "").lower() 
            is_untagged = "fail" in samp_dic.get("Sample", "").lower() or "untagged" in samp_dic.get("Sample", "").lower()

            if is_data and not is_untagged:
                # run only once, with no bLep split if not untagged bin
                b_samp_dic = b_enhanced_sample_filler(args, value, [0,0], samp_dic, wp)

                if isinstance(b_samp_dic, list):
                    samples_list.extend(b_samp_dic)
                else:
                    samples_list.append(b_samp_dic)

            else:
                for keySplitVar, valueSplitVar in args.bLep_split_var_bins.items():
                    b_samp_dic = b_enhanced_sample_filler(args, value, valueSplitVar, samp_dic, wp)

                    if isinstance(b_samp_dic, list):
                        samples_list.extend(b_samp_dic)
                    else:
                        samples_list.append(b_samp_dic)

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


def b_enhanced_sample_filler(args, pTbin, split_var_bin, samp_dic, wp):
    """return a sample for b-enhanced reg dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    split_var_lo = split_var_bin[0]
    split_var_hi = split_var_bin[1]

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = fill_pt_split_var_range(args, samp_dic["Sample"], bin_lo, bin_hi, split_var_lo, split_var_hi)
    filled_samp["Title"] = fill_pt_split_var_range(args, samp_dic["Title"], bin_lo, bin_hi, split_var_lo, split_var_hi)
    filled_samp["Regions"] = fill_pt_split_var_range(args, samp_dic["Regions"], bin_lo, bin_hi, split_var_lo, split_var_hi)
    filled_samp["HistoNames"] = fill_pt_split_var_range(args, samp_dic["HistoNames"], bin_lo, bin_hi, split_var_lo, split_var_hi)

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
    Norm_bLep_list = []
    Norm_W_list = []
    for norm_dic in dict_list:
        if norm_dic["NormFactor"].startswith("SF"):
            SF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("SquaredSF"):
            SquareSF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("SquaredAntiSF"):
            SquareAntiSF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("Anti"):
            AntiSF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("Norm_bLep"):
            Norm_bLep_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("Norm_W"):
            Norm_W_list.append(norm_dic)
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
            for wp in wps:
                filled_normfactor_pcbt = filled_normfactor.copy()
                filled_normfactor_pcbt["NormFactor"] = (
                    f"{filled_normfactor_pcbt['NormFactor']}_pcbt{wp}_{bin_lo}_{bin_hi}"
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
                filled_normfactor_pcbt["Samples"] = filled_sample_list
                if jet_flavour == "l" and wp == "65" and args.float_SFlight_65WP is False:
                    filled_normfactor_pcbt["Max"] = 1
                    filled_normfactor_pcbt["Min"] = 1

                if args.fitherwig and ((jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True)):
                    effMC, _ = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wp, bin_lo, bin_hi)
                    eff_Herwig, _ = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wp, bin_lo, bin_hi, isHerwig=True)

                    truth_SF = float(eff_Herwig)/float(effMC)
                    filled_normfactor_pcbt["Nominal"] = round(truth_SF, 6)
                    filled_normfactor_pcbt["Min"] = round(truth_SF, 6)
                    filled_normfactor_pcbt["Max"] = round(truth_SF, 6)
                elif (jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True):
                    filled_normfactor_pcbt["Min"] = round(readCDI.get_cdi_sf_for_bin(args, jet_flavour, wp, bin_lo, bin_hi), 6)
                    filled_normfactor_pcbt["Max"] = round(readCDI.get_cdi_sf_for_bin(args, jet_flavour, wp, bin_lo, bin_hi), 6)
                    filled_normfactor_pcbt["Nominal"] = round(readCDI.get_cdi_sf_for_bin(args, jet_flavour, wp, bin_lo, bin_hi), 6)

                normfa_list.append(filled_normfactor_pcbt)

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
            AntiSF_PCBT, truth_AntiSF = get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi)
            
            if args.fitherwig and ((jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True)):
                filled_normfactor["Nominal"] = round(truth_AntiSF, 6)
                filled_normfactor["Min"] = round(truth_AntiSF, 6)
                filled_normfactor["Max"] = round(truth_AntiSF, 6)

                filled_normfactor.pop("Expression", None)
            elif (jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True):
                filled_normfactor["Min"] = round(truth_AntiSF, 6)
                filled_normfactor["Max"] = round(truth_AntiSF, 6)
                filled_normfactor["Nominal"] = round(truth_AntiSF, 6)
                filled_normfactor.pop("Expression", None)
            else:
                filled_normfactor["Expression"] = AntiSF_PCBT
            normfa_list.append(filled_normfactor)

    # here we deal with the Square SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SquareSF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SquaredSF")[2]
            for wp in wps:
                filled_normfactor_pcbt = filled_normfactor.copy()
                filled_normfactor_pcbt["NormFactor"] = (
                    f"{filled_normfactor_pcbt['NormFactor']}_pcbt{wp}_{bin_lo}_{bin_hi}"
                )
                samples_list = filled_normfactor_pcbt["Samples"]
                filled_normfactor_pcbt["Samples"] = (
                    f"{filled_normfactor_pcbt['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
                )
                filled_normfactor_pcbt["Samples"] = fill_line_PCBT(
                    filled_normfactor_pcbt["Samples"], args, wp1=wp, wp2=wp
                )
                if args.fitherwig and ((jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True)):
                    effMC, _ = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wp, bin_lo, bin_hi)
                    eff_Herwig, _ = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wp, bin_lo, bin_hi, isHerwig=True)

                    truth_SF_squared = (float(eff_Herwig)/float(effMC))**2
                    filled_normfactor_pcbt["Nominal"] = round(truth_SF_squared, 6)
                    filled_normfactor_pcbt["Min"] = round(truth_SF_squared, 6)
                    filled_normfactor_pcbt["Max"] = round(truth_SF_squared, 6)

                    filled_normfactor_pcbt.pop("Expression", None)
                elif (jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True):
                    filled_normfactor_pcbt["Min"] = round(readCDI.get_cdi_sf_for_bin(args, jet_flavour, wp, bin_lo, bin_hi)**2, 6)
                    filled_normfactor_pcbt["Max"] = round(readCDI.get_cdi_sf_for_bin(args, jet_flavour, wp, bin_lo, bin_hi)**2, 6)
                    filled_normfactor_pcbt["Nominal"] = round(readCDI.get_cdi_sf_for_bin(args, jet_flavour, wp, bin_lo, bin_hi)**2, 6)

                    filled_normfactor_pcbt.pop("Expression", None)
                else:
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
                    ].replace("SFl", f"SFl_pcbt{wp}_{bin_lo}_{bin_hi}")
                normfa_list.append(filled_normfactor_pcbt)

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
            AntiSFSquared_PCBT, truth_AntiSF_squared = get_antiSF_pcbt(
                args, wps, jet_flavour, bin_lo, bin_hi, option=2
            )

            if args.fitherwig and ((jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True)):
                filled_normfactor["Nominal"] = round(truth_AntiSF_squared, 6)
                filled_normfactor["Min"] = round(truth_AntiSF_squared, 6)
                filled_normfactor["Max"] = round(truth_AntiSF_squared, 6)

                filled_normfactor.pop("Expression", None)
            elif (jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True):
                filled_normfactor["Min"] = round(truth_AntiSF_squared, 6)
                filled_normfactor["Max"] = round(truth_AntiSF_squared, 6)  
                filled_normfactor["Nominal"] = round(truth_AntiSF_squared, 6)

                filled_normfactor.pop("Expression", None)
            else:
                filled_normfactor["Expression"] = AntiSFSquared_PCBT
            normfa_list.append(filled_normfactor)

    #And now the norm factors per flavour/pT
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]  
        for normfactor_dic in Norm_bLep_list:
            filled_normfactor = normfactor_dic.copy()

            jet_flavour = filled_normfactor["NormFactor"].partition("Norm_bLep_")[2]

            filled_normfactor["NormFactor"] = (
                f"{filled_normfactor['NormFactor']}_{bin_lo}_{bin_hi}"
            )
            samples_list = filled_normfactor["Samples"]
            filled_sample_list = pt_binned_samples_list_norm(
                args,
                jet_pt,
                samples_list,
                jet_flavour,
                bin_lo,
                bin_hi,
                wps,
            )
            filled_normfactor["Samples"] = filled_sample_list

            if args.fitherwig and ((jet_flavour == "c" and args.fixed_NFcharm is True) or (jet_flavour == "l" and args.fixed_NFlight is True) or (jet_flavour == "b" and args.fixed_NFbottom is True)):
                #TO DO: change function, should not rely on eta histograms to exist
                totalMC = effmc_utils.get_tot_events_pt_eta(jet_flavour, args, wps[0], bin_lo, bin_hi, eta_lo=0, eta_hi=2.5)
                totalHerwig = effmc_utils.get_tot_events_pt_eta(jet_flavour, args, wps[0], bin_lo, bin_hi, eta_lo=0, eta_hi=2.5, isHerwig=True)

                truth_Norm = totalHerwig/totalMC
                filled_normfactor["Nominal"] = round(truth_Norm, 6)
                filled_normfactor["Min"] = round(truth_Norm, 6)
                filled_normfactor["Max"] = round(truth_Norm, 6)
            elif (jet_flavour == "c" and args.fixed_NFcharm is True) or (jet_flavour == "l" and args.fixed_NFlight is True) or (jet_flavour == "b" and args.fixed_NFbottom is True):
                filled_normfactor["Min"] = 1
                filled_normfactor["Max"] = 1

            
            normfa_list.append(filled_normfactor)
        
        for normfactor_dic in Norm_W_list:
            filled_normfactor1 = normfactor_dic.copy()
            jet_flavour = filled_normfactor1["NormFactor"].partition("Norm_W_")[2]

            for key2, value2 in jet_pt.items():
                filled_normfactor = filled_normfactor1.copy()
                bin_lo2 = value2[0]
                bin_hi2 = value2[1]
                if bin_hi2 > bin_hi:
                    continue

                filled_normfactor["NormFactor"] = (
                    f"{filled_normfactor['NormFactor']}_{bin_lo}{bin_hi}_{bin_lo2}{bin_hi2}"
                )
                samples_list = filled_normfactor["Samples"]
                filled_sample_list = pt_binned_samples_list_norm_cl(
                    args,
                    samples_list,
                    bin_lo,
                    bin_hi,
                    bin_lo2,
                    bin_hi2,
                    wps,
                )
                filled_normfactor["Samples"] = filled_sample_list

                if args.fitherwig and ((jet_flavour == "cc" and args.fixed_NFcharm is True) or (jet_flavour == "ll" and args.fixed_NFlight is True) or (jet_flavour == "bb" and args.fixed_NFbottom is True) or ((jet_flavour == "cl" or jet_flavour == "lc") and args.fixed_NFcharm is True and args.fixed_NFlight is True) or ((jet_flavour == "cb" or jet_flavour == "bc") and args.fixed_NFcharm is True and args.fixed_NFbottom is True) or ((jet_flavour == "lb" or jet_flavour == "bl") and args.fixed_NFlight is True and args.fixed_NFbottom is True)):
                    totalMC = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wps[0], bin_lo, bin_hi, returnTotalEvents=True, bin_lo2=bin_lo2, bin_hi2=bin_hi2)
                    totalHerwig = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wps[0], bin_lo, bin_hi, isHerwig=True, returnTotalEvents=True, bin_lo2=bin_lo2, bin_hi2=bin_hi2)

                    truth_Norm = totalHerwig/totalMC
                    filled_normfactor["Nominal"] = round(truth_Norm, 6)
                    filled_normfactor["Min"] = round(truth_Norm, 6)
                    filled_normfactor["Max"] = round(truth_Norm, 6)
                elif (jet_flavour == "cc" and args.fixed_NFcharm is True) or (jet_flavour == "ll" and args.fixed_NFlight is True) or (jet_flavour == "bb" and args.fixed_NFbottom is True) or ((jet_flavour == "cl" or jet_flavour == "lc") and args.fixed_NFcharm is True and args.fixed_NFlight is True) or ((jet_flavour == "cb" or jet_flavour == "bc") and args.fixed_NFcharm is True and args.fixed_NFbottom is True) or ((jet_flavour == "lb" or jet_flavour == "bl") and args.fixed_NFlight is True and args.fixed_NFbottom is True):
                    filled_normfactor["Min"] = 1
                    filled_normfactor["Max"] = 1

                
                normfa_list.append(filled_normfactor)

        # for normfactor_dic in Norm_W2_list:
        #     filled_normfactor = normfactor_dic.copy()
        #     jet_flavour = filled_normfactor["NormFactor"].partition("Norm_W2_")[2]

        #     filled_normfactor["NormFactor"] = (
        #         f"{filled_normfactor['NormFactor']}_{bin_lo}_{bin_hi}"
        #     )
        #     samples_list = filled_normfactor["Samples"]
        #     filled_sample_list = pt_binned_samples_list_norm(
        #         args,
        #         jet_pt,
        #         samples_list,
        #         jet_flavour,
        #         bin_lo,
        #         bin_hi,
        #         wps,
        #     )
        #     filled_normfactor["Samples"] = filled_sample_list

        #     if args.fitherwig and ((jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True)):
        #         totalMC = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wps[0], bin_lo, bin_hi, returnTotalEvents=True, regions="W2")
        #         totalHerwig = effmc_utils.get_mc_eff_pt_sim(jet_flavour, args, wps[0], bin_lo, bin_hi, isHerwig=True, returnTotalEvents=True, regions="W2")

        #         truth_Norm = totalHerwig/totalMC
        #         filled_normfactor["Nominal"] = round(truth_Norm, 6)
        #         filled_normfactor["Min"] = round(truth_Norm, 6)
        #         filled_normfactor["Max"] = round(truth_Norm, 6)

        #     elif (jet_flavour == "c" and args.fixed_SFcharm is True) or (jet_flavour == "l" and args.fixed_SFlight is True) or (jet_flavour == "b" and args.fixed_SFbottom is True):
        #         filled_normfactor["Min"] = 1
        #         filled_normfactor["Max"] = 1

            
        #     normfa_list.append(filled_normfactor)
    
    return normfa_list

def get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi, option=1):
    """return string for antiSF expression
    in the case of a PCBT fit"""

    AntiSF_PCBT = "(1"
    anti_eff = 1.0
    anti_eff_Herwig = 1.0
    anti_eff_CDI = 1.0

    for wp in wps:
        flav = jet_flavour.capitalize()
        subtracted_terms = (
            f"-(SF{jet_flavour}_pcbt{wp}_{bin_lo}_{bin_hi}"
            + "*{EFFMC"
            + f"{flav}"
            + "})"
        )
        subtracted_terms = fill_line(subtracted_terms, args, wp, bin_lo, bin_hi)

        effmc_i, _ = effmc_utils.get_mc_eff_pt_sim(
            jet_flavour, args, wp, bin_lo, bin_hi
        )
        effmc_i = float(effmc_i)
        anti_eff -= effmc_i

        if args.fitherwig:
            effHerwig_i, _ = effmc_utils.get_mc_eff_pt_sim(
                jet_flavour, args, wp, bin_lo, bin_hi, isHerwig=True
            )
            effHerwig_i = float(effHerwig_i)
            anti_eff_Herwig -= effHerwig_i
        else:
            cdi_sf_i = readCDI.get_cdi_sf_for_bin(args, jet_flavour, wp, bin_lo, bin_hi)

            if cdi_sf_i is None:
                warn(
                    f"No CDI SF found for {jet_flavour}, WP{wp}, "
                    f"bin {bin_lo}-{bin_hi}; using SF=1 for antiSF."
                )
                cdi_sf_i = 1.0

            anti_eff_CDI -= float(cdi_sf_i) * effmc_i

        AntiSF_PCBT += subtracted_terms

    if args.fitherwig:
        truth_AntiSF = anti_eff_Herwig / anti_eff
    else:
        truth_AntiSF = anti_eff_CDI / anti_eff

    anti_eff_str = f"{anti_eff:.6f}"
    normalise_antisf = f")/({anti_eff_str})"
    AntiSF_PCBT += normalise_antisf

    if option == 2:
        AntiSF_PCBT = "(" + AntiSF_PCBT + ")*(" + AntiSF_PCBT + ")"
        truth_AntiSF = truth_AntiSF**2

    AntiSF_PCBT += ":"

    for wp in wps:
        ranges = f"SF{jet_flavour}_pcbt{wp}_{bin_lo}_{bin_hi}[1,0.1,3.0],"
        AntiSF_PCBT += ranges

    AntiSF_PCBT = AntiSF_PCBT[:-1]

    return AntiSF_PCBT, truth_AntiSF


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

    overall_norm = {
        "NormFactor": "Norm.",
        "Min": 0.8,
        "Max": 1.2,
        "Nominal": 1,
        "Samples": "*",
    }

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
            for key, value in args.bLep_split_var_bins.items():
                split_var_lo = value[0]
                split_var_hi = value[1]
                if args.blep_split_var == "eta" or args.blep_split_var == "HyPERScore":
                    split_var_lo = format_decimal(split_var_lo)
                    split_var_hi = format_decimal(split_var_hi)
                filled_sample_list = filled_sample_list + f",{samp}_{bin_lo}_{bin_hi}_{split_var_lo}_{split_var_hi}"
    return filled_sample_list

def pt_binned_samples_list_norm(
    args, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi, wps=None, 
):
    """
    Build the sample list for a flavour-normalisation NP like Norm_b.

    NP is PCBT-independent.
    """

    if wps is None:
        wps = []

    wps.append("100")

    filled_samples = []

    for samp in samples_list:
        if samp.startswith("clenh_"):
            for wp in wps:
                # collect the SF-like construction where relevant
                if samp.startswith("clenh_2B"):
                    filled_samples.append(
                        two_dimension_flavour_SF(
                            args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp
                        )
                    )
        else:
            if "pass" in samp:
                for wp in wps:
                    if wp == "100":
                        continue
                    else:
                        for key, value in args.bLep_split_var_bins.items():
                            split_var_lo = value[0]
                            split_var_hi = value[1]
                            if args.blep_split_var == "eta" or args.blep_split_var == "HyPERScore":
                                split_var_lo = format_decimal(split_var_lo)
                                split_var_hi = format_decimal(split_var_hi)
                            filled_samples.append(
                                f"{samp.replace('pass', f'pass_pcbt{wp}')}_{bin_lo}_{bin_hi}_{split_var_lo}_{split_var_hi}"
                            )
            else:
                for key, value in args.bLep_split_var_bins.items():
                    split_var_lo = value[0]
                    split_var_hi = value[1]
                    if args.blep_split_var == "eta" or args.blep_split_var == "HyPERScore":
                        split_var_lo = format_decimal(split_var_lo)
                        split_var_hi = format_decimal(split_var_hi)
                    filled_samples.append(f"{samp}_{bin_lo}_{bin_hi}_{split_var_lo}_{split_var_hi}")
    return ",".join(dict.fromkeys(filled_samples))

def pt_binned_samples_list_norm_cl(
    args, samples_list, bin_lo, bin_hi, bin_lo2, bin_hi2, wps=None
):
    """
    Build the sample list for norm factors in C/L enhanced region.
    """

    if wps is None:
        wps = []

    wps.append("100")

    filled_samples = []

    for samp in samples_list:
        for wp in wps:
            for wp2 in wps:
                filled_samples.append(
                    f"{samp}_{bin_lo}{bin_hi}_{bin_lo2}{bin_hi2}"
                )
                filled_samples[-1] = fill_line_PCBT(
                    filled_samples[-1], args, wp1=wp, wp2=wp2
                )
    return ",".join(dict.fromkeys(filled_samples))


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

def format_decimal(x):
    return f"{x:.1f}".replace(".", "p")

def fill_pt_split_var_range(args, line, bin_lo, bin_hi, split_var_lo=None, split_var_hi=None):
    """replace low and high pt and split variable values"""
    if "{Bin_lo}" in line:
        line = line.replace("{Bin_lo}", str(bin_lo))
    if "{Bin_hi}" in line:
        line = line.replace("{Bin_hi}", str(bin_hi))
    if split_var_lo is not None and split_var_hi is not None:
        if args.blep_split_var == "eta" or args.blep_split_var == "HyPERScore":
            split_var_lo = format_decimal(split_var_lo)
            split_var_hi = format_decimal(split_var_hi)
        else:
            split_var_lo = str(split_var_lo)
            split_var_hi = str(split_var_hi)
        if "{Split_var_lo}" in line:
            line = line.replace("{Split_var_lo}", split_var_lo)
        if "{Split_var_hi}" in line:
            line = line.replace("{Split_var_hi}", split_var_hi)
        if "{Split_var}" in line:
            line = line.replace("{Split_var}", args.blep_split_var)
    return line


def fill_line(line, args, wp=90, bin_lo=-99, bin_hi=-99):
    """replace WP, input and output dir with arguments values"""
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
        line = line.replace("FAIL", f"FAILWP{wps[0]}")
    if "tagged" in line:
        line = line.replace("tagged", f"tagged PCBT{wp}")
    if "anti-tagged" in line:
        line = line.replace("anti-tagged", f"anti-tagged PCBT{wps[0]}")
    if "passWP" in line:
        line = line.replace("passWP", "passPCBTWP")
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
