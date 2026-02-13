from messages import fail
import config_tools.samples_utils as samples_utils
import config_tools.effmc_utils as effmc_utils
import itertools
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

        # collect jet_pt entries like pt1, pt2, pt3, ... and sort by the number
        pt_items = []
        for k, v in args.jet_pt.items():
            m = re.fullmatch(r"pt(\d+)", k)
            pt_items.append((int(m.group(1)), v[0], v[1]))

        pt_items.sort(key=lambda x: x[0])

        job_block["POI"] = ",".join(
            f"SF{flav}_pcbt{wp}_{pt_low}_{pt_high}"
            for wp in wps
            for _, pt_low, pt_high in pt_items
            for flav in flavours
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

    if args.noSFc:
        flavs = ("b", "l")  # exclude c
    else:
        flavs = ("b", "l", "c")
        
    fit_block["doLHscan"] = ",".join(["Norm."] +
        [
            f"SF{flav}_pcbt{wp}_{pt_low}_{pt_high}"
            for wp in wps
            for _, pt_low, pt_high in pt_items
            for flav in flavs
        ]
    )

    return fit_block

    wps = args.working_points["wp"]

    # collect jet_pt entries like pt1, pt2, pt3, ... and sort by the number
    pt_items = []
    for k, v in args.jet_pt.items():
        m = re.fullmatch(r"pt(\d+)", k)
        pt_items.append((int(m.group(1)), v[0], v[1]))

    pt_items.sort(key=lambda x: x[0])  # sort by pt index

    fit_block["doLHscan"] = ",".join(["Norm."] +
        [
            f"SF{flav}_pcbt{wp}_{pt_low}_{pt_high}"
            for wp in wps
            for _, pt_low, pt_high in pt_items
            for flav in ("b", "l", "c")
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
            AntiSFSquared_PCBT = get_antiSF_pcbt(
                args, wps, jet_flavour, bin_lo, bin_hi, option=2
            )
            filled_normfactor["Expression"] = AntiSFSquared_PCBT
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


def get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi, option=1):
    """return string for antiSF expression
    in the case of a PCBT fit"""

    AntiSF_PCBT = "(1"
    anti_eff = 1
    for wp in wps:
        flav = jet_flavour.capitalize()
        subtracted_terms = (
            f"-(SF{jet_flavour}_pcbt{wp}_{bin_lo}_{bin_hi}"
            + "*{EFFMC"
            + f"{flav}"
            + "})"
        )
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
    for wp in wps:
        ranges = f"SF{jet_flavour}_pcbt{wp}_{bin_lo}_{bin_hi}[1,0.1,3.0],"
        AntiSF_PCBT += ranges
    AntiSF_PCBT = AntiSF_PCBT[:-1]
    return AntiSF_PCBT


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
        line = line.replace(
            "{Zll_data}",
            samples_utils.extract_Zll_data(args.samples, args.split, args.isRun2),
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
