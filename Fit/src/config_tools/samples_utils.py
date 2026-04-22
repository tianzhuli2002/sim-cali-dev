def extract_MC_samples(samples, split, is_run2, isHerwig=False):
    """extracts the MC samples from the list of samples"""
    mc_samples = []
    samples = samples.split(",")

    herwig_samples = {s.replace("_herwig", "") for s in samples if "herwig" in s}

    for sample in samples:
        if "data" in sample or "herwig" in sample or "Zll" in sample or "Zjets_MadGraph" in sample:
            continue

        if is_run2:
            # Avoid double-appending run tag if already present
            if not sample.endswith("_run2") and not sample.endswith("_run3"):
                sample = f"{sample}_run2"
        else:
            if not sample.endswith("_run3") and not sample.endswith("_run2"):
                sample = f"{sample}_run3"

        mc_samples.append(sample)

    return ",".join(mc_samples)
def extract_MC_Zll_samples(samples, split, is_run2, isAlt=False):
    """Extract Zll MC samples.
       isAlt=False → nominal
       isAlt=True  → MadGraph altMC
    """

    mc_samples = []
    samples = samples.split(",")

    # Find nominal samples that have a MadGraph alternative
    powheg_samples = {
        s.replace("_MadGraph", "")
        for s in samples
        if "MadGraph" in s
    }

    for sample in samples:

        if "data" in sample:
            continue
        if "Zll" not in sample:
            continue

        keep = False

        if isAlt:
            # altMC mode:
            # keep MadGraph OR samples without MadGraph replacement
            if ("MadGraph" in sample) or (sample not in powheg_samples):
                keep = True
        else:
            # nominal mode:
            # keep only non-MadGraph samples
            if "MadGraph" not in sample:
                keep = True

        if keep:
            if is_run2:
                if not sample.endswith("_run2") and not sample.endswith("_run3"):
                    sample = f"{sample}_run2"
            else:
                if not sample.endswith("_run3") and not sample.endswith("_run2"):
                    sample = f"{sample}_run3"
            mc_samples.append(sample)

    return ",".join(mc_samples)

# def extract_data(samples, split, is_run2):
#     """extracts the data sample from the list of samples"""
#     samples = samples.split(",")
#     for sample in samples:
#         if "data" in sample:
#             if "2015" in sample:
#                 print(
#                     "WARNING: 2015 data has to be combined with 2016 data. Make sure you have done this."
#                 )
#             if is_run2:
#                 sample = f"{sample}_run2"
#             else:
#                 sample = f"{sample}_run3"
#             return sample
        
def extract_data(samples, split, is_run2):
    """extracts the non-Zll data sample from the list of samples"""
    samples = samples.split(",")
    for sample in samples:
        if "data" in sample and "Zll" not in sample:  # ← ADD THIS CHECK
            if "2015" in sample:
                print(
                    "WARNING: 2015 data has to be combined with 2016 data. Make sure you have done this."
                )
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            return sample
    return ""  # Return empty if no non-Zll data found       


def extract_Zll_data(samples, split, is_run2):
    """extracts the Zll data sample from the list of samples"""
    samples = samples.split(",")
    for sample in samples:
        if "data" in sample and "Zll" in sample and "Z_jets_MadGraph" not in sample:
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            return sample
    return ""  # Return empty if no Zll data found

def extract_Zll_fake_data(samples, split, is_run2, isAlt=True):
    """Extract Zll MC samples.
       isAlt=False → nominal
       isAlt=True  → MadGraph altMC
    """

    mc_samples = []
    samples = samples.split(",")

    # Find nominal samples that have a MadGraph alternative
    powheg_samples = {
        s.replace("_MadGraph", "")
        for s in samples
        if "MadGraph" in s
    }

    for sample in samples:

        if "data" in sample:
            continue
        if "Zll" not in sample:
            continue

        keep = False

        if isAlt:
            # altMC mode:
            # keep MadGraph OR samples without MadGraph replacement
            if ("MadGraph" in sample) or (sample not in powheg_samples):
                keep = True
        else:
            # nominal mode:
            # keep only non-MadGraph samples
            if "MadGraph" not in sample:
                keep = True

        if keep:
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            mc_samples.append(sample)

    return ",".join(mc_samples)

def extract_herwig(samples, split, is_run2):
    """extracts the herwig sample from the list of samples"""
    samples = samples.split(",")
    altMC_samples = []
    for sample in samples:
        if "herwig" in sample:
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            altMC_samples.append(sample)
        elif "data" not in sample and "ttbar" not in sample:
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            altMC_samples.append(sample)
    return ",".join(altMC_samples)

def extract_MadGraph(samples, split, is_run2):
    """extracts the MadGraph sample from the list of samples"""
    samples = samples.split(",")
    altMC_samples = []
    print(samples)
    for sample in samples:
        if "Zll_Z_jets_MadGraph" in sample:
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            altMC_samples.append(sample)
        elif "data" not in sample and "Zll_Z_jets" not in sample:
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            altMC_samples.append(sample)
    return ",".join(altMC_samples)


def extract_alt(samples, split, is_run2):
    """extracts the herwig sample from the list of samples"""
    samples = samples.split(",")
    altMC_samples = []
    for sample in samples:
        if "herwig" in sample or "MadGraph" in sample:
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            altMC_samples.append(sample)
        elif "data" not in sample and "ttbar" not in sample and "Zll_Z_jets" not in sample:
            if is_run2:
                sample = f"{sample}_run2"
            else:
                sample = f"{sample}_run3"
            altMC_samples.append(sample)
    return ",".join(altMC_samples)


def check_samples(samples):
    """checks if the samples are valid"""
    samples = samples.split(",")

    # # 1. Check that the sample is one of the standard samples
    # valid_samples = ["Zll_Zmumu_1_jets_2023","data", "ttbar", "W_jets", "Z_jets", "single_top", "diboson"]
    # for sample in samples:
    #     if not any(s in sample for s in valid_samples):
    #         print(f"Sample {sample} is not valid")
    #         print(f"Valid samples are: {valid_samples}")
    #         exit(1)
    # # 2. Check that the sample years are valid
    # valid_years = ["2016", "2017", "2018", "2022", "2023", ""]
    # for sample in samples:
    #     if not any(year in sample for year in valid_years):
    #         print(f"Sample {sample} year is not valid")
    #         print(f"Valid years are: {valid_years}")
    #         exit(1)
    # # 3. Check that all samples are from the same year
    # for year in valid_years:
    #     all_from_this_year = all(year in sample for sample in samples)
    #     if all_from_this_year:
    #         break
    # if not all_from_this_year:
    #     print("All samples must be from the same year")
    #     exit(1)
