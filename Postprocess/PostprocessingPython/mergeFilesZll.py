#!/usr/bin/env python3
"""
Hadd script for Zll calibration samples.
Merges ALL DSIDs per physics sample into Zll_*_run2.root files.
"""

import os, shlex, fnmatch

# ============================================================================
# Colors for output
# ============================================================================
class bcolors:
    OKBLUE = '\033[94m'
    OKGREEN = '\033[92m'
    WARNING = '\033[93m'
    FAIL = '\033[91m'
    BOLD = '\033[1m'
    ENDC = '\033[0m'

def INFO(text): return bcolors.OKGREEN+text+bcolors.ENDC
def TITLE(text): return bcolors.OKBLUE+bcolors.BOLD+text+bcolors.ENDC
def WARNING(text): return bcolors.WARNING+text+bcolors.ENDC
def ERROR(text): return bcolors.FAIL+text+bcolors.ENDC

# ============================================================================
# Paths/config
# ============================================================================
SOURCE_DIR = "/data/leet/FFTutorial/output_histograms_calibration_Z_jets_19_5"
TARGET_DIR = SOURCE_DIR
HOME_DIR   = "/home/leet"

JOBS_DIR = os.path.join(HOME_DIR, "hadd_jobs")
LOGS_DIR = os.path.join(JOBS_DIR, "logs")

SETUP_SRC = "/home/leet/FF/myanalysis-fastframes/Fit/hadd_setup.sh"
HADD_J = 8

# ============================================================================
# DSID → internal sample name mapping
# ============================================================================
DSID_TO_INTERNAL = {
    **{str(d): "Z_jets_MadGraph" for d in range(558480, 558510)},
    **{str(d): "Z_jets" for d in range(700786, 700798)},
    **{str(d): "Wjets_Sh" for d in range(700777, 700786)},
    "601229": "ttbar", "601230": "ttbar",
    **{str(d): "stop" for d in [601348,601349,601350,601351,601352,601355]},
    **{str(d): "VBS" for d in [701040,701045,701050,701055,701060,701065]},
    **{str(d): "ZZ" for d in [701085,701090,701095,701100]},
    **{str(d): "WZ" for d in [701105,701115,701120]},
    "701125": "WW",
}

# ============================================================================
# DSIDs / Periods
# ============================================================================
DSIDS = list(map(int, DSID_TO_INTERNAL.keys()))
PERIODS = ["PeriodE", "PeriodD", "PeriodA"]

def _internal_to_zll_name(name):
    return f"Zll_{name}"

# ============================================================================
# FIXED COMBO BUILDER
# ============================================================================
def create_run2_combos_from_periods(dsid_list, source_dir):
    run3_combos = {}
    dsid_counts = {}

    for dsid in dsid_list:
        dsid_str = str(dsid)
        internal = DSID_TO_INTERNAL.get(dsid_str)
        if not internal:
            continue

        combo_name = _internal_to_zll_name(internal)

        dsid_counts.setdefault(combo_name, set()).add(dsid_str)

        for period in PERIODS:
            pattern = f"ZjetsCalib.{dsid_str}.{period}*"

            all_files = [
                f for f in os.listdir(source_dir)
                if fnmatch.fnmatch(f, pattern)
            ]

            if not all_files:
                continue

            split_files  = [f for f in all_files if "_Njobs_" in f]
            merged_files = [f for f in all_files if "_Njobs_" not in f]

            if split_files:
                use_files = split_files
                print(INFO(f"{dsid_str} {period}: using {len(split_files)} split"))
            else:
                use_files = merged_files
                print(WARNING(f"{dsid_str} {period}: fallback to merged"))

            run3_combos.setdefault(combo_name, []).extend(use_files)

    # remove duplicates safely
    for k in run3_combos:
        run3_combos[k] = list(set(run3_combos[k]))

    final = {}
    for combo, inputs in run3_combos.items():
        out = f"{combo}_run2.root"
        final[out] = inputs
        print(INFO(f"{combo} → {len(inputs)} files"))

    return final

# ============================================================================
# Condor helpers
# ============================================================================
def write_job_script(path, out_name, inputs):
    with open(path, "w") as f:
        f.write("#!/bin/bash\n")
        f.write(f"source {SETUP_SRC}\n")
        out_path = os.path.join(TARGET_DIR, out_name)
        inputs_q = " ".join(shlex.quote(os.path.join(SOURCE_DIR, x)) for x in inputs)
        f.write(f"hadd -f -j {HADD_J} {shlex.quote(out_path)} {inputs_q}\n")
    os.chmod(path, 0o755)

def write_submit(path, script, tag):
    with open(path, "w") as f:
        f.write(f"executable = {script}\n")
        f.write(f"output = {LOGS_DIR}/{tag}.out\n")
        f.write(f"error  = {LOGS_DIR}/{tag}.err\n")
        f.write(f"log    = {LOGS_DIR}/{tag}.log\n")
        f.write(f"request_memory = 32GB\n")
        f.write("queue\n")

def submit_job(name, inputs):
    if not inputs:
        return False

    tag = name.replace(".root","")
    job = os.path.join(JOBS_DIR, f"{tag}.sh")
    sub = os.path.join(JOBS_DIR, f"{tag}.sub")

    write_job_script(job, name, inputs)
    write_submit(sub, job, tag)

    print(INFO(f"Submitting {name} ({len(inputs)} files)"))
    os.system(f"condor_submit {sub}")
    return True

# ============================================================================
# MAIN
# ============================================================================
# ============================================================================
# MAIN
# ============================================================================
def main():
    os.makedirs(JOBS_DIR, exist_ok=True)
    os.makedirs(LOGS_DIR, exist_ok=True)

    print(TITLE("Zll hadd job builder"))

    # -------------------------------------------------------------------------
    # MC MERGING
    # -------------------------------------------------------------------------
    combos = create_run2_combos_from_periods(DSIDS, SOURCE_DIR)

    n = 0
    for out, inputs in combos.items():
        if submit_job(out, inputs):
            n += 1

    print(INFO(f"Submitted {n} MC jobs"))

    # -------------------------------------------------------------------------
    # DATA MERGING (FIXED)
    # -------------------------------------------------------------------------
    print(TITLE("Processing DATA"))

    data_combos = {}
    all_data_files = []   # <-- define ONCE, outside loop

    for year in ["2022", "2023", "2024"]:
        pattern = f"data_{year}*"

        all_files = [
            f for f in os.listdir(SOURCE_DIR)
            if fnmatch.fnmatch(f, pattern)
        ]

        if not all_files:
            continue

        split_files  = [f for f in all_files if "_Njobs_" in f]
        merged_files = [f for f in all_files if "_Njobs_" not in f]

        if split_files:
            use_files = split_files
            print(INFO(f"data {year}: using {len(split_files)} split files"))
        else:
            use_files = merged_files
            print(WARNING(f"data {year}: fallback to merged"))

        # store per-year
        data_combos[f"Zll_data_{year}.root"] = use_files

        # accumulate for run2
        all_data_files.extend(use_files)

    # -------------------------------------------------------------------------
    # DEFINE run2 ONLY ONCE (after loop)
    # -------------------------------------------------------------------------
    if all_data_files:
        data_combos["Zll_data_run2.root"] = all_data_files

    # -------------------------------------------------------------------------
    # SUBMIT ONCE
    # -------------------------------------------------------------------------
    n_data = 0
    for out, inputs in data_combos.items():
        if submit_job(out, inputs):
            n_data += 1

    print(INFO(f"Submitted {n_data} DATA jobs"))


if __name__ == "__main__":
    main()
