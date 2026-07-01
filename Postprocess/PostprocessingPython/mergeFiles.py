#!/usr/bin/env python3

import os
import shlex
import glob
import subprocess


# Define the colours for the output
class bcolors:
    HEADER = "\033[95m"
    OKBLUE = "\033[94m"
    OKCYAN = "\033[96m"
    OKGREEN = "\033[92m"
    WARNING = "\033[93m"
    FAIL = "\033[91m"
    ENDC = "\033[0m"
    BOLD = "\033[1m"
    UNDERLINE = "\033[4m"


def INFO(text):
    return bcolors.OKGREEN + text + bcolors.ENDC


def TITLE(text):
    return bcolors.OKBLUE + bcolors.BOLD + text + bcolors.ENDC


def HEADER(text):
    return (
        bcolors.HEADER
        + bcolors.BOLD
        + bcolors.OKBLUE
        + bcolors.UNDERLINE
        + text
        + bcolors.ENDC
    )


def WARNING(text):
    return bcolors.WARNING + text + bcolors.ENDC


def ERROR(text):
    return bcolors.FAIL + text + bcolors.ENDC


# =============================================================================
# Paths/config
# =============================================================================
# Keep this script simple: no settings.ini parsing.
#
# OUTPUT_DIR contains the input ROOT files and is also where merged ROOT files
# are written.
#
# HOME_DIR is where hadd job scripts/logs are written. On Chicago, keep this
# outside /data.
# =============================================================================

DEFAULT_OUTPUT_DIR = "/data/leet/FFTutorial/output_histograms_simon_cali_ttbarSL_2_6"
_ENV_PATH_CONFIGURED = any(
    os.environ.get(name)
    for name in ("POSTPROCESS_SOURCE_DIR", "POSTPROCESS_TARGET_DIR", "POSTPROCESS_RESULTS_DIR")
)

SOURCE_DIR = os.environ.get("POSTPROCESS_SOURCE_DIR") or os.environ.get("POSTPROCESS_RESULTS_DIR") or DEFAULT_OUTPUT_DIR
TARGET_DIR = os.environ.get("POSTPROCESS_TARGET_DIR") or os.environ.get("POSTPROCESS_RESULTS_DIR") or DEFAULT_OUTPUT_DIR
OUTPUT_DIR = SOURCE_DIR
_TARGET_BASE_DIR = TARGET_DIR.strip().strip('"').strip("'")
if _TARGET_BASE_DIR.endswith("/all"):
    _TARGET_BASE_DIR = _TARGET_BASE_DIR[:-4]
MERGED_OUTPUT_DIR = os.path.join(_TARGET_BASE_DIR, "all") if _ENV_PATH_CONFIGURED else TARGET_DIR
HOME_DIR = "/home/leet"
JOBS_DIR = os.path.join(HOME_DIR, "hadd_jobs")
LOGS_DIR = os.path.join(JOBS_DIR, "logs")
SETUP_SRC = "/home/leet/FF/myanalysis-fastframes/Fit/hadd_setup.sh"
HADD_J = 8

# Runtime switches, normally set through main(...).
DRY_RUN = os.environ.get("POSTPROCESS_MERGE_DRY_RUN", "").lower() in {"1", "true", "yes"}
SKIP_MISSING = os.environ.get("POSTPROCESS_SKIP_MISSING", "").lower() in {"1", "true", "yes"}
MERGE_MODE = os.environ.get("POSTPROCESS_MERGE_MODE", "condor").lower()


# =============================================================================
# Sample definitions
# =============================================================================

RUN2_YEARS = ["2016", "2017", "2018"]
RUN3_YEARS = ["2022", "2023", "2024"]
DATA_YEARS = ["2015"] + RUN2_YEARS + RUN3_YEARS
ALL_MC_YEARS = RUN2_YEARS + RUN3_YEARS


SamplesDict = {
    # Data
    "data": ["data"],

    # ttbar base samples
    # ttbar_nonallhad is handled mostly through specialRulesCombos, but keep
    # allhad/cb here if those files exist as normal year-split inputs.
    "ttbar_allhad": ["ttbar_allhad"],
    "ttbar_cb": ["ttbar_cb"],

    # W+jets
    "W_jets": (
        ["Wenu_1_jets", "Wmunu_1_jets"]
        + ["Wenu_2_jets", "Wmunu_2_jets"]
        + ["Wenu_3_jets", "Wmunu_3_jets"]
        + ["Wtaunu_jets"]
    ),

    # Z+jets
    "Z_jets": (
        ["Zee_1_jets", "Zmumu_1_jets", "Ztautau_1_jets"]
        + ["Zee_2_jets", "Zmumu_2_jets", "Ztautau_2_jets"]
        + ["Zee_3_jets", "Zmumu_3_jets", "Ztautau_3_jets"]
        + ["Z_nunu"]
    ),

    # Single-top
    "single_top": ["single_top_1", "single_top_2", "single_top_3"],

    # Diboson
    "diboson": ["diboson_hadW", "diboson_hadZ", "diboson_lep"],
}


specialRulesCombos = {
    # Inclusive ttbar non-all-hadronic nominal
    "ttbar_nonallhad.root": [
        "ttbar_nonallhad_2018.root",
        "ttbar_nonallhad_2017.root",
        "ttbar_nonallhad_2016.root",
        "ttbar_singlelep_2022.root",
        "ttbar_singlelep_2023.root",
        "ttbar_singlelep_2024.root",
        "ttbar_dilep_2022.root",
        "ttbar_dilep_2023.root",
        "ttbar_dilep_2024.root",
    ],
    "ttbar_nonallhad_run2.root": [
        "ttbar_nonallhad_2018.root",
        "ttbar_nonallhad_2017.root",
        "ttbar_nonallhad_2016.root",
    ],
    "ttbar_nonallhad_run3.root": [
        "ttbar_singlelep_2022.root",
        "ttbar_singlelep_2023.root",
        "ttbar_singlelep_2024.root",
        "ttbar_dilep_2022.root",
        "ttbar_dilep_2023.root",
        "ttbar_dilep_2024.root",
    ],

    # Nominal split channels
    "ttbar_singlelep_run3.root": [
        "ttbar_singlelep_2022.root",
        "ttbar_singlelep_2023.root",
        "ttbar_singlelep_2024.root",
    ],
    "ttbar_dilep_run3.root": [
        "ttbar_dilep_2022.root",
        "ttbar_dilep_2023.root",
        "ttbar_dilep_2024.root",
    ],
    "ttbar_dilep_filtered_run2.root": [
        "ttbar_dilep_filtered_2018.root",
        "ttbar_dilep_filtered_2017.root",
        "ttbar_dilep_filtered_2016.root",
    ],

    # Herwig ttbar variations
    "ttbar_singlelep_herwig_run2.root": [
        "ttbar_singlelep_herwig_2018.root",
        "ttbar_singlelep_herwig_2017.root",
        "ttbar_singlelep_herwig_2016.root",
    ],
    "ttbar_dilep_herwig_run2.root": [
        "ttbar_dilep_herwig_2018.root",
        "ttbar_dilep_herwig_2017.root",
        "ttbar_dilep_herwig_2016.root",
    ],
    "ttbar_allhad_herwig_run2.root": [
        "ttbar_allhad_herwig_2018.root",
        "ttbar_allhad_herwig_2017.root",
        "ttbar_allhad_herwig_2016.root",
    ],
    "ttbar_singlelep_herwig_run3.root": [
        "ttbar_singlelep_herwig_2022.root",
        "ttbar_singlelep_herwig_2023.root",
        "ttbar_singlelep_herwig_2024.root",
    ],
    "ttbar_dilep_herwig_run3.root": [
        "ttbar_dilep_herwig_2022.root",
        "ttbar_dilep_herwig_2023.root",
        "ttbar_dilep_herwig_2024.root",
    ],
    "ttbar_herwig_run2.root": [
        "ttbar_singlelep_herwig_2018.root",
        "ttbar_singlelep_herwig_2017.root",
        "ttbar_singlelep_herwig_2016.root",
        "ttbar_dilep_herwig_2018.root",
        "ttbar_dilep_herwig_2017.root",
        "ttbar_dilep_herwig_2016.root",
        "ttbar_allhad_herwig_2018.root",
        "ttbar_allhad_herwig_2017.root",
        "ttbar_allhad_herwig_2016.root",
    ],
    "ttbar_nonallhad_herwig_run2.root": [
        "ttbar_singlelep_herwig_2018.root",
        "ttbar_singlelep_herwig_2017.root",
        "ttbar_singlelep_herwig_2016.root",
        "ttbar_dilep_herwig_2018.root",
        "ttbar_dilep_herwig_2017.root",
        "ttbar_dilep_herwig_2016.root",
    ],
    "ttbar_nonallhad_herwig_run3.root": [
        "ttbar_singlelep_herwig_2022.root",
        "ttbar_singlelep_herwig_2023.root",
        "ttbar_singlelep_herwig_2024.root",
        "ttbar_dilep_herwig_2022.root",
        "ttbar_dilep_herwig_2023.root",
        "ttbar_dilep_herwig_2024.root",
    ],

    # If these exist in your production, keep the combined alternatives here.
    # Missing files are skipped if SKIP_MISSING=True.
    "ttbar_singlelep_herwig.root": [
        "ttbar_singlelep_herwig_2018.root",
        "ttbar_singlelep_herwig_2017.root",
        "ttbar_singlelep_herwig_2016.root",
        "ttbar_singlelep_herwig_2022.root",
        "ttbar_singlelep_herwig_2023.root",
        "ttbar_singlelep_herwig_2024.root",
    ],
    "ttbar_dilep_herwig.root": [
        "ttbar_dilep_herwig_2018.root",
        "ttbar_dilep_herwig_2017.root",
        "ttbar_dilep_herwig_2016.root",
        "ttbar_dilep_herwig_2022.root",
        "ttbar_dilep_herwig_2023.root",
        "ttbar_dilep_herwig_2024.root",
    ],
}


def normalise_output_dir(path: str) -> str:
    path = path.strip().strip('"').strip("'")
    if path.endswith("/all"):
        path = path[:-4]
    return path


def normalise_source_dir(path: str) -> str:
    return path.strip().strip('"').strip("'")


def createSampleCombosForRun(samplesDict, runName, runYears):
    combos = {}

    for comboName, samples in samplesDict.items():
        years = runYears.copy()

        # No 2015 MC.
        if comboName != "data" and "2015" in years:
            years.remove("2015")

        sampleList = []
        for sample in samples:
            sampleList += [(sample + "_" + year + ".root") for year in years]

        combos[comboName + runName + ".root"] = sampleList

    return combos


def createSampleCombos(samplesDict):
    combos = {}

    for comboName, samples in samplesDict.items():
        years = DATA_YEARS if comboName == "data" else ALL_MC_YEARS

        sampleList = []
        for sample in samples:
            sampleList += [(sample + "_" + year + ".root") for year in years]

        combos[comboName + ".root"] = sampleList

    return combos


def createSampleCombosPerYear(year: str, combos: dict[str, list[str]]):
    comboPerYear = {}

    for comboName, comboList in combos.items():
        comboListPerYear = []
        for sample in comboList:
            if f"_{year}.root" in sample:
                comboListPerYear.append(sample)

        comboPerYear[comboName[:-5] + "_" + year + ".root"] = comboListPerYear

    return comboPerYear


# =============================================================================
# Condor helpers
# =============================================================================

def write_job_script(path: str, out_name: str, inputs: list[str]):
    with open(path, "w") as f:
        f.write("#!/bin/bash\n")
        f.write(f"source {shlex.quote(SETUP_SRC)}\n")

        out_path = os.path.join(MERGED_OUTPUT_DIR, out_name)
        inputs_q = " ".join(
            shlex.quote(os.path.join(OUTPUT_DIR, x)) for x in inputs
        )

        f.write(f"hadd -f -j {HADD_J} {shlex.quote(out_path)} {inputs_q}\n")

    os.chmod(path, 0o755)


def write_submit_file(path: str, job_script: str, tag: str):
    out = os.path.join(LOGS_DIR, f"{tag}.out")
    err = os.path.join(LOGS_DIR, f"{tag}.err")
    log = os.path.join(LOGS_DIR, f"{tag}.log")

    with open(path, "w") as f:
        f.write(f"executable = {job_script}\n")
        f.write(f"output     = {out}\n")
        f.write(f"error      = {err}\n")
        f.write(f"log        = {log}\n\n")
        f.write("request_memory = 32GB\n")
        f.write('+queue = "short"\n')
        f.write("queue\n")


def maybe_filter_missing_inputs(combo_name: str, combo_list: list[str]) -> list[str]:
    expanded = []
    missing = []

    for item in combo_list:
        path = os.path.join(OUTPUT_DIR, item)
        if os.path.exists(path):
            expanded.append(item)
            continue

        stem, ext = os.path.splitext(item)
        split_matches = sorted(
            os.path.basename(match)
            for match in glob.glob(os.path.join(OUTPUT_DIR, f"{stem}_Njobs_*_jobIndex_*{ext}"))
        )
        if split_matches:
            expanded.extend(split_matches)
        else:
            missing.append(item)

    if not SKIP_MISSING:
        return expanded + missing

    existing = []

    for item in expanded:
        path = os.path.join(OUTPUT_DIR, item)
        if os.path.exists(path):
            existing.append(item)

    if missing:
        print(
            WARNING(
                f"{combo_name}: skipping {len(missing)} missing inputs: "
                + ", ".join(missing[:8])
                + (" ..." if len(missing) > 8 else "")
            )
        )

    return existing


def queue_combo(combo_name: str, combo_list: list[str]) -> bool:
    inputs = maybe_filter_missing_inputs(combo_name, combo_list)

    if not inputs:
        print(ERROR(f"{combo_name}: no existing inputs, not submitting"))
        return False

    base, _ = os.path.splitext(combo_name)
    job_script = os.path.join(JOBS_DIR, f"hadd_{base}.sh")
    submit_file = os.path.join(JOBS_DIR, f"hadd_{base}.sub")

    write_job_script(job_script, combo_name, inputs)
    write_submit_file(submit_file, job_script, base)

    command = f"condor_submit {shlex.quote(submit_file)}"

    print(INFO(f"Submitting {combo_name} with {len(inputs)} inputs"))
    print(f"  script:  {job_script}")
    print(f"  submit:  {submit_file}")
    print(f"  command: {command}")

    if DRY_RUN:
        print(WARNING("  dry-run: not submitting"))
        return True

    if MERGE_MODE == "local":
        out_path = os.path.join(MERGED_OUTPUT_DIR, combo_name)
        local_command = ["hadd", "-f", "-j", str(HADD_J), out_path] + [
            os.path.join(OUTPUT_DIR, item) for item in inputs
        ]
        print(INFO("  local merge: " + shlex.join(local_command[:6]) + (" ..." if len(local_command) > 6 else "")))
        subprocess.run(local_command, check=True)
    else:
        os.system(command)
    return True


def main(
    output_dir: str = "",
    source_dir: str = "",
    target_dir: str = "",
    jobs_dir: str = "",
    setup_src: str = "",
    hadd_j: int | None = None,
    skip_missing: bool | None = None,
    dry_run: bool | None = None,
    merge_mode: str = "",
):
    global OUTPUT_DIR, SOURCE_DIR, TARGET_DIR, MERGED_OUTPUT_DIR, JOBS_DIR, LOGS_DIR
    global MERGE_MODE
    global SETUP_SRC, HADD_J, SKIP_MISSING, DRY_RUN

    if output_dir:
        SOURCE_DIR = normalise_source_dir(output_dir)
        TARGET_DIR = normalise_output_dir(output_dir)

    if source_dir:
        SOURCE_DIR = normalise_source_dir(source_dir)

    if target_dir:
        TARGET_DIR = normalise_output_dir(target_dir)

    if _ENV_PATH_CONFIGURED or output_dir or source_dir or target_dir:
        OUTPUT_DIR = SOURCE_DIR
        MERGED_OUTPUT_DIR = os.path.join(normalise_output_dir(TARGET_DIR), "all")
    else:
        OUTPUT_DIR = SOURCE_DIR
        MERGED_OUTPUT_DIR = TARGET_DIR

    if jobs_dir:
        JOBS_DIR = jobs_dir
        LOGS_DIR = os.path.join(JOBS_DIR, "logs")

    if setup_src:
        SETUP_SRC = setup_src

    if hadd_j is not None:
        HADD_J = hadd_j

    if skip_missing is not None:
        SKIP_MISSING = skip_missing

    if dry_run is not None:
        DRY_RUN = dry_run
    if merge_mode:
        MERGE_MODE = merge_mode.lower()

    print(TITLE(f"Using SOURCE_DIR   = {SOURCE_DIR}"))
    print(TITLE(f"Using TARGET_DIR   = {TARGET_DIR}"))
    print(TITLE(f"Using MERGED_OUTPUT_DIR = {MERGED_OUTPUT_DIR}"))
    print(TITLE(f"Using JOBS_DIR     = {JOBS_DIR}"))
    print(TITLE(f"Using LOGS_DIR     = {LOGS_DIR}"))
    print(TITLE(f"Using SETUP_SRC    = {SETUP_SRC}"))
    print(TITLE(f"Using HADD_J       = {HADD_J}"))
    print(TITLE(f"Using SKIP_MISSING = {SKIP_MISSING}"))
    print(TITLE(f"Using DRY_RUN      = {DRY_RUN}"))
    print(TITLE(f"Using MERGE_MODE   = {MERGE_MODE}"))

    os.makedirs(JOBS_DIR, exist_ok=True)
    os.makedirs(LOGS_DIR, exist_ok=True)
    os.makedirs(MERGED_OUTPUT_DIR, exist_ok=True)

    # First build the inclusive combos.
    combos = createSampleCombos(SamplesDict)

    # Do the hadd for all years.
    for name, lst in combos.items():
        queue_combo(name, lst)

    print("\n\n")

    # Manage special cases.
    for name, lst in specialRulesCombos.items():
        queue_combo(name, lst)

    print("\n\n")

    # Do the hadd for Run 2 and Run 3.
    runTwoYears = ["2015", "2016", "2017", "2018"]
    combosRunTwo = createSampleCombosForRun(SamplesDict, "_run2", runTwoYears)

    for name, lst in combosRunTwo.items():
        queue_combo(name, lst)

    runThreeYears = ["2022", "2023", "2024"]
    combosRunThree = createSampleCombosForRun(SamplesDict, "_run3", runThreeYears)

    for name, lst in combosRunThree.items():
        queue_combo(name, lst)

    print("\n\n")

    # Do the hadd for each year.
    years = ["2016", "2017", "2018", "2022", "2023", "2024"]

    for year in years:
        per = createSampleCombosPerYear(year, combos)
        for name, lst in per.items():
            queue_combo(name, lst)

    print("\n\n")
    print(INFO("Finished submitting hadd jobs."))


if __name__ == "__main__":
    main()
