import os
import shlex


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


def read_input_dir_from_settings(settings_path="../Fit/settings.ini"):
    output_dir = None

    with open(settings_path) as f:
        for raw_line in f:
            line = raw_line.strip()

            if not line or line.startswith("#"):
                continue

            if not line.startswith("input_dir"):
                continue

            if "=" not in line:
                continue

            output_dir = line.split("=", 1)[1].strip().strip('"').strip("'")
            break

    if not output_dir:
        raise RuntimeError(f"Could not find input_dir in {settings_path}")

    # The hadd inputs live directly in the directory that contains the ROOT files.
    # If settings.ini gives .../all, strip that so this script can construct paths consistently.
    if output_dir.endswith("/all"):
        output_dir = output_dir[:-4]

    return output_dir


# Paths/config
OUTPUT_DIR = read_input_dir_from_settings("../Fit/settings.ini")
HOME_DIR = os.getcwd()

JOBS_DIR = os.path.join(HOME_DIR, "hadd_jobs")
LOGS_DIR = os.path.join(JOBS_DIR, "logs")

SETUP_SRC = os.path.abspath(
    os.path.join(HOME_DIR, "../Fit/condor_setup.sh")
)

HADD_J = 8


SamplesDict = {
    # For the other ttbar samples we need special treatment; see specialRulesCombos below.
    "data": ["data"],
    "W_jets": (
        ["Wenu_1_jets", "Wmunu_1_jets"]
        + ["Wenu_2_jets", "Wmunu_2_jets"]
        + ["Wenu_3_jets", "Wmunu_3_jets"]
        + ["Wtaunu_jets"]
    ),
    "Z_jets": (
        ["Zee_1_jets", "Zmumu_1_jets", "Ztautau_1_jets"]
        + ["Zee_2_jets", "Zmumu_2_jets", "Ztautau_2_jets"]
        + ["Zee_3_jets", "Zmumu_3_jets", "Ztautau_3_jets"]
        + ["Z_nunu"]
    ),
    "single_top": ["single_top_1", "single_top_2", "single_top_3"],
}


specialRulesCombos = {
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
    "ttbar_dilep_filtered_run2.root": [
        "ttbar_dilep_filtered_2018.root",
        "ttbar_dilep_filtered_2017.root",
        "ttbar_dilep_filtered_2016.root",
    ],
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
}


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
    years = ["2016", "2017", "2018", "2022", "2023", "2024"]

    for comboName, samples in samplesDict.items():
        active_years = years.copy()

        if comboName == "data":
            active_years = ["2015"] + active_years

        sampleList = []
        for sample in samples:
            sampleList += [(sample + "_" + year + ".root") for year in active_years]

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


# Condor helpers
def write_job_script(path: str, out_name: str, inputs: list[str]):
    with open(path, "w") as f:
        f.write("#!/bin/bash\n")
        f.write(f"source {shlex.quote(SETUP_SRC)}\n")

        out_path = os.path.join(OUTPUT_DIR, out_name)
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


def queue_combo(combo_name: str, combo_list: list[str]) -> bool:
    existing_inputs = [
        item for item in combo_list
        if os.path.exists(os.path.join(OUTPUT_DIR, item))
    ]

    missing_inputs = [
        item for item in combo_list
        if not os.path.exists(os.path.join(OUTPUT_DIR, item))
    ]

    if missing_inputs:
        print(
            WARNING(
                f"{combo_name}: skipping {len(missing_inputs)} missing inputs: "
                + ", ".join(missing_inputs[:8])
                + (" ..." if len(missing_inputs) > 8 else "")
            )
        )

    if not existing_inputs:
        print(ERROR(f"{combo_name}: no existing inputs, not submitting"))
        return False

    base, _ = os.path.splitext(combo_name)
    job_script = os.path.join(JOBS_DIR, f"hadd_{base}.sh")
    submit_file = os.path.join(JOBS_DIR, f"hadd_{base}.sub")

    write_job_script(job_script, combo_name, existing_inputs)
    write_submit_file(submit_file, job_script, base)

    print(INFO(f"Submitting {combo_name} with {len(existing_inputs)} inputs"))
    os.system(f"condor_submit {shlex.quote(submit_file)}")

    return True


def main():
    print(TITLE(f"Using OUTPUT_DIR = {OUTPUT_DIR}"))
    print(TITLE(f"Using SETUP_SRC  = {SETUP_SRC}"))

    os.makedirs(JOBS_DIR, exist_ok=True)
    os.makedirs(LOGS_DIR, exist_ok=True)

    # First build the inclusive combos.
    combos = createSampleCombos(SamplesDict)

    for name, lst in combos.items():
        queue_combo(name, lst)

    print("\n")

    # Manage special ttbar cases.
    for name, lst in specialRulesCombos.items():
        queue_combo(name, lst)

    print("\n")

    # Do the hadd for Run 2 and Run 3.
    runTwoYears = ["2015", "2016", "2017", "2018"]
    combosRunTwo = createSampleCombosForRun(SamplesDict, "_run2", runTwoYears)

    for name, lst in combosRunTwo.items():
        queue_combo(name, lst)

    runThreeYears = ["2022", "2023", "2024"]
    combosRunThree = createSampleCombosForRun(SamplesDict, "_run3", runThreeYears)

    for name, lst in combosRunThree.items():
        queue_combo(name, lst)

    print("\n")

    # Do the hadd for each year.
    years = ["2016", "2017", "2018", "2022", "2023", "2024"]

    for year in years:
        per_year = createSampleCombosPerYear(year, combos)
        for name, lst in per_year.items():
            queue_combo(name, lst)

    print("\n")
    print(INFO("Finished submitting hadd jobs."))


if __name__ == "__main__":
    main()
