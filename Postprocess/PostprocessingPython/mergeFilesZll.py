import os, re, shlex, pathlib

# Define the colors for the output
class bcolors:
    HEADER = '\033[95m'
    OKBLUE = '\033[94m'
    OKCYAN = '\033[96m'
    OKGREEN = '\033[92m'
    WARNING = '\033[93m'
    FAIL = '\033[91m'
    ENDC = '\033[0m'
    BOLD = '\033[1m'
    UNDERLINE = '\033[4m'
def INFO(text):
    return bcolors.OKGREEN+text+bcolors.ENDC
def TITLE(text):
    return bcolors.OKBLUE+bcolors.BOLD+text+bcolors.ENDC
def HEADER(text):
    return bcolors.HEADER+bcolors.BOLD+bcolors.OKBLUE+bcolors.UNDERLINE+text+bcolors.ENDC
def WARNING(text):
    return bcolors.WARNING+text+bcolors.ENDC
def ERROR(text):
    return bcolors.FAIL+text+bcolors.ENDC

# Paths/config 
OUTPUT_DIR = "/data/leet/FFTutorial/output_histograms_calibration_cdi_20_3"  #also contains input files
HOME_DIR   = "/home/leet" #chicago no longer wants condor jobs in /data
JOBS_DIR   = os.path.join(HOME_DIR, "hadd_jobs") #directory containing the bash scripts and submit files
LOGS_DIR   = os.path.join(JOBS_DIR, "logs")
SETUP_SRC  = "/data/leet/FFTutorial/myanalysis-fastframes/Fit/condor_setup.sh" 
HADD_J     = 8  # number of cores per job

SamplesDict = {
    "Zll_data": [
        "data",
    ],

    "Zll_W_jets": [
        "Wenu_1_jets", "Wenu_2_jets", "Wenu_3_jets",
        "Wmunu_1_jets", "Wmunu_2_jets", "Wmunu_3_jets",
        "Wtaunu_jets",
    ],

    "Zll_Z_jets": [
        "Zee_1_jets", "Zee_2_jets", "Zee_3_jets",
        "Zmumu_1_jets", "Zmumu_2_jets", "Zmumu_3_jets",
        "Ztautau_1_jets", "Ztautau_2_jets", "Ztautau_3_jets",
    ],
    "Zll_Z_jets_MadGraph": [
        "Zjets_MadGraph",
    ],

    "Zll_single_top": [
        "single_top_1",
        "single_top_2",
        "single_top_3",
    ],

    "Zll_diboson": [
        "diboson_hadW",
        "diboson_hadZ",
        "diboson_lep"
    ],

    "Zll_ttbar_dilep": [
        "ttbar_dilep",
    ],

    "Zll_ttbar_singlelep": [
        "ttbar_singlelep",
    ],
    
}


# specialRulesCombos = {
#     'ttbar_nonallhad.root' : ['ttbar_nonallhad_2018.root','ttbar_nonallhad_2017.root','ttbar_nonallhad_2016.root',
#                                           'ttbar_singlelep_2022.root','ttbar_singlelep_2023.root','ttbar_singlelep_2024.root'
#                                           'ttbar_dilep_2022.root','ttbar_dilep_2023.root','ttbar_dilep_2024.root'],
#     'ttbar_nonallhad_run2.root' : ['ttbar_nonallhad_2018.root','ttbar_nonallhad_2017.root','ttbar_nonallhad_2016.root'],
#     'ttbar_nonallhad_run3.root' : ['ttbar_singlelep_2022.root','ttbar_singlelep_2023.root','ttbar_singlelep_2024.root','ttbar_dilep_2022.root','ttbar_dilep_2023.root','ttbar_dilep_2024.root'],
#     'ttbar_dilep_filtered_run2.root' : ['ttbar_dilep_filtered_2018.root','ttbar_dilep_filtered_2017.root','ttbar_dilep_filtered_2016.root'],
#     'ttbar_singlelep_run3.root':['ttbar_singlelep_2022.root','ttbar_singlelep_2023.root','ttbar_singlelep_2024.root'],
#     'ttbar_dilep_run3.root':['ttbar_dilep_2022.root','ttbar_dilep_2023.root','ttbar_dilep_2024.root'],     
#     'ttbar_singlelep_herwig_run2.root':['ttbar_singlelep_herwig_2018.root','ttbar_singlelep_herwig_2017.root','ttbar_singlelep_herwig_2016.root'],
#     'ttbar_dilep_herwig_run2.root':['ttbar_dilep_herwig_2018.root','ttbar_dilep_herwig_2017.root','ttbar_dilep_herwig_2016.root'],
#     'ttbar_allhad_herwig_run2.root':['ttbar_allhad_herwig_2018.root','ttbar_allhad_herwig_2017.root','ttbar_allhad_herwig_2016.root'],
#     'ttbar_singlelep_herwig_run3.root':['ttbar_singlelep_herwig_2022.root','ttbar_singlelep_herwig_2023.root','ttbar_singlelep_herwig_2024.root'],
#     'ttbar_dilep_herwig_run3.root':['ttbar_dilep_herwig_2022.root','ttbar_dilep_herwig_2023.root','ttbar_dilep_herwig_2024.root'],
#     'ttbar_herwig_run2.root':['ttbar_singlelep_herwig_2018.root','ttbar_singlelep_herwig_2017.root','ttbar_singlelep_herwig_2016.root','ttbar_dilep_herwig_2018.root','ttbar_dilep_herwig_2017.root','ttbar_dilep_herwig_2016.root','ttbar_allhad_herwig_2018.root','ttbar_allhad_herwig_2017.root','ttbar_allhad_herwig_2016.root'], 
#     'ttbar_nonallhad_herwig_run2.root':['ttbar_singlelep_herwig_2018.root','ttbar_singlelep_herwig_2017.root','ttbar_singlelep_herwig_2016.root','ttbar_dilep_herwig_2018.root','ttbar_dilep_herwig_2017.root','ttbar_dilep_herwig_2016.root'], 
#     'ttbar_nonallhad_herwig_run3.root':['ttbar_singlelep_herwig_2022.root','ttbar_singlelep_herwig_2023.root','ttbar_singlelep_herwig_2024.root','ttbar_dilep_herwig_2022.root','ttbar_dilep_herwig_2023.root','ttbar_dilep_herwig_2024.root'], 
# }

def createSampleCombosForRun(samplesDict, runName, runYears):
    combos = {}
    for comboName, samples in samplesDict.items():
        years = runYears.copy()
        if comboName != 'data' and '2015' in years:
            years.remove('2015')
        sampleList = []
        for sample in samples:
            sampleList += [(sample + '_' + year + '.root' ) for year in years]
            
        combos[comboName+runName+'.root'] = sampleList

    return combos

def createSampleCombos(samplesDict):
    combos = {}
    years = ["2022", "2023", "2024"]   # Run-3 only

    for comboName, samples in samplesDict.items():
        sampleList = []
        for sample in samples:
            sampleList += [(sample + "_" + year + ".root") for year in years]

        combos[comboName + ".root"] = sampleList

    return combos

# def createSampleCombos(samplesDict):
#     combos = {}
#     years = ['2016','2017','2018','2022','2023','2024']
#     for comboName, samples in samplesDict.items():
#         if comboName == 'data':
#             years.append('2015')
#         sampleList = []
#         for sample in samples:
#             sampleList += [(sample + '_' + year + '.root' ) for year in years]
            
#         combos[comboName+'.root'] = sampleList
#         # Drop 2015 from the list after finished with data
#         if comboName == 'data':
#             years.remove('2015')

#     return combos

def createSampleCombosPerYear(year : str, combos : dict[str,list[str]]):
    comboPerYear = {}
    for comboName, comboList in combos.items():
        comboListPerYear = []
        for sample in comboList:
            if year in sample:
                comboListPerYear.append(sample)

        comboPerYear[comboName[:-5]+'_'+year+'.root'] = comboListPerYear
    return comboPerYear


# def haddCombo(comboName : str, comboList : list[str]): #if you want to run the script locally
#     if len(comboList) == 0:
#         print('ERROR: No files to hadd for ' + comboName)
#         exit(1)
#     if len(comboList) == 1:
#         return
    
#     haddCommand = 'hadd -f -j 8 ' + comboName + ' ' + ' '.join(comboList)
#     print(INFO(haddCommand))
#     os.system(haddCommand)
#     print('\n')

# Condor helpers
def write_job_script(path: str, out_name: str, inputs: list[str]):
    with open(path, "w") as f:
        f.write("#!/bin/bash\n")
        f.write(f"source {SETUP_SRC}\n")
        # f.write(f"cd {shlex.quote(OUTPUT_DIR)}\n")
        out_path = os.path.join(OUTPUT_DIR, out_name)
        inputs_q = " ".join(shlex.quote(os.path.join(OUTPUT_DIR, x)) for x in inputs)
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
        f.write(f"+queue=\"short\"\n")
        f.write("queue\n")

def queue_combo(combo_name: str, combo_list: list[str]) -> bool:
    base, _ = os.path.splitext(combo_name)      # e.g. "W_jets"
    job_script  = os.path.join(JOBS_DIR, f"hadd_{base}.sh")
    submit_file = os.path.join(JOBS_DIR, f"hadd_{base}.sub")

    write_job_script(job_script, combo_name, combo_list)
    write_submit_file(submit_file, job_script, base)
    print(INFO(f"Submitting {combo_name} with {len(combo_list)} inputs"))
    os.system(f"condor_submit {shlex.quote(submit_file)}")
    return True

def main():
    os.makedirs(LOGS_DIR, exist_ok=True)
    # os.chdir(OUTPUT_DIR)

    # First build the combos
    combos = createSampleCombos(SamplesDict)
    # Do the hadd for all years
    for name, lst in combos.items():
        queue_combo(name, lst)
    print('\n\n')

    # # Manage the special cases
    # for name, lst in specialRulesCombos.items():
    #     queue_combo(name, lst)
    # print('\n\n')

     # Do the hadd for RUN2 and RUN3
    # runTowYears = ['2015','2016','2017','2018']
    # combosRunTwo = createSampleCombosForRun(SamplesDict,'_run2',runTowYears)
    # for name, lst in combosRunTwo.items():
    #     queue_combo(name, lst)

    runThreeYears = ['2022','2023','2024']
    combosRunThree = createSampleCombosForRun(SamplesDict,'_run2',runThreeYears)
    for name, lst in combosRunThree.items():
        queue_combo(name, lst)
    print('\n\n')

    # Do the hadd for each year
    years = ['2022','2023', '2024']
    for y in years:
        per = createSampleCombosPerYear(y, combos)
        for name, lst in per.items():
            queue_combo(name, lst)
    print('\n\n')


if __name__=='__main__':
    main()

