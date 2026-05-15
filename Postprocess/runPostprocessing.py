from argparse import ArgumentParser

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

# Job 1
def MergeFiles():
    from PostprocessingPython import mergeFiles
    mergeFiles.main()

# Job 2
def ProduceFlavourFractions():
    import os
    os.chdir('PostprocessingCpp')
    from ROOT import gROOT
    gROOT.ProcessLine(".L Postprocessing.cpp+")
    gROOT.ProcessLine(".x RunFlavourFractions.cpp")
    # Clean up
    os.system("rm *.d *.so *.pcm")

# Job 3
def ProducePtSplits(parameters):
    writeToFile = '('+parameters[0]+')'
    import os
    os.chdir('PostprocessingCpp')
    from ROOT import gROOT
    gROOT.ProcessLine(".L Postprocessing.cpp+")
    gROOT.ProcessLine(".x RunPtSplit.cpp"+writeToFile)
    # Clean up
    os.system("rm *.d *.so *.pcm")

# Job 4
def ProduceSVMassPerFlavour():
    import os
    os.chdir('PostprocessingCpp')
    from ROOT import gROOT
    gROOT.ProcessLine(".L Postprocessing.cpp+")
    gROOT.ProcessLine(".x RunSVMassPerFlavour.cpp")
    # Clean up
    os.system("rm *.d *.so *.pcm")

# Job 5
def MakePlots():
    # First produce the config files
    import os
    from PostprocessingPython.Plotter import createConfig
    # This saves the config files in the Plotter directory
    os.chdir('PostprocessingPython/Plotter')
    createConfig.main()
    # Now run the plotter (since the config files are already there)
    os.system('trex-fitter hwd pre_fit_variables.yaml')

# Job 6
def CheckOutputs(pathToResults):
    # First produce the config files
    import os
    from PostprocessingPython import checkOuputs
    checkOuputs.main(pathToResults)

def ProducePerFlavourHyperB():
    import os
    os.chdir('PostprocessingCpp')
    from ROOT import gROOT
    gROOT.ProcessLine(".L Postprocessing.cpp+")
    gROOT.ProcessLine(".x RunPerFlavourHyPERB.cpp")
    # Clean up
    os.system("rm *.d *.so *.pcm")
    

def CheckArguments(jobParamsDict,numberExpectedParams):
    if len(jobParamsDict) != numberExpectedParams:
        print(ERROR("\tERROR: The number of parameters is not correct for this job."))
        exit(1)

def MasterExecuter(jobsToRun):
    # Create a dictionary with the job number and the parameters like {"1":[],"2":["true","abc"],"3":["false"]}
    jobParamsDict = {}
    for job in jobsToRun:
        if '-' in job:
            elements = job.split('-')
            jobParamsDict[elements[0]] = elements[1:]
        else:
            jobParamsDict[job] = []

    # Run corresponding jobs
    if '1' in jobParamsDict:
        print(INFO("Running job 1..."))
        CheckArguments(jobParamsDict['1'],0)
        MergeFiles()

    if '2' in jobParamsDict:
        print(INFO("Running job 2..."))
        CheckArguments(jobParamsDict['2'],0)
        ProduceFlavourFractions()
        
    if '3' in jobParamsDict:
        print(INFO("Running job 3..."))
        CheckArguments(jobParamsDict['3'],1)
        ProducePtSplits(jobParamsDict['3'])

    if '4' in jobParamsDict:
        print(INFO("Running job 4..."))
        CheckArguments(jobParamsDict['4'],0)
        ProduceSVMassPerFlavour()
    
    if '5' in jobParamsDict:
        print(INFO("Running job 5..."))
        CheckArguments(jobParamsDict['5'],0)
        MakePlots()

    if '6' in jobParamsDict:
        print(INFO("Running job 6..."))
        CheckArguments(jobParamsDict['6'],1)
        CheckOutputs(jobParamsDict['6'][0])

    if '7' in jobParamsDict:
        print(INFO("Running job 7..."))
        CheckArguments(jobParamsDict['7'],0)
        ProducePerFlavourHyperBMassPerFlavour()
        

def PrintJobs():
    # Print the jobs that are available
    print(TITLE("The list of possible jobs to run are: "))
    print (HEADER("1.")+" Merge output files.")
    print (HEADER("2.")+" Produce the flavour fractions histograms.")
    print (HEADER("3.")+" Split output files in pT bins."+WARNING(" Parameters: CreateNewFiles->true/false"))
    print (HEADER("4.")+" Produce the plots showing SV mass split by flavour for final selection.")
    print (HEADER("5.")+" Make plots (using TRexFitter) with the settings defined under PostprocessingPython/Plotter.")
    print (HEADER("6.")+" Check the outputs from condor jobs to see which samples are missing from the results directory."+WARNING(" Parameters: Path to the .root results"))
    print(HEADER("7.")+" Produce the per flavour plots for HyPER B regions")
def main():
    parser = ArgumentParser()
    group = parser.add_mutually_exclusive_group()  
    group.add_argument('--jobs', help="A list of comma separated numbers representing the jobs to be run.\n If a jobs needs parameters pass them with a hyphen after the job number. \n Like 1,2-true-abc,3-false .", type=str)
    group.add_argument('--print-jobs', help="Input file", action='store_true')
    args = parser.parse_args()

    if args.print_jobs:
        PrintJobs()
    else:
        if args.jobs is None:
            print(ERROR("No jobs to run."))
            PrintJobs()
            exit(1)
        
        jobsToRun = args.jobs.split(',')
        MasterExecuter(jobsToRun)


if __name__ == '__main__':
    main()

