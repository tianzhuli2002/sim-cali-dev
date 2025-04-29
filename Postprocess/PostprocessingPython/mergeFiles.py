import os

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

SamplesDict = {
    # For the other ttbar samples we need special treatment se dicts below
    'data' : ['data'],
    'ttbar_allhad': ['ttbar_allhad'],
    'ttbar_cb': ['ttbar_cb'],
    'W_jets' : ['Wenu_1_jets','Wmunu_1_jets']+['Wenu_2_jets','Wmunu_2_jets']+['Wenu_3_jets','Wmunu_3_jets']+['Wtaunu_jets'],
    'Z_jets' : ['Zee_1_jets','Zmumu_1_jets','Ztautau_1_jets']+['Zee_2_jets','Zmumu_2_jets','Ztautau_2_jets']+['Zee_3_jets','Zmumu_3_jets','Ztautau_3_jets']+['Z_nunu'],
    'single_top' : ['single_top_1','single_top_2','single_top_3'],
    'diboson' : ['diboson_hadW','diboson_hadZ','diboson_lep'],
}

specialRulesCombos = {
    'ttbar_nonallhad.root' : ['ttbar_nonallhad_2018.root','ttbar_nonallhad_2017.root','ttbar_nonallhad_2016.root',
                                          'ttbar_singlelep_2022.root','ttbar_singlelep_2023.root',
                                          'ttbar_dilep_2022.root','ttbar_dilep_2023.root'],
    'ttbar_nonallhad_run2.root' : ['ttbar_nonallhad_2018.root','ttbar_nonallhad_2017.root','ttbar_nonallhad_2016.root'],
    'ttbar_nonallhad_run3.root' : ['ttbar_singlelep_2022.root','ttbar_singlelep_2023.root','ttbar_dilep_2022.root','ttbar_dilep_2023.root'],
    'ttbar_dilep_filtered_run2.root' : ['ttbar_dilep_filtered_2018.root','ttbar_dilep_filtered_2017.root','ttbar_dilep_filtered_2016.root'],
    'ttbar_singlelep_run3.root':['ttbar_singlelep_2022.root','ttbar_singlelep_2023.root'],
    'ttbar_dilep_run3.root':['ttbar_dilep_2022.root','ttbar_dilep_2023.root'],     
    'ttbar_singlelep_herwig_run2.root':['ttbar_singlelep_herwig_2018.root','ttbar_singlelep_herwig_2017.root','ttbar_singlelep_herwig_2016.root'],
    'ttbar_dilep_herwig_run2.root':['ttbar_dilep_herwig_2018.root','ttbar_dilep_herwig_2017.root','ttbar_dilep_herwig_2016.root'],
    'ttbar_allhad_herwig_run2.root':['ttbar_allhad_herwig_2018.root','ttbar_allhad_herwig_2017.root','ttbar_allhad_herwig_2016.root'],
    'ttbar_singlelep_herwig_run3.root':['ttbar_singlelep_herwig_2022.root','ttbar_singlelep_herwig_2023.root'],
    'ttbar_dilep_herwig_run3.root':['ttbar_dilep_herwig_2022.root','ttbar_dilep_herwig_2023.root'],
    'ttbar_herwig_run2.root':['ttbar_singlelep_herwig_2018.root','ttbar_singlelep_herwig_2017.root','ttbar_singlelep_herwig_2016.root','ttbar_dilep_herwig_2018.root','ttbar_dilep_herwig_2017.root','ttbar_dilep_herwig_2016.root','ttbar_allhad_herwig_2018.root','ttbar_allhad_herwig_2017.root','ttbar_allhad_herwig_2016.root'], 
}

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
    years = ['2016','2017','2018','2022','2023']
    for comboName, samples in samplesDict.items():
        if comboName == 'data':
            years.append('2015')
        sampleList = []
        for sample in samples:
            sampleList += [(sample + '_' + year + '.root' ) for year in years]
            
        combos[comboName+'.root'] = sampleList
        # Drop 2015 from the list after finished with data
        if comboName == 'data':
            years.remove('2015')

    return combos

def createSampleCombosPerYear(year : str, combos : dict[str,list[str]]):
    comboPerYear = {}
    for comboName, comboList in combos.items():
        comboListPerYear = []
        for sample in comboList:
            if year in sample:
                comboListPerYear.append(sample)

        comboPerYear[comboName[:-5]+'_'+year+'.root'] = comboListPerYear
    return comboPerYear


def haddCombo(comboName : str, comboList : list[str]):
    if len(comboList) == 0:
        print('ERROR: No files to hadd for ' + comboName)
        exit(1)
    if len(comboList) == 1:
        return
    
    haddCommand = 'hadd -f -j 8 ' + comboName + ' ' + ' '.join(comboList)
    print(INFO(haddCommand))
    os.system(haddCommand)
    print('\n')


def main():
    #os.chdir('/home/dbaronmo/Work/results/')
    os.chdir('/data/sdellasa/QT_SimCalib/ntuples/postFastFrames')

    # First build the combos
    combos = createSampleCombos(SamplesDict)
    # Do the hadd for all years
    for comboName, comboList in combos.items():
        haddCombo(comboName,comboList)
    print('\n\n')

    # Manage the special cases
    for comboName, comboList in specialRulesCombos.items():
        haddCombo(comboName,comboList)
    print('\n\n')

     # Do the hadd for RUN2 and RUN3
    runTowYears = ['2015','2016','2017','2018']
    combosRunTwo = createSampleCombosForRun(SamplesDict,'_run2',runTowYears)
    for comboName, comboList in combosRunTwo.items():
        haddCombo(comboName,comboList)

    runThreeYears = ['2022','2023']
    combosRunThree = createSampleCombosForRun(SamplesDict,'_run3',runThreeYears)
    for comboName, comboList in combosRunThree.items():
        haddCombo(comboName,comboList)
    print('\n\n')

    # Do the hadd for each year
    years = ['2016','2017','2018','2022','2023']
    for year in years:
        combosPerYear = createSampleCombosPerYear(year,combos)
        for comboName, comboList in combosPerYear.items():
            haddCombo(comboName,comboList)
    print('\n\n')


if __name__=='__main__':
    main()

