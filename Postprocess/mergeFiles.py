import os

SamplesDict = {
    'data' : ['data'],
    'ttbar' : ['ttbar'],
    'ttbar_other': ['ttbar_other'],
    'ttbar_dilep': ['ttbar_dilep'],
    'W_jets' : ['Wenu_1_jets','Wmunu_1_jets']+['Wenu_2_jets','Wmunu_2_jets']+['Wenu_3_jets','Wmunu_3_jets']+['Wtaunu_jets'],
    'Z_jets' : ['Zee_1_jets','Zmumu_1_jets','Ztautau_1_jets']+['Zee_2_jets','Zmumu_2_jets','Ztautau_2_jets']+['Zee_3_jets','Zmumu_3_jets','Ztautau_3_jets']+['Z_nunu'],
    'single_top' : ['single_top_1','single_top_2','single_top_3'],
    'diboson' : ['diboson_hadW','diboson_hadZ','diboson_lep'],
}

def createSampleCombos(samplesDict):
    combos = {}
    years = ['2016','2017','2018']
    for comboName, samples in samplesDict.items():
        if comboName == 'data':
            years.append('2015')
        sampleList = []
        for sample in samples:
            sampleList += [(sample + '_' + year + '.root' ) for year in years]
            
        combos[comboName+'.root'] = sampleList
        years = ['2016','2017','2018']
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
    
    haddCommand = 'hadd -f ' + comboName + ' ' + ' '.join(comboList)
    print(haddCommand)
    os.system(haddCommand)


def main():
    os.chdir('/home/dbaronmo/Work/results/')


    # First build the combos
    combos = createSampleCombos(SamplesDict)

    # Do the hadd for all years
    for comboName, comboList in combos.items():
        haddCombo(comboName,comboList)
    print('\n\n')
    # Do the hadd for each year
    years = ['2016','2017','2018']
    for year in years:
        combosPerYear = createSampleCombosPerYear(year,combos)
        for comboName, comboList in combosPerYear.items():
            haddCombo(comboName,comboList)
        print('\n\n')

if __name__=='__main__':
    main()

