# Import classes from configInputs.py
from .configInputsZll import Sample, Variable
# Import the actual samples, variables and CreateNormFactorsFor dictionary
from .configInputsZll import CreateNormFactorsFor, samples, variables

# Function to modify the samples list per year
def setYear(year : str, samples : list[Sample]):
    # Set the root file name for each sample
    for sample in samples:
        sample.m_rootFile = sample.m_rootFile[:-5]+'_'+year+'.root'
    return samples

# Print the dictionary to screen with the first element without indentation and the rest with two spaces of indentation
def printDict(dictionary : dict):
    first = True
    for key, value in dictionary.items():
        if first:
            print(key,':',' ',value,sep='')
            first = False
        else:
            print('  '+str(key),':',' ',value,sep='')

# Same function but it writes to a file
def writeDictToFile(dictionary : dict, file):
    first = True
    for key, value in dictionary.items():
        if first:
            file.write(key+': '+str(value)+'\n')
            first = False
        else:
            file.write('  '+str(key)+': '+str(value)+'\n')

def buildRegions(variables : list[Variable]) -> list[dict]:
    listOfRegions = []
    region = {}
    for variable in variables:
        region['Region'] = variable.m_name
        region['Type'] = variable.m_type
        region['Label'] = '"' + variable.m_plotLabel + '"'
        region['ShortLabel'] = '"' + variable.m_plotLabel + '"'
        region['VariableTitle'] = '"' + variable.m_xLabel + '"'
        if variable.m_cutValues != []:
            region['BinDividers'] = ','.join([str(i) for i in variable.m_cutValues])
        if variable.m_rebin != 1:
            region['Rebin'] = variable.m_rebin
        if variable.m_rebinning != []:
            region['Rebinning'] = ','.join([str(i) for i in variable.m_rebinning])
            region['BinWidth'] = variable.m_perBinNorm
        if variable.m_logPlot:
            region['LogScale'] = 'True'
        listOfRegions.append(region)
        region = {}
    return listOfRegions

# Creates a dictionary with:
# Key: region+var name
# Value: list of samples (each sample is a dictionary)
def buildVars(variables : list[Variable] , samples : list[Sample], createNormFactorsFor : list[dict]) -> dict:
    masterDict = {}
    for variable in variables:
        masterDict[variable.m_name] = []
        singleSampleDict = {}
        for sample in samples:
            singleSampleDict['Sample'] = sample.m_name+'_'+variable.m_name
            # Check if we need to create a norm factor for this sample
            if sample.m_name in list(createNormFactorsFor.keys()):
                createNormFactorsFor[sample.m_name]['Samples'].append(
    sample.m_name + '_' + variable.m_name
)

            singleSampleDict['Type'] = sample.m_type
            singleSampleDict['HistoFile'] = sample.m_rootFile[:-5] # Remove the .root from the root file name 
            singleSampleDict['Title'] = sample.m_name
            singleSampleDict['HistoName'] = variable.m_histoName
            singleSampleDict['FillColor'] = sample.m_fillColor
            singleSampleDict['LineColor'] = sample.m_lineColor
            singleSampleDict['Regions'] = variable.m_name
            # if sample.m_type != 'DATA':
            #     NormToSamplelist =[]
            #     for s in variables:
            #         NormToSamplelist.append('data_'+s.m_name)
            #     singleSampleDict['NormToSample'] = ','.join(NormToSamplelist)


            masterDict[variable.m_name].append(singleSampleDict)
            singleSampleDict = {}

    return masterDict

def printRegions(listOfRegions : list[dict]):
    for region in listOfRegions:
        printDict(region)
        print('\n')

def main():
    global samples
    global variables
    global CreateNormFactorsFor
    # General options
    year = ''
    if year!='':
        samples = setYear(year,samples)

    # First do the regions
    regions = buildRegions(variables)
    with open('Regions.txt','w') as file:
        for region in regions:
            writeDictToFile(region,file)
            file.write('\n')
    
    # Then the samples part
    masterDict = buildVars(variables,samples,CreateNormFactorsFor)
    with open('Variables.txt','w') as file:
        for key, value in masterDict.items():
            file.write('##################################################\n')
            file.write('#### '+key+' ####\n')
            file.write('##################################################\n')
            for sample in value:
                writeDictToFile(sample,file)
                file.write('\n')

    # Write SFs to a file
    with open('NormFactors.txt','w') as file:
        for key, value in CreateNormFactorsFor.items():
            value['Samples'] = ','.join(value['Samples'])
            writeDictToFile(value,file)
            file.write('\n')

if __name__ == "__main__":
    print("This is part of a library and should not be run as a standalone script.")