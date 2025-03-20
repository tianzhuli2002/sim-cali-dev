# Description: This script creates a YML file with the b-enhanced regions for the analysis
import yaml
# Import the classes and dictionaries from the CreateLCRegions.py file
from CreateLCRegions import MyDumper, Region, WPs
    
# This dictionary contains the mapping between the name of the region and the variable used to select if the probe jet passed or failed the b-tagging WP.
# Like: {'pass' : 'Electron_pass_probetag_WP65_NOSYS', 'fail' : '!Electron_pass_probetag_WP65_NOSYS'}
tagDecisionDictionary={}
for wp in WPs:
    tagDecisionDictionary['pass'+wp] = 'Electron_pass_probetag_'+ wp +'_NOSYS'
    tagDecisionDictionary['fail'+wp] = '!Electron_pass_probetag_'+ wp +'_NOSYS'

# This dictionary contains the mapping between the name of the region and the flavour of the jet.
# Like: {'l' : 'Electron_pass_lFlavour_NOSYS'}
flavourOfProbeJetDictionary = {
    'l' :'Electron_pass_lFlavour_NOSYS',
    'c' :'Electron_pass_cFlavour_NOSYS',
    'b' :'Electron_pass_bFlavour_NOSYS',
    #'other':'Electron_pass_otherFlavour_NOSYS'
}

# Define a type for a list of regions
ListOfRegions = list[Region]

def splitByTaggingDecision(regions : ListOfRegions, tagDecisionDict : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for key,values in tagDecisionDict.items():
            newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor,variables_list=region.variables_list)
            resultRegions.append(newRegion)

    return resultRegions

def splitByFlavour(regions : ListOfRegions, flavourDict : dict):
    resultRegions = []
    for region in regions:
        for key,values in flavourDict.items():
            newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor,variables_list=region.variables_list)
            resultRegions.append(newRegion)

    return resultRegions

if __name__ == '__main__':
    # Create the base region
    baseSelectionName = 'Electron_basic_final_B'
    baseSelection = 'Electron_pass_basic_NOSYS && Electron_pass_transverseMass_NOSYS && Common_pass_met_NOSYS && Electron_pass_pt_NOSYS && Common_pass_klf_NOSYS && Electron_pass_bhadtag_NOSYS'
    TwoDHistogramAnchor = '*fit_2d_variables_B'
    OneDHistogramAnchor = ['*fit_variables_B']

    baseRegion = Region(baseSelectionName,baseSelection,histograms2D_anchor=TwoDHistogramAnchor,variables_list=OneDHistogramAnchor)
    # Create a list with the base region, this is expected by the next function.
    baseRegionList = [baseRegion]
    # Split the base region by fail and pass.
    outputRegionsByFailPass = splitByTaggingDecision(baseRegionList,tagDecisionDictionary)
    # Split the regions by the flavour of the jet.
    outputRegions = splitByFlavour(outputRegionsByFailPass,flavourOfProbeJetDictionary)

    # Append the efficiency regions to the output regions
    outputRegions = outputRegionsByFailPass + outputRegions

    # Open a file in write mode
    with open('BottomEnhancedRegions.yml', 'w') as file:
        for region in outputRegions:
            yaml.dump([region.toDict()], file,Dumper=MyDumper, sort_keys=False,default_style=None, default_flow_style=False)

    # Open the file and remove all single quotes from output and write the output to the same file
    with open('BottomEnhancedRegions.yml', 'r') as file:
        data = file.read()
        data = data.replace("'", "")
    with open('BottomEnhancedRegions.yml', 'w') as file:
        file.write(data)
