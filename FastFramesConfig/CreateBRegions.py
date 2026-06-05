# Description: This script creates a YML file with the b-enhanced regions for the analysis
import yaml
# Import the classes and dictionaries from the CreateLCRegions.py file
from CreateLCRegions import MyDumper, Region, WPs, recoAlgos
    

# This dictionary contains the mapping between the name of the region and the variable used to select if the probe jet passed or failed the b-tagging WP.
# Like: {'pass' : 'Electron_pass_probetag_WP65_NOSYS', 'fail' : '!Electron_pass_probetag_WP65_NOSYS'}
tagDecisionDictionary={}
for reco in recoAlgos:
    tagDecisionDictionary[reco] = {}
    for wp in WPs:
        tagDecisionDictionary[reco]['pass'+wp] = f'Electron_pass_probetag_{wp}_{reco}_NOSYS'
        tagDecisionDictionary[reco]['fail'+wp] = f'!Electron_pass_probetag_{wp}_{reco}_NOSYS'

# This dictionary contains the mapping between the name of the region and the flavour of the jet.
# Like: {'l' : 'Electron_pass_lFlavour_NOSYS'}
flavourOfProbeJetDictionary = {}
for reco in recoAlgos:
    flavourOfProbeJetDictionary[reco] = {}
    flavourOfProbeJetDictionary[reco]['l'] = f'Electron_pass_{reco}_lFlavour_NOSYS'
    flavourOfProbeJetDictionary[reco]['c'] = f'Electron_pass_{reco}_cFlavour_NOSYS'
    flavourOfProbeJetDictionary[reco]['b'] = f'Electron_pass_{reco}_bFlavour_NOSYS'
    #'other':'Electron_pass_otherFlavour_NOSYS'

# Define a type for a list of regions
ListOfRegions = list[Region]

def splitByTaggingDecision(regions : ListOfRegions, tagDecisionDict : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for reco, subDict in tagDecisionDict.items():
            if reco in region.name: 
                for key, value in subDict.items():
                    newRegion = Region(region.name+'_'+key,region.selectionString+' && '+value,histograms2D_anchor=region.histograms2D_anchor,variables_list=region.variables_list)
                    resultRegions.append(newRegion)

    return resultRegions

def splitByFlavour(regions : ListOfRegions, flavourDict : dict):
    resultRegions = []
    for region in regions:
        for reco, subDict in flavourDict.items():
            if reco in region.name: 
                for key, value in subDict.items():
                    newRegion = Region(region.name+'_'+key,region.selectionString+' && '+value,histograms2D_anchor=region.histograms2D_anchor,variables_list=region.variables_list)
                    resultRegions.append(newRegion)

    return resultRegions

if __name__ == '__main__':

    baseRegionList = []

    for reco in recoAlgos:
        # Create the base region
        baseSelectionName = f'Electron_basic_final_{reco}_B'
        baseSelection = f'Electron_pass_basic_NOSYS && Electron_pass_transverseMass_NOSYS && Common_pass_met_NOSYS && Electron_pass_pt_NOSYS && Electron_pass_bhadtag_{reco}_NOSYS'
        if reco == 'KLF':
            baseSelection += ' && Common_pass_klf_NOSYS'
        elif reco == 'HyPER':
            baseSelection += ' && Common_pass_hyper_NOSYS'
        TwoDHistogramAnchor = f'*fit_2d_variables_B_{reco}'
        OneDHistogramAnchor = [f'*fit_variables_B_{reco}']

        baseRegion = Region(baseSelectionName,baseSelection,histograms2D_anchor=TwoDHistogramAnchor,variables_list=OneDHistogramAnchor)
        # Create a list with the base region, this is expected by the next function.
        baseRegionList.append(baseRegion)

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
