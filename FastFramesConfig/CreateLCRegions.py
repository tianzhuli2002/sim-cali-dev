# Description: This script creates a YML file with the light/charm-enhanced regions for the analysis
import yaml

ENABLE_MUON_EFF_REGIONS = False
ENABLE_MUON_GN2_SPLITS = False

# To increase indentation of lists in the YML file
class MyDumper(yaml.Dumper):

    def increase_indent(self, flow=False, indentless=False):
        return super(MyDumper, self).increase_indent(flow, False)

# Define a region object
class Region:
    def __init__(self,name,selectionString, histograms2D_anchor='' ,histograms3D_anchor='' ,variables_list=[]):
        self.name = name
        self.selectionString = selectionString
        self.histograms2D_anchor = histograms2D_anchor
        self.histograms3D_anchor = histograms3D_anchor
        self.variables_list = variables_list

    def toDict(self):
        outputDic = {
            'name': self.name,
            'selection': self.selectionString,
            'histograms_2d': self.histograms2D_anchor,
            'histograms_3d': self.histograms3D_anchor,
            'variables': self.variables_list
        }
        if self.histograms2D_anchor == '':
            outputDic.pop('histograms_2d')
        if self.histograms3D_anchor == '':
            outputDic.pop('histograms_3d')
        return outputDic
    
# This dictionary contains the mapping between the name of the region and the variable used to indicate the number of b-tags.
# Like: {'2bTWP65' : 'Muon_pass_2bT_WP65_NOSYS'}
WPs = ['PCBTWP65','PCBTWP70','PCBTWP77','PCBTWP85','PCBTWP90','PCBTWP100']
recoAlgos = ['HyPER']

numberOfBTagsDictionary={} # For inclusive calibration
for reco in recoAlgos:
    numberOfBTagsDictionary[reco]={}
    for wp in WPs:
        if 'PCBT' not in wp:
            numberOfBTagsDictionary[reco]['2bT'+wp] = f'Muon_pass_2bT_{wp}_{reco}_NOSYS'
            numberOfBTagsDictionary[reco]['1bT'+wp] = f'Muon_pass_1bT_{wp}_{reco}_NOSYS'
            numberOfBTagsDictionary[reco]['0bT'+wp] = f'Muon_pass_0bT_{wp}_{reco}_NOSYS'

combinationsPCBTDictionary={} # For PCBT calibration
for reco in recoAlgos:
    combinationsPCBTDictionary[reco]={}
    for wp1 in WPs:
        if 'PCBT' in wp1:
            for wp2 in WPs:
                if 'PCBT' in wp2:
                    key = wp1+'_'+wp2
                    combinationsPCBTDictionary[reco][key] = f'Muon_pass_W1Tag_{wp1}_{reco}_NOSYS && Muon_pass_W2Tag_{wp2}_{reco}_NOSYS'



# This dictionary contains the mapping between the name of the region and the flavour of the light jets.
# Like: {'ll' : 'Muon_pass_llFlavour_NOSYS'}
flavourOfLightJetsDictionary = {}
for reco in recoAlgos:
    flavourOfLightJetsDictionary[reco]={}
    flavourOfLightJetsDictionary[reco]['ll']=f'Muon_pass_{reco}_llFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['lc']=f'Muon_pass_{reco}_lcFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['cl']=f'Muon_pass_{reco}_clFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['lb']=f'Muon_pass_{reco}_lbFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['bl']=f'Muon_pass_{reco}_blFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['cb']=f'Muon_pass_{reco}_cbFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['bc']=f'Muon_pass_{reco}_bcFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['cc']=f'Muon_pass_{reco}_ccFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['bb']=f'Muon_pass_{reco}_bbFlavour_NOSYS'
    flavourOfLightJetsDictionary[reco]['lxl']=f'Muon_pass_{reco}_llFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['llx']=f'Muon_pass_{reco}_llFlavour_NOSYS && Muon_pass_W2Tag_'
    flavourOfLightJetsDictionary[reco]['lxc']=f'Muon_pass_{reco}_lcFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['lcx']=f'Muon_pass_{reco}_lcFlavour_NOSYS && Muon_pass_W2Tag_'
    flavourOfLightJetsDictionary[reco]['cxl']=f'Muon_pass_{reco}_clFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['clx']=f'Muon_pass_{reco}_clFlavour_NOSYS && Muon_pass_W2Tag_'
    flavourOfLightJetsDictionary[reco]['lxb']=f'Muon_pass_{reco}_lbFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['lbx']=f'Muon_pass_{reco}_lbFlavour_NOSYS && Muon_pass_W2Tag_'
    flavourOfLightJetsDictionary[reco]['bxl']=f'Muon_pass_{reco}_blFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['blx']=f'Muon_pass_{reco}_blFlavour_NOSYS && Muon_pass_W2Tag_'
    flavourOfLightJetsDictionary[reco]['cxb']=f'Muon_pass_{reco}_cbFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['cbx']=f'Muon_pass_{reco}_cbFlavour_NOSYS && Muon_pass_W2Tag_'
    flavourOfLightJetsDictionary[reco]['bxc']=f'Muon_pass_{reco}_bcFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['bcx']=f'Muon_pass_{reco}_bcFlavour_NOSYS && Muon_pass_W2Tag_'
    flavourOfLightJetsDictionary[reco]['cxc']=f'Muon_pass_{reco}_ccFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['ccx']=f'Muon_pass_{reco}_ccFlavour_NOSYS && Muon_pass_W2Tag_'
    flavourOfLightJetsDictionary[reco]['bxb']=f'Muon_pass_{reco}_bbFlavour_NOSYS && Muon_pass_W1Tag_'
    flavourOfLightJetsDictionary[reco]['bbx']=f'Muon_pass_{reco}_bbFlavour_NOSYS && Muon_pass_W2Tag_'
    #'other':'Muon_pass_otherFlavour_NOSYS'


# Define a type for a list of regions
ListOfRegions = list[Region]


def splitByNumberOfBTags(regions : ListOfRegions, nBTagsDictionary : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for reco, subDict in nBTagsDictionary.items():
            if reco in region.name:
                for key,values in subDict.items():
                    newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                    resultRegions.append(newRegion)

    return resultRegions

def splitByPCBTCombinations(regions : ListOfRegions, combinationPCBTDictionary : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for reco, subDict in combinationPCBTDictionary.items():
            if reco in region.name:
                for key,values in subDict.items():
                    newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                    resultRegions.append(newRegion)

    return resultRegions

def splitByFlavourOfJets(regions : ListOfRegions, nBTagsDictionary : dict):
    resultRegions = []
    for region in regions:
        # We have different cases for the number of b-tags regions. We need to check this info.
        is2Tag = '0bT' in region.name
        is1Tag = '1bT' in region.name
        is0Tag = '2bT' in region.name
        # Check that a region is only assigned to one of the three cases
        if (is2Tag + is1Tag + is0Tag) != 1:
            raise ValueError('Your naming scheme does not make sense, check!')
        
        for reco, subDict in nBTagsDictionary.items():
            if reco in region.name:
                # Separate the dictionary for the 2-tag and 0-tag cases
                zeroOrTwoTagDict = {k:v for k,v in subDict.items() if ('x' not in k or 'other' in k)} 
                oneTagDict = {k:v for k,v in subDict.items() if ('x' in k or 'other' in k)}
                
                # We have to match the 2-tags or 0-tag cases with the first seven dict entries
                if is2Tag or is0Tag:
                    for key,values in zeroOrTwoTagDict.items():
                        newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                        resultRegions.append(newRegion)
                # We have to match the 1-tag cases with the last fourteen dict entries
                else:
                    for key,values in oneTagDict.items():
                        # Extract WP from the region name
                        WPstring = region.name.split('_')[-1][-4:]+'_'+reco+'_NOSYS'
                        newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values+WPstring,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                        resultRegions.append(newRegion)

    return resultRegions

def splitByFlavourOfJetsPCBT(regions : ListOfRegions, trueFlavourDictionary : dict):
    resultRegions = []
    for region in regions:
        for reco, subDict in trueFlavourDictionary.items():
            if reco in region.name:
                # Filter dictionary to drop cases where we need to know which jet was tagged. We already know this from combinationsPCBTDictionary
                trueFlavourDict = {k:v for k,v in subDict.items() if ('x' not in k)} 
                
                # We have to match the 2-tags or 0-tag cases with the first seven dict entries
                for key,values in trueFlavourDict.items():
                    newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                    resultRegions.append(newRegion)

    return resultRegions

# This dictionary contains the mapping between the name of the region and the variable used to select if the probe W jet passed or failed the b-tagging WP.
tagDecisionDictionary={}
for reco in recoAlgos:
    tagDecisionDictionary[reco]={}
    for wp in WPs:
        tagDecisionDictionary[reco]['W1pass'+wp] = f'Muon_pass_W1Tag_{wp}_{reco}_NOSYS'
        tagDecisionDictionary[reco]['W1fail'+wp] = f'!Muon_pass_W1Tag_{wp}_{reco}_NOSYS'
        tagDecisionDictionary[reco]['W2pass'+wp] = f'Muon_pass_W2Tag_{wp}_{reco}_NOSYS'
        tagDecisionDictionary[reco]['W2fail'+wp] = f'!Muon_pass_W2Tag_{wp}_{reco}_NOSYS'

# This dictionary contains the mapping between the name of the region and the flavour of the jet.
# Like: {'l' : 'Muon_pass_lFlavour_NOSYS'}
flavourOfProbeJetDictionary = {}
for reco in recoAlgos:
    flavourOfProbeJetDictionary[reco]={}
    flavourOfProbeJetDictionary[reco]['W1l']=f'Muon_pass_jetW1_{reco}_lFlavour_NOSYS'
    flavourOfProbeJetDictionary[reco]['W1c']=f'Muon_pass_jetW1_{reco}_cFlavour_NOSYS'
    flavourOfProbeJetDictionary[reco]['W1b']=f'Muon_pass_jetW1_{reco}_bFlavour_NOSYS'
    flavourOfProbeJetDictionary[reco]['W2l']=f'Muon_pass_jetW2_{reco}_lFlavour_NOSYS'
    flavourOfProbeJetDictionary[reco]['W2c']=f'Muon_pass_jetW2_{reco}_cFlavour_NOSYS'
    flavourOfProbeJetDictionary[reco]['W2b']=f'Muon_pass_jetW2_{reco}_bFlavour_NOSYS'
    #'other':'Muon_pass_otherFlavour_NOSYS'

def splitByTaggingAndFlavour(regions : ListOfRegions, tagDecisionDict : dict, flavourDict : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for reco, subDict in tagDecisionDict.items():
            if reco in region.name:
                for reco2, subDict2 in flavourDict.items():
                    if reco2 == reco:
                        for key,values in subDict.items():
                            for key2,values2 in subDict2.items():
                                # Only match same W jets
                                if ('W1' in values and 'W2' in values2) or ('W2' in values and 'W1' in values2):
                                    continue
                                else :
                                    # key[2:] to remove the 'W1' or 'W2' from the key and avoid redundancy
                                    newRegion = Region(region.name+'_'+key[2:]+'_'+key2,region.selectionString+' && '+values+' && '+values2,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                                    resultRegions.append(newRegion)

    return resultRegions

def splitPassPCBTWP100ByGN2(regions : ListOfRegions, threshold : float):
    resultRegions = []
    w1_tokens = {"W1l", "W1c", "W1b"}
    w2_tokens = {"W2l", "W2c", "W2b"}
    eventLevelSplits = [
        ("WMinGN2_low", f"probe_W_min_GN2_NOSYS < {threshold}"),
        ("WMinGN2_high", f"probe_W_min_GN2_NOSYS >= {threshold}"),
        ("WMaxGN2_low", f"probe_W_max_GN2_NOSYS < {threshold}"),
        ("WMaxGN2_high", f"probe_W_max_GN2_NOSYS >= {threshold}"),
        ("WMeanGN2_low", f"probe_W_mean_GN2_NOSYS < {threshold}"),
        ("WMeanGN2_high", f"probe_W_mean_GN2_NOSYS >= {threshold}"),
    ]
    w1Splits = [
        ("W1GN2_low", f"probe_W1_HyPER_GN2_NOSYS < {threshold}"),
        ("W1GN2_high", f"probe_W1_HyPER_GN2_NOSYS >= {threshold}"),
    ]
    w2Splits = [
        ("W2GN2_low", f"probe_W2_HyPER_GN2_NOSYS < {threshold}"),
        ("W2GN2_high", f"probe_W2_HyPER_GN2_NOSYS >= {threshold}"),
    ]

    for region in regions:
        if "passPCBTWP100" not in region.name:
            continue
        name_parts = region.name.rsplit("_", 1)
        if len(name_parts) != 2:
            continue
        base_name, token = name_parts
        if token not in w1_tokens and token not in w2_tokens:
            continue

        if token in w1_tokens:
            for suffix, cut in w1Splits:
                new_name = f"{base_name}_{suffix}_{token}"
                new_selection = f"{region.selectionString} && {cut}"
                resultRegions.append(Region(
                    new_name,
                    new_selection,
                    histograms2D_anchor=region.histograms2D_anchor,
                    histograms3D_anchor=region.histograms3D_anchor,
                    variables_list=region.variables_list
                ))
        if token in w2_tokens:
            for suffix, cut in w2Splits:
                new_name = f"{base_name}_{suffix}_{token}"
                new_selection = f"{region.selectionString} && {cut}"
                resultRegions.append(Region(
                    new_name,
                    new_selection,
                    histograms2D_anchor=region.histograms2D_anchor,
                    histograms3D_anchor=region.histograms3D_anchor,
                    variables_list=region.variables_list
                ))

        for suffix, cut in eventLevelSplits:
            new_name = f"{base_name}_{suffix}_{token}"
            new_selection = f"{region.selectionString} && {cut}"
            resultRegions.append(Region(
                new_name,
                new_selection,
                histograms2D_anchor=region.histograms2D_anchor,
                histograms3D_anchor=region.histograms3D_anchor,
                variables_list=region.variables_list
            ))

    return resultRegions

if __name__ == '__main__':

    baseRegionList = []
    baseEffRegionList = []

    for reco in recoAlgos:
        # Create the base region
        baseSelectionName = f'Muon_basic_final_{reco}_B'
        baseSelection = f'Muon_pass_basic_NOSYS && Muon_pass_transverseMass_NOSYS && Common_pass_met_NOSYS && Muon_pass_pt_NOSYS && Muon_pass_bleptag85_{reco}_NOSYS && Muon_pass_bhadtag77_{reco}_NOSYS'
        if reco == 'HyPER':
            baseSelection += ' && Common_pass_hyper_NOSYS'
        TwoDHistogramAnchor = f'*Muon_basic_final_{reco}_B_histograms_2d'
        ThreeDHistogramAnchor = ''
        OneDHistogramAnchor = [f'*fit_variables_LC_{reco}']

        baseRegion = Region(baseSelectionName,baseSelection,histograms2D_anchor=TwoDHistogramAnchor,histograms3D_anchor=ThreeDHistogramAnchor,variables_list=OneDHistogramAnchor)
        # Create a list with the base region, since this is expected by the next function.
        baseRegionList.append(baseRegion)

        # Create efficiency regions
        baseEffRegion = Region(baseSelectionName,baseSelection,variables_list=[f'*eff_variablesLC_{reco}'])
        # Create a list with the base region, this is expected by the next function.
        baseEffRegionList.append(baseEffRegion)

    # Initial inclusive W-flavour regions before n-tag/PCBT splitting.
# These are useful as no-PCBT baseline ll/lc/cl/... regions.
    baseRegionsByFlavour = splitByFlavourOfJetsPCBT(
        baseRegionList,
        flavourOfLightJetsDictionary
    )
    # Inclusive calibration
    # Split the base region by the number of b-tags
    outputRegionsByNtags = splitByNumberOfBTags(baseRegionList,numberOfBTagsDictionary)
    # Split the regions by the flavour of the jets.
    outputRegions = splitByFlavourOfJets(outputRegionsByNtags,flavourOfLightJetsDictionary)

    # PCBT calibration
    # Split the base region by the PCBT combinations
    outputRegionsByPCBTCombinations = splitByPCBTCombinations(baseRegionList,combinationsPCBTDictionary)
    # Split the regions by the flavour of the jets.
    outputRegionsPCBT = splitByFlavourOfJetsPCBT(outputRegionsByPCBTCombinations,flavourOfLightJetsDictionary)

    # Split the efficiency regions
    outputEffRegions = []
    if ENABLE_MUON_EFF_REGIONS:
        outputEffRegions = splitByTaggingAndFlavour(
            baseEffRegionList,
            tagDecisionDictionary,
            flavourOfProbeJetDictionary
        )
    # Append the efficiency regions to the output regions
    # Append the efficiency regions to the output regions
    outputRegions = (
        outputEffRegions
        + outputRegionsByNtags
        + outputRegionsByPCBTCombinations
        + outputRegions
        + outputRegionsPCBT
        + baseRegionsByFlavour
    )
    # Add passPCBTWP100 GN2 split regions for W1/W2 pass selections
    if ENABLE_MUON_GN2_SPLITS:
        outputRegions += splitPassPCBTWP100ByGN2(outputEffRegions, MUON_GN2_SPLIT_THRESHOLD)

    # Open a file in write mode
    with open('LightCharmEnhancedRegions.yml', 'w') as file:
        for region in outputRegions:
            yaml.dump([region.toDict()], file,Dumper=MyDumper, sort_keys=False,default_style=None, default_flow_style=False)

    # Open the file and remove all single quotes from output and write the output to the same file
    with open('LightCharmEnhancedRegions.yml', 'r') as file:
        data = file.read()
        data = data.replace("'", "")
    with open('LightCharmEnhancedRegions.yml', 'w') as file:
        file.write(data)
