# Description: This script creates a YML file with the light/charm-enhanced regions for the analysis
import yaml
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
WPs = ['WP65','WP70','WP77','WP85','WP90']+['PCBTWP65','PCBTWP70','PCBTWP77','PCBTWP85','PCBTWP90','PCBTWP100']
numberOfBTagsDictionary={} # For inclusive calibration
for wp in WPs:
    if 'PCBT' not in wp:
        numberOfBTagsDictionary['2bT'+wp] = 'Muon_pass_2bT_'+wp+'_NOSYS'
        numberOfBTagsDictionary['1bT'+wp] = 'Muon_pass_1bT_'+wp+'_NOSYS'
        numberOfBTagsDictionary['0bT'+wp] = 'Muon_pass_0bT_'+wp+'_NOSYS'
combinationsPCBTDictionary={} # For PCBT calibration
for wp1 in WPs:
    if 'PCBT' in wp1:
        for wp2 in WPs:
            if 'PCBT' in wp2:
                key = wp1+'_'+wp2
                combinationsPCBTDictionary[key] = 'Muon_pass_W1Tag_'+wp1+'_NOSYS && Muon_pass_W2Tag_'+wp2+'_NOSYS'



# This dictionary contains the mapping between the name of the region and the flavour of the light jets.
# Like: {'ll' : 'Muon_pass_llFlavour_NOSYS'}
flavourOfLightJetsDictionary = {
    'll' :'Muon_pass_llFlavour_NOSYS',
    'lc' :'Muon_pass_lcFlavour_NOSYS',
    'cl' :'Muon_pass_clFlavour_NOSYS',
    'lb' :'Muon_pass_lbFlavour_NOSYS',
    'bl' :'Muon_pass_blFlavour_NOSYS',
    'cb' :'Muon_pass_cbFlavour_NOSYS',
    'bc' :'Muon_pass_bcFlavour_NOSYS',
    'cc' :'Muon_pass_ccFlavour_NOSYS',
    'bb' :'Muon_pass_bbFlavour_NOSYS',
    'lxl':'Muon_pass_llFlavour_NOSYS && Muon_pass_W1Tag_',
    'llx':'Muon_pass_llFlavour_NOSYS && Muon_pass_W2Tag_',
    'lxc':'Muon_pass_lcFlavour_NOSYS && Muon_pass_W1Tag_',
    'lcx':'Muon_pass_lcFlavour_NOSYS && Muon_pass_W2Tag_',
    'cxl':'Muon_pass_clFlavour_NOSYS && Muon_pass_W1Tag_',
    'clx':'Muon_pass_clFlavour_NOSYS && Muon_pass_W2Tag_',
    'lxb':'Muon_pass_lbFlavour_NOSYS && Muon_pass_W1Tag_',
    'lbx':'Muon_pass_lbFlavour_NOSYS && Muon_pass_W2Tag_',
    'bxl':'Muon_pass_blFlavour_NOSYS && Muon_pass_W1Tag_',
    'blx':'Muon_pass_blFlavour_NOSYS && Muon_pass_W2Tag_',
    'cxb':'Muon_pass_cbFlavour_NOSYS && Muon_pass_W1Tag_',
    'cbx':'Muon_pass_cbFlavour_NOSYS && Muon_pass_W2Tag_',
    'bxc':'Muon_pass_bcFlavour_NOSYS && Muon_pass_W1Tag_',
    'bcx':'Muon_pass_bcFlavour_NOSYS && Muon_pass_W2Tag_',
    'cxc':'Muon_pass_ccFlavour_NOSYS && Muon_pass_W1Tag_',
    'ccx':'Muon_pass_ccFlavour_NOSYS && Muon_pass_W2Tag_',
    'bxb':'Muon_pass_bbFlavour_NOSYS && Muon_pass_W1Tag_',
    'bbx':'Muon_pass_bbFlavour_NOSYS && Muon_pass_W2Tag_',
    #'other':'Muon_pass_otherFlavour_NOSYS'
}

# Define a type for a list of regions
ListOfRegions = list[Region]

def splitByNumberOfBTags(regions : ListOfRegions, nBTagsDictionary : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for key,values in nBTagsDictionary.items():
            newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
            resultRegions.append(newRegion)

    return resultRegions

def splitByPCBTCombinations(regions : ListOfRegions, combinationPCBTDictionary : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for key,values in combinationPCBTDictionary.items():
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
        
        # Separate the dictionary for the 2-tag and 0-tag cases
        zeroOrTwoTagDict = {k:v for k,v in nBTagsDictionary.items() if ('x' not in k or 'other' in k)} 
        oneTagDict = {k:v for k,v in nBTagsDictionary.items() if ('x' in k or 'other' in k)}
        
        # We have to match the 2-tags or 0-tag cases with the first seven dict entries
        if is2Tag or is0Tag:
            for key,values in zeroOrTwoTagDict.items():
                newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                resultRegions.append(newRegion)
        # We have to match the 1-tag cases with the last fourteen dict entries
        else:
            for key,values in oneTagDict.items():
                # Extract WP from the region name
                WPstring = region.name.split('_')[-1][-4:]+'_NOSYS'
                newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values+WPstring,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                resultRegions.append(newRegion)

    return resultRegions

def splitByFlavourOfJetsPCBT(regions : ListOfRegions, trueFlavourDictionary : dict):
    resultRegions = []
    for region in regions:
        # Filter dictionary to drop cases where we need to know which jet was tagged. We already know this from combinationsPCBTDictionary
        trueFlavourDict = {k:v for k,v in trueFlavourDictionary.items() if ('x' not in k)} 
        
        # We have to match the 2-tags or 0-tag cases with the first seven dict entries
        for key,values in trueFlavourDict.items():
            newRegion = Region(region.name+'_'+key,region.selectionString+' && '+values,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
            resultRegions.append(newRegion)

    return resultRegions

# This dictionary contains the mapping between the name of the region and the variable used to select if the probe W jet passed or failed the b-tagging WP.
tagDecisionDictionary={}
for wp in WPs:
    tagDecisionDictionary['W1pass'+wp] = 'Muon_pass_W1Tag_'+ wp +'_NOSYS'
    tagDecisionDictionary['W1fail'+wp] = '!Muon_pass_W1Tag_'+ wp +'_NOSYS'
    tagDecisionDictionary['W2pass'+wp] = 'Muon_pass_W2Tag_'+ wp +'_NOSYS'
    tagDecisionDictionary['W2fail'+wp] = '!Muon_pass_W2Tag_'+ wp +'_NOSYS'

# This dictionary contains the mapping between the name of the region and the flavour of the jet.
# Like: {'l' : 'Muon_pass_lFlavour_NOSYS'}
flavourOfProbeJetDictionary = {
    'W1l' :'Muon_pass_jetW1_lFlavour_NOSYS',
    'W1c' :'Muon_pass_jetW1_cFlavour_NOSYS',
    'W1b' :'Muon_pass_jetW1_bFlavour_NOSYS',
    'W2l' :'Muon_pass_jetW2_lFlavour_NOSYS',
    'W2c' :'Muon_pass_jetW2_cFlavour_NOSYS',
    'W2b' :'Muon_pass_jetW2_bFlavour_NOSYS',
    #'other':'Muon_pass_otherFlavour_NOSYS'
}

def splitByTaggingAndFlavour(regions : ListOfRegions, tagDecisionDict : dict, flavourDict : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for key,values in tagDecisionDict.items():
            for key2,values2 in flavourDict.items():
                # Only match same W jets
                if ('W1' in values and 'W2' in values2) or ('W2' in values and 'W1' in values2):
                    continue
                else :
                    # key[2:] to remove the 'W1' or 'W2' from the key and avoid redundancy
                    newRegion = Region(region.name+'_'+key[2:]+'_'+key2,region.selectionString+' && '+values+' && '+values2,histograms2D_anchor=region.histograms2D_anchor, histograms3D_anchor=region.histograms3D_anchor, variables_list=region.variables_list)
                    resultRegions.append(newRegion)

    return resultRegions

if __name__ == '__main__':
    # Create the base region
    baseSelectionName = 'Muon_basic_final_B'
    baseSelection = 'Muon_pass_basic_NOSYS && Muon_pass_transverseMass_NOSYS && Common_pass_met_NOSYS && Muon_pass_pt_NOSYS && Common_pass_klf_NOSYS && Muon_pass_bleptag85_NOSYS && Muon_pass_bhadtag77_NOSYS'
    TwoDHistogramAnchor = '*2d_variables'
    ThreeDHistogramAnchor = '*3d_variables'
    OneDHistogramAnchor = ['*fit_variablesLC']

    baseRegion = Region(baseSelectionName,baseSelection,histograms2D_anchor=TwoDHistogramAnchor,histograms3D_anchor=ThreeDHistogramAnchor,variables_list=['*fit_variablesLC'])
    # Create a list with the base region, since this is expected by the next function.
    baseRegionList = [baseRegion]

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

    # Create efficiency regions
    baseEffRegion = Region(baseSelectionName,baseSelection,variables_list=['*eff_variablesLC'])
    # Create a list with the base region, this is expected by the next function.
    baseEffRegionList = [baseEffRegion]
    # Split the efficiency regions
    outputEffRegions = splitByTaggingAndFlavour(baseEffRegionList,tagDecisionDictionary,flavourOfProbeJetDictionary)

    # Append the efficiency regions to the output regions
    outputRegions = outputEffRegions + outputRegionsByNtags + outputRegionsByPCBTCombinations + outputRegions + outputRegionsPCBT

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
