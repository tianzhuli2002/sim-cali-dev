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

MLB_SPLIT_THRESHOLD = 100.0
HYPER_SCORE_SPLIT_THRESHOLD = 0.5
HYPER_MULT3_SCORE = "hyper_TtbarLJets_mult3_Score_NOSYS"
MLB_4BIN_EDGES = (0.0, 60.0, 100.0, 150.0)
HYPER_SCORE_4BIN_EDGES = (0.0, 0.25, 0.5, 0.75, 1.0)

def splitByTaggingDecision(regions : ListOfRegions, tagDecisionDict : dict):
    resultRegions = []
    for region in regions: # Append to the name of the regions and the selection criteria defining each region
        for reco, subDict in tagDecisionDict.items():
            if reco in region.name: 
                for key, value in subDict.items():
                    newRegion = Region(region.name+'_'+key,region.selectionString+' && '+value,histograms2D_anchor=region.histograms2D_anchor,histogramsND_anchor=region.histogramsND_anchor,variables_list=region.variables_list)
                    resultRegions.append(newRegion)

    return resultRegions

def splitByFlavour(regions : ListOfRegions, flavourDict : dict):
    resultRegions = []
    for region in regions:
        for reco, subDict in flavourDict.items():
            if reco in region.name: 
                for key, value in subDict.items():
                    newRegion = Region(region.name+'_'+key,region.selectionString+' && '+value,histograms2D_anchor=region.histograms2D_anchor,histogramsND_anchor=region.histogramsND_anchor,variables_list=region.variables_list)
                    resultRegions.append(newRegion)

    return resultRegions

def splitPassPCBTWP100ByProbeVariables(regions: ListOfRegions,
                                       m_lb_threshold: float,
                                       hyper_score_threshold: float):
    resultRegions = []

    splitDefs = [
        ("mLB_low", f"jet_bLep_HyPER_m_lb_NOSYS < {m_lb_threshold}"),
        ("mLB_high", f"jet_bLep_HyPER_m_lb_NOSYS >= {m_lb_threshold}"),
        ("HyPERScore_low", f"{HYPER_MULT3_SCORE} < {hyper_score_threshold}"),
        ("HyPERScore_high", f"{HYPER_MULT3_SCORE} >= {hyper_score_threshold}"),
        ("mLB_0_60", f"jet_bLep_HyPER_m_lb_NOSYS < {MLB_4BIN_EDGES[1]}"),
        ("mLB_60_100", f"jet_bLep_HyPER_m_lb_NOSYS >= {MLB_4BIN_EDGES[1]} && jet_bLep_HyPER_m_lb_NOSYS < {MLB_4BIN_EDGES[2]}"),
        ("mLB_100_150", f"jet_bLep_HyPER_m_lb_NOSYS >= {MLB_4BIN_EDGES[2]} && jet_bLep_HyPER_m_lb_NOSYS < {MLB_4BIN_EDGES[3]}"),
        ("mLB_150_inf", f"jet_bLep_HyPER_m_lb_NOSYS >= {MLB_4BIN_EDGES[3]}"),
        ("mult3Score_0_025", f"{HYPER_MULT3_SCORE} < {HYPER_SCORE_4BIN_EDGES[1]}"),
        ("mult3Score_025_05", f"{HYPER_MULT3_SCORE} >= {HYPER_SCORE_4BIN_EDGES[1]} && {HYPER_MULT3_SCORE} < {HYPER_SCORE_4BIN_EDGES[2]}"),
        ("mult3Score_05_075", f"{HYPER_MULT3_SCORE} >= {HYPER_SCORE_4BIN_EDGES[2]} && {HYPER_MULT3_SCORE} < {HYPER_SCORE_4BIN_EDGES[3]}"),
        ("mult3Score_075_1", f"{HYPER_MULT3_SCORE} >= {HYPER_SCORE_4BIN_EDGES[3]}"),
    ]

    seen = set()

    for region in regions:
        if "passPCBTWP100" not in region.name:
            continue

        name_parts = region.name.rsplit("_", 1)
        has_flavour_suffix = len(name_parts) == 2 and name_parts[1] in {"l", "c", "b"}

        if has_flavour_suffix:
            base_name, flavour = name_parts
        else:
            base_name = region.name
            flavour = None

        for suffix, cut in splitDefs:
            if flavour is None:
                new_name = f"{base_name}_{suffix}"
            else:
                new_name = f"{base_name}_{suffix}_{flavour}"

            if new_name in seen:
                continue
            seen.add(new_name)

            resultRegions.append(
                Region(
                    new_name,
                    f"{region.selectionString} && {cut}",
                    histograms2D_anchor=region.histograms2D_anchor,
                    histogramsND_anchor=region.histogramsND_anchor,
                    variables_list=region.variables_list,
                )
            )

    return resultRegions

if __name__ == '__main__':

    baseRegionList = []

    for reco in recoAlgos:
        # Create the base region
        baseSelectionName = f'Electron_basic_final_{reco}_B'
        baseSelection = f'Electron_pass_basic_NOSYS && Electron_pass_transverseMass_NOSYS && Common_pass_met_NOSYS && Electron_pass_pt_NOSYS && Electron_pass_bhadtag_{reco}_NOSYS'
        if reco == 'HyPER':
            baseSelection += ' && Common_pass_hyper_NOSYS'
        TwoDHistogramAnchor = f'*Electron_basic_final_{reco}_B_histograms_2d'
        OneDHistogramAnchor = [f'*fit_variables_B_{reco}']

        ndHistogramAnchor = (
            '*Electron_basic_final_HyPER_B_w_antitag_histograms_nd'
            if reco == 'HyPER' else ''
        )
        baseRegion = Region(
            baseSelectionName,
            baseSelection,
            histograms2D_anchor=TwoDHistogramAnchor,
            histogramsND_anchor=ndHistogramAnchor,
            variables_list=OneDHistogramAnchor,
        )
        # Create a list with the base region, this is expected by the next function.
        baseRegionList.append(baseRegion)

    # Initial inclusive flavour regions before pass/fail PCBT splitting.
# These are useful as no-passPCBT baseline b/c/l regions.
    baseRegionsByFlavour = splitByFlavour(baseRegionList, flavourOfProbeJetDictionary)

    # Split the base region by fail and pass.
    outputRegionsByFailPass = splitByTaggingDecision(baseRegionList, tagDecisionDictionary)

    # Split the pass/fail regions by probe flavour.
    outputRegionsByFailPassAndFlavour = splitByFlavour(
        outputRegionsByFailPass,
        flavourOfProbeJetDictionary
    )

    # Initial inclusive flavour regions before pass/fail PCBT splitting.
    baseRegionsByFlavour = splitByFlavour(
        baseRegionList,
        flavourOfProbeJetDictionary
    )

    # Keep:
    # - pass/fail efficiency regions
    # - pass/fail flavour regions
    # - inclusive no-passPCBT flavour regions
    outputRegions = (
        outputRegionsByFailPass
        + outputRegionsByFailPassAndFlavour
        + baseRegionsByFlavour
    )

    # Add passPCBTWP100 split regions for probe m_lb and HyPER score.
    outputRegions += splitPassPCBTWP100ByProbeVariables(
        outputRegions,
        MLB_SPLIT_THRESHOLD,
        HYPER_SCORE_SPLIT_THRESHOLD,
    )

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
