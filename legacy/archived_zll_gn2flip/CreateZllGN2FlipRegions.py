# Description: This script creates a YML file with the light/charm-enhanced regions for the analysis

import yaml

# To increase indentation of lists in the YML file
class MyDumper(yaml.Dumper):
    def increase_indent(self, flow=False, indentless=False):
        return super(MyDumper, self).increase_indent(flow, False)

# Define a region object (supports 2D and 3D histograms)
class Region:
    def __init__(self, name, selectionString, variables_list=[], TwoDHistogramAnchor=None, ThreeDHistogramAnchor=None):
        self.name = name
        self.selectionString = selectionString
        self.variables_list = variables_list
        self.TwoDHistogramAnchor = TwoDHistogramAnchor
        self.ThreeDHistogramAnchor = ThreeDHistogramAnchor # default to None, can be set to a different value if 3D histograms are needed
    def toDict(self):
        outputDic = {
            'name': self.name,
            'selection': self.selectionString,
            'variables': self.variables_list,
            'histograms_2d': self.TwoDHistogramAnchor
        }
        if self.ThreeDHistogramAnchor is not None:
            outputDic['histograms_3d'] = self.ThreeDHistogramAnchor
        return outputDic


# This dictionary contains the mapping between the name of the region and the variable used to indicate the number of b-tags.
WPs = ['PCBTWP65', 'PCBTWP70', 'PCBTWP77', 'PCBTWP85', 'PCBTWP90', 'PCBTWP100']

def splitByPCBT(regions):
    resultRegions = []

    for region in regions:
        for wp in WPs:
            # pass
            resultRegions.append(
                Region(
                    name=f'{region.name}_pass{wp}',
                    selectionString=(
                        region.selectionString
                        + f' && Zll_jet1_pass_GN2Flip_{wp}_NOSYS'
                    ),
                    variables_list=region.variables_list,
                    TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                    ThreeDHistogramAnchor=region.ThreeDHistogramAnchor
                )
            )

            # fail
            resultRegions.append(
                Region(
                    name=f'{region.name}_fail{wp}',
                    selectionString=(
                        region.selectionString
                        + f' && !Zll_jet1_pass_GN2Flip_{wp}_NOSYS'
                    ),
                    variables_list=region.variables_list,
                    TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                    ThreeDHistogramAnchor=region.ThreeDHistogramAnchor
                )
            )

    return resultRegions
# flavourOfJetDictionary = {}

# flavourOfJetDictionary['l'] = f'Zll_pass_jet1_lFlavour_NOSYS'
# flavourOfJetDictionary['c'] = f'Zll_pass_jet1_cFlavour_NOSYS'
# flavourOfJetDictionary['b'] = f'Zll_pass_jet1_bFlavour_NOSYS'
# Truth-flavour selections for jet 1
flavourCuts = {
    'b': 'Zll_pass_jet1_bFlavour_NOSYS',
    'c': 'Zll_pass_jet1_cFlavour_NOSYS',
    'l': 'Zll_pass_jet1_lFlavour_NOSYS',
}


def splitByFlavour(regions, flavourCuts):
    resultRegions = []

    for region in regions:
        for flav, cut in flavourCuts.items():
            resultRegions.append(
                Region(
                    name=f'{region.name}_{flav}',
                    selectionString=(
                        region.selectionString
                        + f' && {cut}'
                    ),
                    variables_list=region.variables_list,
                    TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                    ThreeDHistogramAnchor=region.ThreeDHistogramAnchor
                )
            )

    return resultRegions


channelCuts = {
    'ee':   'pass_OSee_NOSYS && nElectrons_tight_NOSYS == 2 && nMuons_tight_NOSYS == 0',
    'mumu': 'pass_OSmumu_NOSYS && nMuons_tight_NOSYS == 2 && nElectrons_tight_NOSYS == 0',
}


def splitByChannel(regions, channelCuts):
    resultRegions = []

    for region in regions:
        for channel, cut in channelCuts.items():
            resultRegions.append(
                Region(
                    name=f'{region.name}_{channel}',
                    selectionString=(
                        region.selectionString
                        + f' && {cut}'
                    ),
                    variables_list=region.variables_list,
                    TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                    ThreeDHistogramAnchor=region.ThreeDHistogramAnchor
                )
            )

    return resultRegions

if __name__ == '__main__':

    baseRegionList = []
    


    baseSelectionName = 'Zll_basic_final'
    baseSelection = (
        #'Zll_pass_basic_NOSYS && '
        # 'Common_pass_met_NOSYS && '
        # 'pass_OSll_NOSYS && '
        '(pass_ee_NOSYS ==1 || pass_mumu_NOSYS ==1) && (LeadingJet_index_NOSYS !=-1) && (ZPt_NOSYS>50)'
        # 'SingleLepton_pass_triggers_NOSYS && '
        # 'globalTriggerMatch_NOSYS && '
        # 'Zll_pass_dilepton_mass_NOSYS && '
       # 'Zll_pass_Zpt_NOSYS '
        # 'nJets_good_NOSYS >= 1 '
    )

    # Base region: TRExFitter-facing (NO 3D histograms)
    baseRegion = Region(
        baseSelectionName,
        baseSelection,
        variables_list=['*fit_variables_Zll'],
        TwoDHistogramAnchor = f'*fit_2d_variables',
        ThreeDHistogramAnchor = None #f'*fit_3d_variables'
    )
    
    baseRegionList.append(baseRegion)
    # Inclusive regions
    FlavourBaseRegions = splitByFlavour(baseRegionList, flavourCuts)
    PCBTregions = splitByPCBT(baseRegionList)
    FlavourPCBTregions = splitByFlavour(PCBTregions, flavourCuts)

    # Channel-split regions (ee/mumu)
    ChannelBaseRegions = splitByChannel(baseRegionList, channelCuts)
    ChannelFlavourBaseRegions = splitByFlavour(ChannelBaseRegions, flavourCuts)
    ChannelPCBTregions = splitByPCBT(ChannelBaseRegions)
    ChannelFlavourPCBTregions = splitByFlavour(ChannelPCBTregions, flavourCuts)

    # Combine into ONE flat list
    outputRegions = (
        PCBTregions
        + FlavourPCBTregions
        + FlavourBaseRegions
        # + ChannelBaseRegions
        # + ChannelPCBTregions
        # + ChannelFlavourPCBTregions
        # + ChannelFlavourBaseRegions
    )
    #outputRegions = splitByPCBT(baseRegionList)

    with open('ZllGN2Flip.yml', 'w') as file:
        for region in outputRegions:
            yaml.dump(
                [region.toDict()],
                file,
                Dumper=MyDumper,
                sort_keys=False,
                default_flow_style=False
            )

    # remove single quotes
    with open('ZllGN2Flip.yml', 'r') as file:
        data = file.read().replace("'", "")
 
    with open('ZllGN2Flip.yml', 'w') as file:
        file.write(data)
