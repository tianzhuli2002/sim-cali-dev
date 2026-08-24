# Description: This script creates a YML file with the light/charm-enhanced Zll regions for the analysis

from pathlib import Path

import yaml


# To increase indentation of lists in the YML file
class MyDumper(yaml.Dumper):
    def increase_indent(self, flow=False, indentless=False):
        return super(MyDumper, self).increase_indent(flow, False)


# Define a region object supporting 2D and 3D histograms
class Region:
    def __init__(
        self,
        name,
        selectionString,
        variables_list=None,
        TwoDHistogramAnchor=None,
        ThreeDHistogramAnchor=None,
    ):
        self.name = name
        self.selectionString = selectionString
        self.variables_list = variables_list or []
        self.TwoDHistogramAnchor = TwoDHistogramAnchor
        self.ThreeDHistogramAnchor = ThreeDHistogramAnchor

    def toDict(self):
        outputDic = {
            'name': self.name,
            'selection': self.selectionString,
            'variables': self.variables_list,
            'histograms_2d': self.TwoDHistogramAnchor,
        }

        if self.ThreeDHistogramAnchor is not None:
            outputDic['histograms_3d'] = self.ThreeDHistogramAnchor

        return outputDic


# -------------------------------------------------------------------------
# PCBT working points
# -------------------------------------------------------------------------

WPs = [
    'PCBTWP65',
    'PCBTWP70',
    'PCBTWP77',
    'PCBTWP85',
    'PCBTWP90',
    'PCBTWP100',
]


# -------------------------------------------------------------------------
# Zll split switches
#
# Set these directly here. No external config is used.
# -------------------------------------------------------------------------

DO_ZLL_65WP_GN2_SPLIT = True
DO_ZLL_100WP_MZJ_SPLIT = True

ZLL_GN2_SPLIT_WP = 'PCBTWP65'
ZLL_MZJ_SPLIT_WP = 'PCBTWP100'

ZLL_MZJ_VARIABLE = 'mZjet1_NOSYS'

ZLL_GN2_THRESHOLD = 3.5
ZLL_GN2_THRESHOLD_TOKEN = f"{ZLL_GN2_THRESHOLD:g}".replace("-", "m").replace(".", "p")

TAGGERS = {
    'GN2v01': {
        'pcbt_prefix': 'Zll_jet1_pass',
        'gn2_variable': 'jet1_GN2v01_b_discriminant_NOSYS',
    },
    'GN2Flip': {
        'pcbt_prefix': 'Zll_jet1_pass_GN2Flip',
        'gn2_variable': 'jet1_GN2Flip_b_discriminant_NOSYS',
    },
}

# mZjet1_NOSYS is in GeV.
# Exactly five edges are required, giving four regions.
ZLL_MZJ_BINS_GEV = (0.0, 150.0, 250.0, 400.0, 1000.0)


# -------------------------------------------------------------------------
# Split helper functions
# -------------------------------------------------------------------------

def _validate_mzj_bins(bins):
    if len(bins) != 5:
        raise ValueError(
            'ZLL_MZJ_BINS_GEV must contain five bin edges for exactly four mZjet regions'
        )

    edges = tuple(float(edge) for edge in bins)

    if any(hi <= lo for lo, hi in zip(edges, edges[1:])):
        raise ValueError('ZLL_MZJ_BINS_GEV must be strictly increasing')

    return edges


def zll_gn2_split_definitions(tagger, threshold):
    variable = TAGGERS[tagger]['gn2_variable']
    return (
        (
            f'GN2lt{ZLL_GN2_THRESHOLD_TOKEN}',
            f'{variable} < {threshold}',
        ),
        (
            f'GN2ge{ZLL_GN2_THRESHOLD_TOKEN}',
            f'{variable} >= {threshold}',
        ),
    )


def zll_mzj_split_definitions(bin_edges):
    edges = _validate_mzj_bins(bin_edges)

    return (
        (
            f'MZJ_{int(edges[0])}_{int(edges[1])}',
            f'{ZLL_MZJ_VARIABLE} < {edges[1]}',
        ),
        (
            f'MZJ_{int(edges[1])}_{int(edges[2])}',
            f'{ZLL_MZJ_VARIABLE} >= {edges[1]} && {ZLL_MZJ_VARIABLE} < {edges[2]}',
        ),
        (
            f'MZJ_{int(edges[2])}_{int(edges[3])}',
            f'{ZLL_MZJ_VARIABLE} >= {edges[2]} && {ZLL_MZJ_VARIABLE} < {edges[3]}',
        ),
        (
            f'MZJ_{int(edges[3])}_inf',
            f'{ZLL_MZJ_VARIABLE} >= {edges[3]}',
        ),
    )


def splitByPCBT(regions):
    resultRegions = []

    for region in regions:
        for tagger, tagger_config in TAGGERS.items():
            tagger_region_base = f'{region.name}_{tagger}'
            pcbt_prefix = tagger_config['pcbt_prefix']

            for wp in WPs:
                pass_region_name = f'{tagger_region_base}_pass{wp}'
                pass_selection = (
                    region.selectionString
                    + f' && {pcbt_prefix}_{wp}_NOSYS'
                )

                fail_region_name = f'{tagger_region_base}_fail{wp}'
                fail_selection = (
                    region.selectionString
                    + f' && !{pcbt_prefix}_{wp}_NOSYS'
                )

                # Always keep ordinary parent pass region.
                resultRegions.append(
                    Region(
                        name=pass_region_name,
                        selectionString=pass_selection,
                        variables_list=region.variables_list,
                        TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                        ThreeDHistogramAnchor=region.ThreeDHistogramAnchor,
                    )
                )

                # Always keep ordinary fail region.
                resultRegions.append(
                    Region(
                        name=fail_region_name,
                        selectionString=fail_selection,
                        variables_list=region.variables_list,
                        TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                        ThreeDHistogramAnchor=region.ThreeDHistogramAnchor,
                    )
                )

                # Additionally add PCBT65 GN2 split pass regions.
                if wp == ZLL_GN2_SPLIT_WP and DO_ZLL_65WP_GN2_SPLIT:
                    for suffix, cut in zll_gn2_split_definitions(tagger, ZLL_GN2_THRESHOLD):
                        resultRegions.append(
                            Region(
                                name=f'{pass_region_name}_{suffix}',
                                selectionString=f'{pass_selection} && {cut}',
                                variables_list=region.variables_list,
                                TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                                ThreeDHistogramAnchor=region.ThreeDHistogramAnchor,
                            )
                        )

                # Additionally add PCBT100 mZjet split pass regions.
                if wp == ZLL_MZJ_SPLIT_WP and DO_ZLL_100WP_MZJ_SPLIT:
                    for suffix, cut in zll_mzj_split_definitions(ZLL_MZJ_BINS_GEV):
                        resultRegions.append(
                            Region(
                                name=f'{pass_region_name}_{suffix}',
                                selectionString=f'{pass_selection} && {cut}',
                                variables_list=region.variables_list,
                                TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                                ThreeDHistogramAnchor=region.ThreeDHistogramAnchor,
                            )
                        )

    return resultRegions


# -------------------------------------------------------------------------
# Truth-flavour selections for jet 1
# -------------------------------------------------------------------------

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
                    selectionString=f'{region.selectionString} && {cut}',
                    variables_list=region.variables_list,
                    TwoDHistogramAnchor=region.TwoDHistogramAnchor,
                    ThreeDHistogramAnchor=region.ThreeDHistogramAnchor,
                )
            )

    return resultRegions


# -------------------------------------------------------------------------
# Build Zll region list
# -------------------------------------------------------------------------

def build_zll_regions():
    baseRegionList = []

    baseSelectionName = 'Zll_basic_final'
    baseSelection = (
        # 'Zll_pass_basic_NOSYS && '
        # # 'Common_pass_met_NOSYS && '
        # 'Zll_pass_dilepton_mass_NOSYS && '
        # 'Zll_pass_Zpt_NOSYS && '
        # 'nJets_good_NOSYS >= 1 '
        '(pass_ee_NOSYS ==1 || pass_mumu_NOSYS ==1) && (LeadingJet_index_NOSYS !=-1) && (ZPt_NOSYS>50)'
    )

    baseRegion = Region(
        baseSelectionName,
        baseSelection,
        variables_list=['*fit_variables_Zll'],
        TwoDHistogramAnchor='*fit_2d_variables',
        ThreeDHistogramAnchor='*fit_3d_variables',
    )

    baseRegionList.append(baseRegion)

    # Inclusive no-passPCBT flavour regions.
    FlavourBaseRegions = splitByFlavour(baseRegionList, flavourCuts)

    # Pass/fail PCBT regions.
    # The configured PCBT65 and PCBT100 pass regions are split here.
    PCBTregions = splitByPCBT(baseRegionList)

    # Flavour split after PCBT splitting, so GN2/mZjet split regions also get b/c/l children.
    FlavourPCBTregions = splitByFlavour(PCBTregions, flavourCuts)

    # Combine into one flat region list.
    outputRegions = (
        PCBTregions
        + FlavourPCBTregions
        + FlavourBaseRegions
    )

    return outputRegions


# -------------------------------------------------------------------------
# Write output YAML
# -------------------------------------------------------------------------

if __name__ == '__main__':

    outputRegions = build_zll_regions()

    output_path = Path('ZllRegions.yml')

    with output_path.open('w') as file:
        for region in outputRegions:
            yaml.dump(
                [region.toDict()],
                file,
                Dumper=MyDumper,
                sort_keys=False,
                default_flow_style=False,
            )

    # Remove single quotes from output.
    with output_path.open('r') as file:
        data = file.read().replace("'", "")

    with output_path.open('w') as file:
        file.write(data)
