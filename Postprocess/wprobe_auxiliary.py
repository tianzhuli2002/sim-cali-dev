"""Exact W auxiliary projections, retaining ordered fit coordinates and flows."""
from projection_core import (_read_parent, _range, _value, _reset, _snapshot,
                             _assert_equal, _write_histogram, validate_saved_projection)
from ttbar_projection import PCBT_RANK, W_FLAVOURS, _ttbar_pt_cells

BASE_AXES = ('average_SV_mass_Wjets_HyPER', 'jet_W1_HyPER_pt', 'jet_W2_HyPER_pt',
             'jet_W1_HyPER_PCBT_rank', 'jet_W2_HyPER_PCBT_rank')
TRUTH_AXES = ('jet_W_HyPER_ordered_fit_flavour', 'wprobe_W_daughter_match_count')
AUXILIARY_AXES = {
    'Reconstruction': ('W_HyPER_mjj', 'hyper_mult3'),
    'SVPair': ('jet_W1_HyPER_SV_mass', 'jet_W2_HyPER_SV_mass'),
}


def family_axes(family, is_data):
    return BASE_AXES + (() if is_data else (TRUTH_AXES if family == 'Reconstruction' else TRUTH_AXES[:1])) + AUXILIARY_AXES[family]



def project_w_auxiliary(source, output, is_data, families, edges, *, write=False):
    """All children inherit flavour/pT/PCBT identity; this adds no fit freedom.

    Auxiliary axes are integrated with their flows, including invalid states.
    Individual SV spectra retain -1000 MeV as a physical no-SV category.
    Each auxiliary parent's average-SV marginal must equal the original core.
    """
    if len(set(families)) != len(families) or set(families) - AUXILIARY_AXES.keys():
        raise ValueError(f'Unknown/duplicate W auxiliary families: {families}')
    core_region = 'MuonCalibrationParent' if is_data else 'MuonCalibrationTruthParent'
    core = _read_parent(source, core_region, BASE_AXES + (() if is_data else TRUTH_AXES[:1]))
    checks, objects = 0, 0
    try:
        for family in families:
            region = 'MuonCalibration'+family+('Parent' if is_data else 'TruthParent')
            variables = family_axes(family, is_data)
            parent = _read_parent(source, region, variables)
            try:
                for low1, high1, low2, high2 in _ttbar_pt_cells(edges):
                    for h in (parent, core):
                        _reset(h)
                        _range(h.GetAxis(1), low1, high1)
                        _range(h.GetAxis(2), low2, high2)
                    # Include all new metric/status flows when taking marginals.
                    for i in range(6 if not is_data else 5, parent.GetNdimensions()):
                        axis = parent.GetAxis(i);axis.SetRange(0, axis.GetNbins()+1)
                    for wp1, rank1 in PCBT_RANK.items():
                        for wp2, rank2 in PCBT_RANK.items():
                            for h in (parent, core):
                                _value(h.GetAxis(3), rank1);_value(h.GetAxis(4), rank2)
                            baseline, marginal = core.Projection(0, 'E'), parent.Projection(0, 'E')
                            try:
                                _assert_equal(_snapshot(baseline), _snapshot(marginal),
                                              f'{region} unchanged baseline {low1}:{high1}/{low2}:{high2}, PCBT {wp1}/{wp2}')
                            finally:
                                baseline.Delete();marginal.Delete()
                            checks += 1
                            for flavour in (None,) if is_data else (None, *W_FLAVOURS):
                                if not is_data:
                                    if flavour is None:parent.GetAxis(5).SetRange(0, 0)
                                    else:_value(parent.GetAxis(5), W_FLAVOURS.index(flavour))
                                label = f'Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}_'+family
                                if flavour is not None:label += '_'+flavour
                                observables = ['average_SV_mass_Wjets_HyPER', *AUXILIARY_AXES[family]]
                                if family == 'SVPair' and ((wp1 == '100') != (wp2 == '100')):
                                    observables.append('PCBT100_side_SV_mass')
                                for variable in observables:
                                    name = f'{variable}_ptW1_{low1:g}to{high1:g}_ptW2_{low2:g}to{high2:g}_{label}'
                                    source_variable = ('jet_W1_HyPER_SV_mass' if wp1 == '100' else 'jet_W2_HyPER_SV_mass') if variable == 'PCBT100_side_SV_mass' else variable
                                    hist = parent.Projection(variables.index(source_variable), 'E')
                                    if write:
                                        _write_histogram(output, 'pTSplits', label, name, hist)
                                    else:
                                        try:validate_saved_projection(output, label, name, hist)
                                        finally:hist.Delete()
                                    objects += 1
                            if not is_data:parent.GetAxis(5).SetRange(0, 0)
            finally:
                parent.Delete()
    finally:
        core.Delete()
    return dict(closure_checks=checks, histogram_objects=objects, families=tuple(families))


def extract_joint_cells(source_path, output_path, family, is_data=False):
    """Expose retained joint proxy/truth information without threshold tuning.

    Unlike the one-dimensional spectra, these rows retain metric correlations
    with ordered flavour, pT, PCBT, SV and exact W match. This is the input for
    a later full-stat proxy purity/stability study, and also retains the ordered
    SV pair for the information ladder. Sparse signed cells are not repaired.
    """
    import csv
    import math
    from array import array
    import ROOT
    variables=family_axes(family,is_data)
    region='MuonCalibration'+family+('Parent' if is_data else 'TruthParent')
    handle=ROOT.TFile.Open(str(source_path),'READ')
    if not handle or handle.IsZombie():raise OSError(source_path)
    parent=_read_parent(handle,region,variables)
    coordinates=array('i',[0]*len(variables));count=0
    try:
        with open(output_path,'w',newline='') as stream:
            fields=['sumw','sumw2']+[v+suffix for v in variables for suffix in ('_low','_high','_flow')]
            writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
            for i in range(parent.GetNbins()):
                weight=float(parent.GetBinContent(i,coordinates));variance=float(parent.GetBinError2(i))
                if not math.isfinite(weight+variance) or variance<0:raise ValueError(f'Nonfinite/signed variance {source_path}:{region}:{i}')
                row=dict(sumw=weight,sumw2=variance)
                for j,v in enumerate(variables):
                    axis=parent.GetAxis(j);b=coordinates[j]
                    row.update({v+'_low':axis.GetBinLowEdge(b),v+'_high':axis.GetBinUpEdge(b),
                                v+'_flow':'underflow' if b==0 else 'overflow' if b>axis.GetNbins() else 'physical'})
                writer.writerow(row);count+=1
    finally:parent.Delete();handle.Close()
    return count


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Export retained joint W proxy/truth/SV cells; no cut optimization')
    parser.add_argument('--source',required=True);parser.add_argument('--output',required=True)
    parser.add_argument('--family',choices=tuple(AUXILIARY_AXES),required=True);parser.add_argument('--data',action='store_true')
    args=parser.parse_args();print(extract_joint_cells(args.source,args.output,args.family,args.data))
