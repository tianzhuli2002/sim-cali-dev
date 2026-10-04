"""Weighted, exhaustive candidate W projections from the frozen joint parents."""
from array import array
import math
from wprobe_candidate_catalogue import observations_from_rows
from wprobe_auxiliary import BASE_AXES, family_axes
from projection_core import _read_parent, _reset, _range, _value, _snapshot, _assert_equal, _matching_edge_bin, _write_histogram, validate_saved_projection
from ttbar_projection import PCBT_RANK,W_FLAVOURS,_ttbar_pt_cells


def project_w_candidates(source, output, is_data, rows, edges, *, write=False):
    import ROOT
    specs=observations_from_rows(rows);checks=objects=0;max_abs=max_sumw2=0.
    for spec in specs:
        variables=family_axes(spec.source_family,is_data)
        name='MuonCalibration'+spec.source_family+('Parent' if is_data else 'TruthParent')
        h=_read_parent(source,name,variables)
        obs_axis=variables.index('W_HyPER_mjj' if spec.family=='mjj' else 'hyper_mult3' if spec.family=='mult3' else 'jet_W1_HyPER_SV_mass')
        second=variables.index('jet_W2_HyPER_SV_mass') if spec.source_family=='SVPair' else None
        # Exact source-edge requirement: never divide a populated source bin.
        if spec.family=='sv_pair':
            edge_axes=[obs_axis,second]
        elif spec.family=='pcbt100_sv':
            edge_axes=[variables.index('jet_W1_HyPER_SV_mass'),
                       variables.index('jet_W2_HyPER_SV_mass')]
        else:
            edge_axes=[obs_axis]
        for axis in edge_axes:
            for edge in spec.edges:_matching_edge_bin(h.GetAxis(axis),edge,upper=False)
        try:
            for lo1,hi1,lo2,hi2 in _ttbar_pt_cells(edges):
                for parent in spec.parents:
                    wp1,wp2=parent.split('x')
                    for flavour in (None,) if is_data else (None,*W_FLAVOURS):
                        _reset(h);_range(h.GetAxis(1),lo1,hi1);_range(h.GetAxis(2),lo2,hi2)
                        _value(h.GetAxis(3),PCBT_RANK[wp1]);_value(h.GetAxis(4),PCBT_RANK[wp2])
                        if flavour is not None:_value(h.GetAxis(5),W_FLAVOURS.index(flavour))
                        for axis in range(h.GetNdimensions()):
                            if axis not in {1,2,3,4} and not (axis==5 and flavour is not None):h.GetAxis(axis).SetRange(0,h.GetAxis(axis).GetNbins()+1)
                        target_axis=variables.index('jet_W1_HyPER_SV_mass' if wp1=='100' else 'jet_W2_HyPER_SV_mass') if spec.family=='pcbt100_sv' else 0
                        baseline=h.Projection(target_axis,'E');baseline.SetDirectory(0)
                        children={s:baseline.Clone('candidate_'+s) for s in spec.categories}
                        for child in children.values():child.SetDirectory(0);child.Reset()
                        coords=array('i',[0]*h.GetNdimensions())
                        for cell in range(h.GetNbins()):
                            w=h.GetBinContent(cell,coords);v=h.GetBinError2(cell)
                            if not math.isfinite(w+v) or v<0:raise ValueError(f'Invalid {name} cell {cell}')
                            if any(not h.GetAxis(i).GetFirst()<=coords[i]<=h.GetAxis(i).GetLast() for i in range(h.GetNdimensions())):continue
                            first=h.GetAxis(obs_axis).GetBinLowEdge(coords[obs_axis]);other=h.GetAxis(second).GetBinLowEdge(coords[second]) if second is not None else None
                            cat=spec.category(first,other);child=children[cat];b=coords[target_axis]
                            child.SetBinContent(b,child.GetBinContent(b)+w);child.GetSumw2()[b]+=v
                        total=baseline.Clone('candidate_total');total.SetDirectory(0);total.Reset()
                        for child in children.values():total.Add(child)
                        _assert_equal(_snapshot(baseline),_snapshot(total),f'{name}:{spec.family}:{parent}:{flavour}:{lo1}-{hi1}/{lo2}-{hi2}')
                        max_abs=max(max_abs,max(abs(baseline.GetBinContent(i)-total.GetBinContent(i)) for i in range(baseline.GetNcells())))
                        max_sumw2=max(max_sumw2,max(abs(baseline.GetBinError(i)**2-total.GetBinError(i)**2) for i in range(baseline.GetNcells())))
                        checks+=1
                        for category,child in children.items():
                            label=spec.label(parent,category,flavour)
                            variable='PCBT100_side_SV_mass' if spec.family=='pcbt100_sv' else BASE_AXES[0]
                            key=f'{variable}_ptW1_{lo1:g}to{hi1:g}_ptW2_{lo2:g}to{hi2:g}_{label}'
                            if write:_write_histogram(output,'pTSplits',label,key,child)
                            else:validate_saved_projection(output,label,key,child);child.Delete()
                            objects+=1
                        total.Delete();baseline.Delete()
        finally:h.Delete()
    return dict(closure_checks=checks,histogram_objects=objects,max_abs_difference=max_abs,max_sumw2_difference=max_sumw2)
