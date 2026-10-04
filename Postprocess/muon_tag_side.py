"""Postprocess assigned-top-b rank selections from retained pre-tag parents."""
from array import array
import math
from selection_catalogue import muon_tag_side_selections, MuonTagSideSelection
from projection_core import _read_parent, _histogram_name, _reset, _projection_nd, _axis_edges
from ttbar_projection import (_ttbar_w, _ttbar_w_auxiliary, _ttbar_w_efficiency_inputs,
                              W_CHARM_VARIABLES)
from wprobe_auxiliary import BASE_AXES, TRUTH_AXES, family_axes, project_w_auxiliary

TAG_AXES = ('jet_bLep_HyPER_PCBT_rank','jet_bHad_HyPER_PCBT_rank')
TAG_TRUTH = ('jet_bLep_HyPER_fit_flavour','jet_bHad_HyPER_fit_flavour','wprobe_W_daughter_match_count')


def parent_axes(family, is_data):
    if family == 'Core':
        maintained = BASE_AXES + (() if is_data else TRUTH_AXES[:1])
    elif family == 'RawGN2':
        maintained = W_CHARM_VARIABLES + (() if is_data else TRUTH_AXES[:1])
    else:
        maintained = family_axes(family,is_data)
    extras = TAG_AXES + (() if is_data else TAG_TRUTH[:2])
    if family != 'Reconstruction' and not is_data:
        extras += TAG_TRUTH[2:]
    if family == 'Reconstruction':extras += ('TopHad_HyPER_mbjj',)
    return maintained, maintained + extras


def _cells(parent):
    coords=array('i',[0]*parent.GetNdimensions()); result={}
    for index in range(parent.GetNbins()):
        value=float(parent.GetBinContent(index,coords)); variance=float(parent.GetBinError2(index))
        if not math.isfinite(value) or not math.isfinite(variance) or variance<0:
            raise ValueError(f'Nonfinite/negative SumW2 sparse bin {index} in {parent.GetName()}')
        if value or variance:result[tuple(coords)]=(value,variance)
    return result


def assert_sparse_equal(first, second, label):
    if first.GetNdimensions()!=second.GetNdimensions() or any(_axis_edges(first.GetAxis(i))!=_axis_edges(second.GetAxis(i)) for i in range(first.GetNdimensions())):
        raise ValueError(f'{label}: incompatible axes')
    a,b=_cells(first),_cells(second)
    for cell in a.keys()|b.keys():
        x,y=a.get(cell,(0.,0.)),b.get(cell,(0.,0.))
        if any(not math.isclose(u,v,rel_tol=1e-8,abs_tol=1e-8) for u,v in zip(x,y)):
            raise ValueError(f'{label}: content/SumW2 mismatch at {cell}: {x} vs {y}')
    return len(a.keys()|b.keys())


def _selected_parent(parent, maintained_axes, pretag_axes, selection):
    _reset(parent)
    for name,ranks in zip(TAG_AXES,(selection.blep_ranks,selection.bhad_ranks)):
        axis=parent.GetAxis(pretag_axes.index(name))
        if ranks != tuple(range(min(ranks),max(ranks)+1)):
            raise ValueError(f'Noncontiguous tag ranks {selection.name}/{name}: {ranks}')
        first,last=axis.FindFixBin(min(ranks)),axis.FindFixBin(max(ranks))
        if axis.GetBinCenter(first)!=min(ranks) or axis.GetBinCenter(last)!=max(ranks):
            raise ValueError(f'Incorrect categorical rank axis {name}')
        axis.SetRange(first,last)
    # Preserve all flows in remaining axes during the only tag-side reduction.
    for i in range(parent.GetNdimensions()):
        if pretag_axes[i] not in TAG_AXES:parent.GetAxis(i).SetRange(0,parent.GetAxis(i).GetNbins()+1)
    reduced=_projection_nd(parent,tuple(pretag_axes.index(name) for name in maintained_axes),selection.name)
    _reset(parent)
    return reduced


def project_muon_tag_side(source, output, is_data, settings, edges, *, raw_pairs=(), score_splits=(), auxiliary=(), write=True):
    """Publish selection-labelled W templates after permanently reducing tag axes.

    A transient TMemFile presents maintained parent names to existing projectors;
    those routines may reset axes safely because the tag axes are already removed.
    The source pre-tag parents retain extra assigned-b truth/reconstruction data.
    """
    import ROOT
    selections=muon_tag_side_selections(settings)
    families=('Core',) + (('RawGN2',) if raw_pairs or score_splits else ()) + tuple(auxiliary)
    parents={};checks=0;reports={}
    try:
        for family in families:
            maintained,variables=parent_axes(family,is_data)
            token='' if family=='Core' else family
            region='MuonCalibrationPreTag'+token+('Parent' if is_data else 'TruthParent')
            parent=_read_parent(source,region,variables)
            if not parent.GetCalculateErrors():raise ValueError(f'No SumW2 in {region}')
            parents[family]=(parent,maintained,variables)
        # Prove old current selection even when a future configured baseline is tighter.
        current_selection=MuonTagSideSelection('current_85_77',(3,4,5,6),(4,5,6))
        for family,(parent,maintained,variables) in parents.items():
            reduced=_selected_parent(parent,maintained,variables,current_selection)
            token='' if family=='Core' else family
            region='MuonCalibration'+token+('Parent' if is_data else 'TruthParent')
            current=_read_parent(source,region,maintained)
            try:checks+=assert_sparse_equal(reduced,current,source.GetName()+'/current_85_77/'+region)
            finally:current.Delete();reduced.Delete()
        for selection in selections:
            memory=ROOT.TMemFile('tag_side_'+selection.name+'.root','RECREATE')
            verification = None
            try:
                for family,(parent,maintained,variables) in parents.items():
                    reduced=_selected_parent(parent,maintained,variables,selection)
                    token='' if family=='Core' else family
                    region='MuonCalibration'+token+('Parent' if is_data else 'TruthParent')
                    directory=memory.GetDirectory('NOSYS') or memory.mkdir('NOSYS')
                    directory=directory.mkdir(region)
                    directory.cd();name=_histogram_name(region,maintained)
                    if reduced.Write(name)<=0:raise OSError(f'Cannot write transient {name}')
                    reduced.Delete()
                root=output.GetDirectory('muonTagSide')
                if not root:
                    if not write:raise ValueError('Missing muonTagSide output directory')
                    root=output.mkdir('muonTagSide')
                if write:
                    destination=root.GetDirectory(selection.name) or root.mkdir(selection.name)
                else:
                    verification=ROOT.TMemFile('tag_verify_'+selection.name+'.root','RECREATE')
                    destination=verification.mkdir(selection.name)
                reports[selection.name]={'w_core':_ttbar_w(memory,destination,edges,is_data),
                    'rich':_ttbar_w_auxiliary(memory,destination,edges,is_data,raw_pair_tokens=raw_pairs,score_splits=score_splits)}
                if not is_data:reports[selection.name]['efficiency_inputs']=_ttbar_w_efficiency_inputs(memory,destination)
                if auxiliary:
                    reports[selection.name]['auxiliary']=project_w_auxiliary(memory,destination,is_data,auxiliary,edges,write=True)
                    project_w_auxiliary(memory,destination,is_data,auxiliary,edges,write=False)
                if not write:
                    saved=root.GetDirectory(selection.name)
                    if not saved:raise ValueError(f'Missing saved tag-side selection {selection.name}')
                    reports[selection.name]['saved_checks']=_compare_saved(destination,saved,selection.name)
            finally:
                if verification:verification.Close()
                memory.Close()
        # Exact sparse content and error closure for each requested baseline shell.
        baseline=selections[0]
        for row in settings['shells']:
            side=row['side'];tight_rank={'90':2,'85':3,'77':4,'70':5,'65':6}[str(row['tight_wp'])]
            tight=MuonTagSideSelection('tight',tuple(range(tight_rank,7)) if side=='blep' else baseline.blep_ranks,
                                      tuple(range(tight_rank,7)) if side=='bhad' else baseline.bhad_ranks)
            shell=next(s for s in selections if s.name==row['name'])
            for family,(parent,maintained,variables) in parents.items():
                a=_selected_parent(parent,maintained,variables,baseline)
                t=_selected_parent(parent,maintained,variables,tight)
                x=_selected_parent(parent,maintained,variables,shell)
                try:t.Add(x);checks+=assert_sparse_equal(a,t,'tight+shell=baseline/'+family+'/'+row['name'])
                finally:a.Delete();t.Delete();x.Delete()
        return dict(selections=reports,sparse_closure_cells=checks)
    finally:
        for parent,_,_ in parents.values():parent.Delete()


def _compare_saved(expected, saved, label):
    """Check the exact serialized tree, including all TH1 contents and errors."""
    from projection_core import _snapshot, _assert_equal
    expected_keys={key.GetName():key for key in expected.GetListOfKeys()}
    saved_keys={key.GetName():key for key in saved.GetListOfKeys()}
    if expected_keys.keys()!=saved_keys.keys():
        raise ValueError(f'{label}: saved object inventory differs; missing={sorted(expected_keys.keys()-saved_keys.keys())[:5]}, extra={sorted(saved_keys.keys()-expected_keys.keys())[:5]}')
    checks=0
    for name,key in expected_keys.items():
        if key.IsFolder():
            checks+=_compare_saved(expected.GetDirectory(name),saved.GetDirectory(name),label+'/'+name)
        else:
            first=key.ReadObj();second=saved_keys[name].ReadObj()
            if not first.InheritsFrom('TH1') or not second.InheritsFrom('TH1') or first.GetDimension()!=1 or second.GetDimension()!=1:
                raise ValueError(f'{label}/{name}: expected TH1')
            if _axis_edges(first.GetXaxis())!=_axis_edges(second.GetXaxis()):
                raise ValueError(f'{label}/{name}: saved axis mismatch')
            _assert_equal(_snapshot(first),_snapshot(second),label+'/'+name)
            checks+=1
            first.Delete();second.Delete()
    return checks
