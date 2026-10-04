"""Resolve an opt-in W observation replacement, inheriting parent physics."""
import fnmatch
from dataclasses import replace
from .sf_samples import resolve_wprobe_tagging_identity
from wprobe_candidate_catalogue import WObservation


def active_probe_msv_binning(spec):
    """Return active-probe no-SV/valid binning, retaining optional mass edges."""
    if spec.family!='pcbt100_sv':return None
    edges=spec.edges
    return ','.join(f'{edge:g}' for edge in (-1000.0,0.0,*edges,30000.0))


def parse_observation(config):
    section='ttbar.wprobe.observation'
    if not config.has_section(section):return None
    import ast
    allowed={'family','parents','edges'}
    if set(config[section])-allowed:raise ValueError(f'Unknown [{section}] keys: {set(config[section])-allowed}')
    return WObservation(config.get(section,'family'),tuple(x.strip() for x in config.get(section,'parents').split(',')),tuple(ast.literal_eval(config.get(section,'edges',fallback='[]'))))


def apply_observation(args, model):
    spec=getattr(args,'wprobe_observation',None)
    if spec is None:return model
    region_children={};sample_children={};regions=[];samples=[]
    for sample in model.samples:
        ident=resolve_wprobe_tagging_identity(args,sample['Sample'])
        # Data has the same ordered ABI, with data instead of a truth pair.
        probe=sample['Sample'].split('_')
        parent='x'.join((probe[1][4:],probe[2][4:])) if len(probe)>3 and probe[0]=='clenh' and probe[1].startswith('PCBT') and probe[2].startswith('PCBT') else None
        if parent not in spec.parents:samples.append(sample);continue
        if ident:
            wp1,wp2=ident.w1_wp,ident.w2_wp;pt1,pt2=ident.w1_pt,ident.w2_pt;flavour=ident.pair
            if probe[3]!=flavour:raise ValueError(f'Overlapping W observation and existing split: {sample["Sample"]}')
        else:
            if 'data' not in probe:raise ValueError(f'Unresolved W observation sample {sample["Sample"]}')
            wp1,wp2=parent.split('x');flavour=None
            pt1=pt2=None
            from .region_splits import compact_pt_label,w_probe_pt_pairs_from_jet_pt
            for a,b in w_probe_pt_pairs_from_jet_pt(args.jet_pt):
                if probe[-2:]==[compact_pt_label(a),compact_pt_label(b)]:pt1,pt2=a,b;break
            if pt1 is None:raise ValueError(f'Unresolved data pT {sample["Sample"]}')
        children=[];child_regions=[]
        for category in spec.categories:
            if spec.family=='pcbt100_sv':
                # The active-probe spectrum already exists in the maintained
                # SVPair auxiliary output. Reuse that exact label and histogram
                # instead of requiring a second projected Postprocess parent.
                label=f'Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}_SVPair'
                if flavour is not None:label+='_'+flavour
            else:label=spec.label(parent,category,flavour)
            variable='PCBT100_side_SV_mass' if spec.family=='pcbt100_sv' else 'average_SV_mass_Wjets_HyPER'
            hist=f'{variable}_ptW1_{pt1[0]:g}to{pt1[1]:g}_ptW2_{pt2[0]:g}to{pt2[1]:g}_{label}'
            name='_'.join(probe[:3]+['Obs-'+spec.family.replace('_','-')+'-'+category]+probe[3:]);region=sample['Regions']+'_Obs_'+spec.family+'_'+category
            children.append(name);child_regions.append(region)
            samples.append({**sample,'Sample':name,'Regions':region,'HistoNames':f'pTSplits/{label}/{hist}'})
        sample_children[sample['Sample']]=children
        old=region_children.setdefault(sample['Regions'],child_regions)
        if old!=child_regions:raise ValueError('Inconsistent candidate region ownership')
    if not region_children:raise ValueError(f'No W observation parents consumed: {spec.parents}')
    for region in model.regions:
        for name in region_children.get(region['Region'],[region['Region']]):
            child={**region,'Region':name}
            if region['Region'] in region_children:
                binning=active_probe_msv_binning(spec)
                if binning is not None:child['Binning']=binning
            regions.append(child)
    old_names=[s['Sample'] for s in model.samples];factors=[]
    for factor in model.norm_factors:
        patterns=[p.strip() for p in factor.get('Samples','').split(',') if p.strip()]
        attached=[n for n in old_names if any(fnmatch.fnmatchcase(n,p) for p in patterns)]
        resolved=[child for n in attached for child in sample_children.get(n,[n])]
        updated={**factor,'Samples':', '.join(resolved)}
        if 'Regions' in factor:updated['Regions']=', '.join(child for r in factor['Regions'].split(',') for child in region_children.get(r.strip(),[r.strip()]))
        factors.append(updated)
    return replace(model,regions=regions,samples=samples,norm_factors=factors)
