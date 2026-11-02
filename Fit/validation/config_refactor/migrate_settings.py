"""One-time maintained-input migration; historical inputs remain byte-for-byte snapshots."""
from pathlib import Path
import configparser,json,csv,sys,warnings
from types import SimpleNamespace
FIT=Path(__file__).resolve().parents[2];ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(FIT/'src'),str(FIT.parent)]
from config_tools import legacy_settings

def policy(p):
 if p.mode=='fixed':return f'fixed:{p.fixed_value:g}'
 if p.mode=='gaussian':return f'gaussian:{p.sigma_relative*100:g}%'
 return p.mode

def edges(values):return ', '.join(str(v) for v in values)

def convert(name,dest):
 original=json.loads((ROOT/'before/ORIGINAL_PATHS.json').read_text())[name]
 old=configparser.ConfigParser(interpolation=None);old.read(ROOT/'before'/name)
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',FutureWarning);legacy_settings._translate_semantic_settings(old)
  a=legacy_settings._settings_from_config(old,original,SimpleNamespace(mode='production',dry_run=False,postprocess_root_override=None))
 c=configparser.ConfigParser(interpolation=None)
 c['fit']=dict(name=a.fit_name,profile={'ttbar_sl':'ttbar','zll':'zll','combined':'combined'}[a.calibration_profile],target=a.fit_target,reconstruction=a.reco_alg,run_period='run2' if a.isRun2 else 'run3')
 c['paths']=dict(postprocess_root=a.postprocess_root,output_root=a.output_root)
 c['samples']={}
 for top,reg in [('ttbar',a.fit_model.ttbar_sl),('zll',a.fit_model.zll)]:
  if not reg.enabled:continue
  c['samples'][top+'_nominal']=reg.nominal_source;
  if reg.nominal_source=='ttbar_nonallhad_SherpaSL_PPy8DL':
   c['samples']['ttbar_calibrated']='ttbar_nonallhad_SherpaSL';c['samples']['ttbar_fixed']='ttbar_dilep_PPy8_fixed'
  c['samples'][top+'_backgrounds']=edges(reg.nominal_samples[1:])
  if a.fit_target=='alt_mc':c['samples'][top+'_alternative']=reg.alternative_source
  if a.fit_target=='data':c['samples'][top+'_data']=reg.observed_samples[0]
  if top=='zll':
   c['samples']['zll_yields']=reg.nominal_source;c['samples']['zll_templates']=reg.nominal_source
 c['scale_factors']={f:policy(a.scale_factor_settings[f]) for f in 'bcl'}
 native=[next(iter(a.jet_pt.values()))[0],*[v[1] for v in a.jet_pt.values()]]
 if a.fit_model.ttbar_sl.enabled:
  t=dict(pt_bins=edges(native),blep_selection="base" if a.blep_selection_name=="Base" else a.blep_selection_name,blep_complement=str(bool(a.ttbar_b_enh_partition_wps)).lower(),blep_tagging_reference='selected' if a.blep_tagging_reference_category else 'parent')
  for f in ('bottom','charm','light'):
   t['blep_'+f+'_rate']=policy(getattr(a.blep_norms,f));t['blep_'+f+'_bins']=edges(getattr(a.blep_norms,f+'_pt_bins'))
  if a.electron_fail90_mlb=='four_bin':t['blep_mlb_bins']='0, 60, 100, 150, inf'
  if a.blep_score_split:
   s=a.blep_score_split;t.update(blep_cvsb_parents=edges(s.parents),blep_cvsb_threshold=str(s.threshold),blep_cvsb_selection='A90' if s.wmax_categories else 'parent',blep_cvsb_invalid=s.invalid)
  if a.blep_wmax_transfer:
   t['blep_complement_transfer']='odds_ratio';tr=a.blep_wmax_transfer
   for long,f in [('bottom','b'),('charm','c'),('light','l')]:
    t[f'blep_{long}_transfer']=policy(tr.policies[f]);t[f'blep_{long}_transfer_grouping']='global' if f in tr.shared_flavours else 'per_pt'
    if f not in tr.shared_flavours:t[f'blep_{long}_transfer_bins']=edges(tr.pt_bins[f])
  t['wprobe_rate']=a.wprobe_norms.rate_model;t['wprobe_composition']=a.wprobe_norms.composition_model
  if a.wprobe_norms.charm_pt_bins:t['wprobe_charm_bins']=edges(a.wprobe_norms.charm_pt_bins)
  for k,p in a.wprobe_norms.policies.items():t[f'wprobe_{k}_rate']=policy(p)
  if a.wprobe_gn2_pairs:t['wprobe_raw_gn2_parents']=edges(a.wprobe_gn2_pairs)
  if a.omitted_regions:t['omit_regions']=edges(a.omitted_regions)
  c['ttbar']=t
 if a.fit_model.zll.enabled:
  z=dict(tagger=a.zll_parent_tagger,pt_bins=edges(native),rate=a.zll_norms.rate_model,composition=a.zll_norms.composition_model)
  for f in ('bottom','charm','light'):z[f+'_bins']=edges(getattr(a.zll_norms,f+'_pt_bins'))
  for k,p in a.zll_norms.policies.items():z[(k+'_rate') if k in ('light','charm','bottom') else 'common_rate' if k=='rate' else k]=policy(p)
  if a.zll_score_split:
   s=a.zll_score_split;z.update(cvs_light_parents=edges(s.parents),cvs_light_threshold=str(s.threshold),cvs_light_invalid=s.invalid)
   if s.pt_bins:
    e=[s.pt_bins[0][0],*[x[1] for x in s.pt_bins]];z['cvs_light_bins']=edges(e)
  if a.zll_hier3_split:z['hier3']='true'
  z['light_65']='inherit'
  c['zll']=z
 c['cdi']=dict(base_dir=a.cdi_txt,b_file=a.b_jets_cdi,c_file=a.c_jets_cdi,l_file=a.l_jets_cdi,bin_mapping=a.cdi_fixing_strategy)
 c['plotting']=dict(reference=a.plot_comparison,formats=edges(a.plot_formats),flavours=a.plot_flavor,show_reference_uncertainty=str(a.show_reference_uncertainty).lower(),correlation_profile=a.correlation_profile,correlation_annotation_threshold=str(a.correlation_annotation_threshold))
 dest.parent.mkdir(parents=True,exist_ok=True)
 with dest.open('w') as f:c.write(f)
 return dict(old=original,new=str(dest),name=a.fit_name)

if __name__=='__main__':
 names=['settings_ttbar_sl.ini','settings_zll.ini','settings_combined.ini','settings_ttbar_sl_alt_base.ini','settings_ttbar_sl_alt_charm_factorised.ini','settings_combined_alt.ini','settings_zll_alt.ini','settings_zll_alt_cvslight.ini','settings_zll_factorised.ini','settings_zll_alt_factorised.ini','settings_zll_alt_factorised_cvslight_90.ini']
 rows=[convert(n,FIT/n) for n in names]
 rows += [convert('tt_hw_bnf3.ini',FIT/'settings/ttbar_herwig_validation.ini'),convert('tt_sh_bnf3.ini',FIT/'settings/ttbar_sherpa_validation.ini')]
 with (ROOT/'SETTING_MIGRATION.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=['old','new','name']);w.writeheader();w.writerows(rows)
