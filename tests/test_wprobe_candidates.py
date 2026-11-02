"""Candidate geometry and inherited physical factors; never new child rates."""
import argparse
import configparser
import tempfile
from dataclasses import replace
from dataclasses import dataclass
from pathlib import Path
import fnmatch
import unittest
from types import SimpleNamespace
from config_tools import legacy_settings as arguments_utils
from config_tools.trex_model import build_model
from config_tools.wprobe_observation import active_probe_msv_binning,apply_observation
from config_tools.legacy_settings import _parse_wprobe_charm_split
from postprocess_context import ConfigError, load_context
from wprobe_candidate_catalogue import WObservation,observations_from_rows

ROOT=Path(__file__).resolve().parents[1]
POSTPROCESS_CONFIG=ROOT/'Postprocess/configs/postprocess.yml'

class CandidateTests(unittest.TestCase):
    def test_invalid_and_ordered_geometry(self):
        spec=WObservation('sv_state',('100x100',))
        self.assertEqual([spec.category(a,b) for a,b in [(-1000,-1000),(500,-1000),(-1000,500),(500,500)]],['neither','W1only','W2only','both'])
        active_msv=WObservation('pcbt100_sv',('65x100',),(2000,))
        self.assertEqual(active_msv.edges,(2000,))
        for family,parent,edges in [('pcbt100_sv','90x90',()),('mjj','100x100',(100,60)),('mult3','100x100',(1,))]:
            with self.assertRaises(ValueError):WObservation(family,(parent,),edges)
        with self.assertRaisesRegex(ValueError,'active-probe mSV'):
            WObservation('pcbt100_sv',('65x100',),(0,))

    def test_active_probe_msv_observation_uses_one_exact_threshold(self):
        spec=WObservation('pcbt100_sv',('65x100',),(2000,))
        self.assertEqual(active_probe_msv_binning(spec),'-1000,0,2000,30000')
        self.assertEqual(active_probe_msv_binning(WObservation('pcbt100_sv',('65x100',))),'-1000,0,30000')
        @dataclass(frozen=True)
        class TinyModel:
            regions:list
            samples:list
            norm_factors:list
        region='C65_parent'
        samples=[
            {'Sample':'clenh_PCBT65_PCBT100_ll_2040_2040','Regions':region,'HistoNames':'ll'},
            {'Sample':'clenh_PCBT65_PCBT100_data_2040_2040','Regions':region,'HistoNames':'data'},
        ]
        model=TinyModel([{'Region':region,'Binning':'0,1'}],samples,
                        [{'NormFactor':'Norm_W_parent','Samples':'clenh_PCBT65_PCBT100_*','Regions':region}])
        args=SimpleNamespace(wprobe_observation=spec,working_points=('65',),jet_pt={'20-40':(20,40)})
        observed=apply_observation(args,model)
        regions=[r for r in observed.regions if '_Obs_pcbt100_sv_inclusive' in r['Region']]
        self.assertEqual(len(regions),1)
        self.assertEqual(regions[0]['Binning'],'-1000,0,2000,30000')
        active_samples=[s for s in observed.samples if 'Obs-pcbt100-sv' in s['Sample']]
        self.assertEqual(len(active_samples),2)
        self.assertTrue(all('SVPair' in s['HistoNames'] for s in active_samples))
        self.assertTrue(all('/PCBT100_side_SV_mass_ptW1_20to40_ptW2_20to40_Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP100_SVPair' in s['HistoNames'] for s in active_samples))
        observations_from_rows([{'family':'sv_state','parents':['100x100']},{'family':'mjj','parents':['100x100'],'edges':[60]}])
        with self.assertRaisesRegex(ValueError,'Duplicate W observation'):
            observations_from_rows([{'family':'mjj','parents':['100x100'],'edges':[60]},
                                    {'family':'mjj','parents':['100x100'],'edges':[80]}])

    def test_settings_parse_and_reject_overlapping_replacements(self):
        text=(ROOT/'Fit/settings/fullstat_run3/experimental/ttbar_sherpa_blep_b1_process_owned.ini').read_text()
        for parent in ('100x100','65x100','100x90'):
            with self.subTest(parent=parent),tempfile.TemporaryDirectory() as directory:
                path=Path(directory)/'settings.ini'
                path.write_text(text+'\n[ttbar.wprobe.observation]\nfamily=mjj\nparents='+parent+'\nedges=[60,100]\n')
                namespace=argparse.Namespace(settings_file=str(path),mode='development',dry_run=True,postprocess_root_override=None)
                if parent=='100x100':
                    args=arguments_utils.args_from_config(namespace)
                    self.assertEqual(args.wprobe_observation,WObservation('mjj',(parent,),(60,100)))
                else:
                    with self.assertRaisesRegex(ValueError,'disjoint'):arguments_utils.args_from_config(namespace)

    def test_children_inherit_every_parent_factor_and_disabled_is_identical(self):
        path=ROOT/'Fit/settings/fullstat_run3/experimental/ttbar_sherpa_blep_b1_process_owned.ini'
        args=arguments_utils.args_from_config(argparse.Namespace(settings_file=str(path),mode='development',dry_run=True,postprocess_root_override=str(ROOT/'Fit/20-9-Presentation/diagnostics/blep_complement_settings_validation/postprocess')))
        parent=build_model(args)
        self.assertIs(apply_observation(args,parent),parent)
        before_nf={f['NormFactor']:f for f in parent.norm_factors}
        for family,parents,edges in [('mjj',('100x100',),(60,100)),('mult3',('100x100',),(.5,)),('sv_state',('100x100',),()),('pcbt100_sv',('90x100',),()),('sv_pair',('100x100',),(2000,6000))]:
            with self.subTest(family=family):
                child=apply_observation(replace(args,wprobe_observation=WObservation(family,parents,edges)),parent)
                self.assertEqual(set(before_nf),{f['NormFactor'] for f in child.norm_factors})
                nfs={f['NormFactor']:f for f in child.norm_factors}
                for sample in child.samples:
                    if 'Obs-' not in sample['Sample']:continue
                    tokens=sample['Sample'].split('_');old='_'.join(tokens[:3]+tokens[4:])
                    self.assertNotIn(old,{s['Sample'] for s in child.samples})
                    for name,factor in before_nf.items():
                        has=lambda n,f:any(fnmatch.fnmatchcase(n,p.strip()) for p in f.get('Samples','').split(','))
                        self.assertEqual(has(old,factor),has(sample['Sample'],nfs[name]),(family,name,old))
                self.assertFalse(any('Obs' in f['NormFactor'] for f in child.norm_factors))

        active_msv=apply_observation(
            replace(args,wprobe_observation=WObservation('pcbt100_sv',('90x100',),(2000,))),
            parent,
        )
        observed=[r for r in active_msv.regions if '_Obs_pcbt100_sv_' in r['Region']]
        self.assertTrue(observed)
        self.assertEqual({r['Binning'] for r in observed},{'-1000,0,2000,30000'})

    def test_ordered_cvslight_uses_the_produced_raw_gn2_parent_catalogue(self):
        config=configparser.ConfigParser(interpolation=None)
        config.read_string('''[region_split.wprobe_charm]
enabled = true
score = ordered_c_vs_light
parents = 65x100, 100x65
mode = ordered
threshold = 0.50
invalid = separate
''')
        parsed=_parse_wprobe_charm_split(config)
        self.assertEqual(parsed.parents,('65x100','100x65'))
        self.assertEqual(parsed.score,'ordered_c_vs_light')
        self.assertEqual(parsed.mode,'ordered')

        config.set('region_split.wprobe_charm', 'mode', 'ordered_count')
        parsed_count=_parse_wprobe_charm_split(config)
        self.assertEqual(parsed_count.mode,'ordered_count')

        import yaml
        data=yaml.safe_load(POSTPROCESS_CONFIG.read_text())
        split=data['projections']['ttbar']
        split['wprobe_score_splits']=[{
            'score':'ordered_c_vs_light','parents':['65x100','100x65'],
            'mode':'ordered','edges':[0.50],'invalid':'separate',
        }, {
            'score':'ordered_c_vs_light','parents':['65x100','100x65'],
            'mode':'ordered_count','edges':[0.50],'invalid':'separate',
        }]
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'postprocess.yml'
            path.write_text(yaml.safe_dump(data,sort_keys=False))
            context=load_context(path,required_job='split',required_topology='ttbar')
            self.assertEqual(
                tuple(spec.mode for spec in context.split_wprobe_score_splits('ttbar')),
                ('ordered','ordered_count'),
            )
            split['wprobe_score_splits'][0]['parents']=['65x65']
            path.write_text(yaml.safe_dump(data,sort_keys=False))
            with self.assertRaises(ConfigError):
                load_context(path,required_job='split',required_topology='ttbar')

if __name__=='__main__':unittest.main()
