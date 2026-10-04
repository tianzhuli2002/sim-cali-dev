"""Experimental mLB replacement, inherited ownership, and flow closure."""
from array import array
import fnmatch
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
import tempfile
ROOT_PATH = Path(__file__).resolve().parents[1]
for p in (ROOT_PATH, ROOT_PATH/'Postprocess', ROOT_PATH/'Fit/src'):
    sys.path.insert(0,str(p))
from config_tools.arguments_utils import args_from_config
from config_tools import sample_renderer, region_renderer, parameter_policy, sf_samples
from tagged_mlb import project_tagged_mlb
from tools.generate_synthetic_ttbar_parents import parent_schema, _parent


class TaggedMlbTests(unittest.TestCase):
    def args(self,name):
        return args_from_config(SimpleNamespace(settings_file=str(ROOT_PATH/'Fit/settings/fullstat_run3/experimental'/f'tagged_mlb_{name}.ini')))

    def test_replacement_and_parent_rates(self):
        baseline=self.args('baseline'); candidate=self.args('candidate')
        before=sample_renderer.build_samples(baseline); after=sample_renderer.build_samples(candidate)
        old={s['Sample']:s for s in before}; new={s['Sample']:s for s in after}
        self.assertEqual(len(region_renderer.build_regions(candidate))-len(region_renderer.build_regions(baseline)),12)
        factors=parameter_policy.build_blep_norm_factors(candidate,after)
        self.assertEqual(len(factors),10)
        for flavour in ('b','c','light','data'):
            for wp in ('85','77','70','65'):
                parent=f'{flavour}_jets_pass_pcbt{wp}_20_40'
                self.assertNotIn(parent,new)
                kids=[s for s in new if s.startswith(f'{flavour}_jets_pass_pcbt{wp}_mLB_')]
                self.assertEqual(len(kids),4)
                for kid in kids:
                    attached=[f['NormFactor'] for f in factors if any(fnmatch.fnmatchcase(kid,x.strip()) for x in f['Samples'].split(','))]
                    self.assertEqual(len(attached),0 if flavour=='data' else 1)
                if flavour!='data':
                    physical='l' if flavour=='light' else flavour
                    sf=sf_samples.pt_binned_samples_list(candidate,'SF',candidate.jet_pt,[f'{flavour}_jets_pass'],physical,20,40,wp)
                    self.assertEqual(set(x.strip() for x in sf.split(',') if x.strip().startswith(flavour+'_jets_')),set(kids))
        # All retained parents/categories have identical records.
        for name in old.keys() & new.keys():self.assertEqual(old[name],new[name])

    def test_half_open_edges_and_overflow_with_sumw2(self):
        import ROOT
        settings={'parents':['85'],'pt_bins':[[20,40]]}
        with tempfile.TemporaryDirectory() as tmp:
            source=ROOT.TFile(str(Path(tmp)/'source.root'),'RECREATE')
            definition=parent_schema()['ElectronCalibrationTruthParent']
            parent=_parent(ROOT,definition)
            for pt,mlb,weight in [(20,0,1),(20,60,2),(20,100,3),(20,150,4),(20,600,5),(40,20,100)]:
                parent.Fill(array('d',[-500,pt,3,0,mlb,2]),weight)
            d=source.mkdir('NOSYS').mkdir('ElectronCalibrationTruthParent');d.cd();parent.Write(definition['histogram'])
            output=ROOT.TFile(str(Path(tmp)/'output.root'),'RECREATE')
            r=project_tagged_mlb(source,output,False,('WAnti90',),settings,write=True)
            b=[x for x in r['components'] if x['flavour']=='b']
            self.assertEqual([x['yield_with_sv_flows'] for x in b],[1,2,3,9])
            self.assertEqual([x['sumw2_with_sv_flows'] for x in b],[1,4,9,41])
            project_tagged_mlb(source,output,False,('WAnti90',),settings)
            output.Close();source.Close()

    def test_input_check_uses_explicit_split_source_and_inventory(self):
        import ROOT
        from unittest.mock import patch
        from postprocess_validation import _check_outputs
        with tempfile.TemporaryDirectory() as tmp:
            source_dir=Path(tmp)/'source'; output_dir=Path(tmp)/'output'
            source_dir.mkdir();output_dir.mkdir()
            source=ROOT.TFile(str(source_dir/'sample.root'),'RECREATE')
            variation=source.mkdir('NOSYS');variation.mkdir('ElectronCalibrationParent');variation.mkdir('MuonCalibrationParent');source.Close()
            (output_dir/'sample.root').touch()
            setting={'parents':['85'],'pt_bins':[[20,40]]}
            context=SimpleNamespace(
                split_output_dir=lambda _:output_dir, split_input_dir=lambda _:source_dir,
                split_files=lambda _:('sample.root',), split_schemes=lambda _:(),
                split_is_data=lambda *a:False, split_selections=lambda _:('WAnti90',),
                split_raw_gn2_pairs=lambda _:(), split_score_projections=lambda _:(),
                split_wprobe_score_splits=lambda _:(), split_zll_raw_gn2_splits=lambda _:(),
                split_blep_score_splits=lambda _:(), split_settings=lambda _:{'tagged_mlb':setting})
            from inspect import signature
            from postprocess_split import validate_split_output
            validate_signature = signature(validate_split_output)
            with patch('postprocess_split.validate_split_output',return_value={'closure_checks':16}) as check:
                report=_check_outputs(context,'ttbar',SimpleNamespace(stage='inputs',compile_only=False,workers=1))
            self.assertEqual(report['checked'],1)
            self.assertEqual(check.call_args.args[0],source_dir/'sample.root')
            self.assertEqual(check.call_args.args[1],output_dir/'sample.root')
            bound = validate_signature.bind(*check.call_args.args, **check.call_args.kwargs)
            self.assertEqual(bound.arguments['tagged_mlb'], setting)

    def test_invalid_mlb_is_a_blocker(self):
        import ROOT
        with tempfile.TemporaryDirectory() as tmp:
            source=ROOT.TFile(str(Path(tmp)/'source.root'),'RECREATE');definition=parent_schema()['ElectronCalibrationTruthParent'];parent=_parent(ROOT,definition)
            parent.Fill(array('d',[-500,20,3,0,-1,2]),1.)
            source.mkdir('NOSYS').mkdir('ElectronCalibrationTruthParent').cd();parent.Write(definition['histogram'])
            output=ROOT.TFile(str(Path(tmp)/'output.root'),'RECREATE')
            with self.assertRaisesRegex(RuntimeError,'invalid mLB underflow'):
                project_tagged_mlb(source,output,False,('WAnti90',),{'parents':['85'],'pt_bins':[[20,40]]},write=True)
            output.Close();source.Close()

if __name__=='__main__':unittest.main()
