"""Weighted auxiliary flows and unchanged W-parent ownership."""
from array import array
from pathlib import Path
import tempfile
import unittest

import yaml
from wprobe_auxiliary import BASE_AXES, TRUTH_AXES, AUXILIARY_AXES, project_w_auxiliary

REPO = Path(__file__).resolve().parents[1]


class AuxiliaryProjectionTests(unittest.TestCase):
    def test_saved_projection_rejects_changed_edges_and_nonfinite_cells(self):
        import ROOT
        from projection_core import validate_saved_projection
        for altered in ('edges', 'nonfinite'):
            with self.subTest(altered=altered), tempfile.TemporaryDirectory() as directory:
                target=ROOT.TFile.Open(str(Path(directory)/'output.root'),'RECREATE')
                expected=ROOT.TH1D('expected','',2,array('d',[0.,1.,2.]));expected.SetDirectory(0);expected.Sumw2()
                hist=ROOT.TH1D('saved','',2,array('d',[0.,1.,3.] if altered=='edges' else [0.,1.,2.]));hist.SetDirectory(0);hist.Sumw2()
                if altered=='nonfinite':hist.SetBinContent(1,float('nan'))
                sub=target.mkdir('pTSplits').mkdir('region');sub.cd();hist.Write();hist.Delete()
                with self.assertRaises(RuntimeError):validate_saved_projection(target,'region','saved',expected)
                expected.Delete();target.Close()

    def test_auxiliary_marginals_sumw2_and_missing_output_failure(self):
        import ROOT
        regions={r['name']:r for r in yaml.safe_load((REPO/'FastFramesConfig/TtbarSingleLeptonCalibration.yml').read_text())['regions']}
        for is_data in (False,True):
            with self.subTest(is_data=is_data), tempfile.TemporaryDirectory() as directory:
                source=ROOT.TFile.Open(str(Path(directory)/'source.root'),'RECREATE')
                for family in ('', 'Reconstruction'):
                    name='MuonCalibration'+family+('Parent' if is_data else 'TruthParent')
                    variables=BASE_AXES+(() if is_data else (TRUTH_AXES[:1] if not family else TRUTH_AXES))+(() if not family else AUXILIARY_AXES[family])
                    definitions={v['name']:v for v in regions[name]['variables']}
                    edges=[]
                    for v in variables:
                        b=definitions[v]['binning']
                        edges.append(b['bin_edges'] if 'bin_edges' in b else [b['min']+(b['max']-b['min'])*i/b['number_of_bins'] for i in range(b['number_of_bins']+1)])
                    histname='hist_nd_'+'_vs_'.join(variables)+'_'+name
                    h=ROOT.THnSparseD(histname,'',len(variables),array('i',[len(e)-1 for e in edges]),array('d',[e[0] for e in edges]),array('d',[e[-1] for e in edges]));h.Sumw2();ROOT.SetOwnership(h,False)
                    for i,e in enumerate(edges):h.SetBinEdges(i,array('d',e))
                    for mass,weight,metric in ((-1000.,2.,-1.),(1000.,3.,80.),(2000.,-0.5,1500.)):
                        values=[mass,25.,25.,1.,1.]+([] if is_data else [0.]+([] if not family else [2.]))+([] if not family else [metric,.5])
                        h.Fill(array('d',values),weight)
                    d=source.GetDirectory('NOSYS') or source.mkdir('NOSYS');d=d.mkdir(name);d.cd();h.Write();h.Delete()
                source.Close();source=ROOT.TFile.Open(str(Path(directory)/'source.root'),'READ')
                target=ROOT.TFile.Open(str(Path(directory)/'output.root'),'RECREATE')
                report=project_w_auxiliary(source,target,is_data,('Reconstruction',),(20,40),write=True)
                from wprobe_candidates import project_w_candidates
                candidates=({'family':'mjj','parents':['100x100'],'edges':[60,100]},)
                candidate_report=project_w_candidates(source,target,is_data,candidates,(20,40),write=True)
                self.assertEqual(candidate_report['max_abs_difference'],0)
                self.assertEqual(candidate_report['closure_checks'],1 if is_data else 10)
                target.Close();target=ROOT.TFile.Open(str(Path(directory)/'output.root'),'READ')
                self.assertEqual(report['closure_checks'],36)
                self.assertEqual(report['histogram_objects'],108 if is_data else 1080)
                self.assertEqual(project_w_auxiliary(source,target,is_data,('Reconstruction',),(20,40)),report)
                self.assertEqual(project_w_candidates(source,target,is_data,candidates,(20,40)),candidate_report)
                label='Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100_Reconstruction'
                key=f'pTSplits/{label}/W_HyPER_mjj_ptW1_20to40_ptW2_20to40_{label}'
                h=target.Get(key);self.assertAlmostEqual(h.Integral(0,h.GetNbinsX()+1),4.5)
                self.assertAlmostEqual(sum(h.GetBinError(i)**2 for i in range(h.GetNbinsX()+2)),13.25)
                target.Close();empty=ROOT.TFile.Open(str(Path(directory)/'empty.root'),'RECREATE')
                with self.assertRaises(RuntimeError):project_w_auxiliary(source,empty,is_data,('Reconstruction',),(20,40))
                empty.Close();source.Close()

    def test_ordered_sv_children_preserve_signed_weights_and_flows(self):
        import ROOT
        from wprobe_candidates import project_w_candidates
        regions={r['name']:r for r in yaml.safe_load((REPO/'FastFramesConfig/TtbarSingleLeptonCalibration.yml').read_text())['regions']}
        for family in ('sv_state', 'sv_pair', 'pcbt100_sv'):
            with self.subTest(family=family), tempfile.TemporaryDirectory() as directory:
                source=ROOT.TFile.Open(str(Path(directory)/'source.root'),'RECREATE')
                name='MuonCalibrationSVPairParent'
                variables=BASE_AXES+AUXILIARY_AXES['SVPair']
                definitions={v['name']:v for v in regions[name]['variables']}
                edges=[]
                for v in variables:
                    b=definitions[v]['binning']
                    edges.append(b['bin_edges'] if 'bin_edges' in b else [b['min']+(b['max']-b['min'])*i/b['number_of_bins'] for i in range(b['number_of_bins']+1)])
                key='hist_nd_'+'_vs_'.join(variables)+'_'+name
                h=ROOT.THnSparseD(key,'',len(edges),array('i',[len(e)-1 for e in edges]),array('d',[e[0] for e in edges]),array('d',[e[-1] for e in edges]));h.Sumw2();ROOT.SetOwnership(h,False)
                for i,e in enumerate(edges):h.SetBinEdges(i,array('d',e))
                # All four ordered SV states, observable flows, signed weights,
                # plus explicit source underflow/overflow. No SV child is dropped.
                for encoded,sv1,sv2,w in [(-2000,-2000,-1000,2),(1000,1000,-1000,-.5),(2000,-1000,1000,3),(50000,50000,3000,4)]:
                    h.Fill(array('d',[encoded,25,25,1,2,sv1,sv2]),w)
                source.mkdir('NOSYS').mkdir(name).cd();h.Write();h.Delete()
                target=ROOT.TFile.Open(str(Path(directory)/'output.root'),'RECREATE')
                row={'family':family,'parents':['100x90']}
                if family=='sv_pair':row['edges']=[2000,6000]
                if family=='pcbt100_sv':row['edges']=[2000]
                report=project_w_candidates(source,target,True,(row,),(20,40),write=True)
                self.assertEqual(report['closure_checks'],1)
                self.assertEqual(report['max_abs_difference'],0)
                self.assertEqual(report['max_sumw2_difference'],0)
                self.assertEqual(project_w_candidates(source,target,True,(row,),(20,40)),report)
                target.Close();source.Close()

    def test_data_parents_have_no_truth_axes(self):
        regions={r['name']:r for r in yaml.safe_load((REPO/'FastFramesConfig/TtbarSingleLeptonCalibration.yml').read_text())['regions']}
        for family,aux in AUXILIARY_AXES.items():
            data=regions['MuonCalibration'+family+'Parent']
            mc=regions['MuonCalibration'+family+'TruthParent']
            self.assertEqual(tuple(data['histograms_nd'][0]['variables']),BASE_AXES+aux)
            self.assertEqual(tuple(mc['histograms_nd'][0]['variables']),BASE_AXES+(TRUTH_AXES if family=='Reconstruction' else TRUTH_AXES[:1])+aux)
            self.assertIn('Common_isMC_NOSYS',mc['selection'])


if __name__ == '__main__':unittest.main()
