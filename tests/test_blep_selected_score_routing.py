"""No-complement observation reads the same published A90 score population."""
from types import SimpleNamespace
import unittest
from config_tools import histonames,region_splits,fit_yield_contract

class SelectedScoreRoutingTest(unittest.TestCase):
    def test_root_source_is_a90_while_logical_selected_region_stays_wanti90(self):
        args=SimpleNamespace(reco_alg='HyPER',ttbar_b_enh_sel='WAnti90',ttbar_b_enh_partition_wps=(),
            blep_score_split=SimpleNamespace(score='cvsb',parents=('90',)))
        expected='pTSplits/Electron_basic_final_HyPER_B_WMax2_lt_WP90_passPCBTWP90_CvsB_low_t0p70_l/jet_bLep_SV_mass_pt20to40_CvsB_low_t0p70_Electron_basic_final_HyPER_B_WMax2_lt_WP90_passPCBTWP90_CvsB_low_t0p70_l'
        self.assertEqual(histonames.blep_score_histoname(args,'90','CvsB_low_t0p70','l',(20,40)),expected)
        self.assertEqual(region_splits.blep_score_trex_region_name(args,'90','CvsB_low_t0p70',(20,40)),
                         'B_ENHANCED_SCORE_PCBT90_CvsB_low_t0p70_inclusive_20_40')
        self.assertEqual(args.ttbar_b_enh_sel,'WAnti90')
    def test_truth_contract_accepts_exact_a90_and_rejects_complement(self):
        args=SimpleNamespace(reco_alg='HyPER',ttbar_b_enh_sel='WAnti90',ttbar_b_enh_partition_wps=(),
            blep_score_split=SimpleNamespace(score='cvsb',parents=('90',),mode='binary',category_edges=(.7,),wmax_categories=(),invalid='separate'))
        path=histonames.blep_score_histoname(args,'90','CvsB_low_t0p70','l',(20,40))
        block=dict(Sample=histonames.blep_score_sample_name('l','90','CvsB_low_t0p70',(20,40)),
                   Type='BACKGROUND',HistoNames=path,Regions='B_ENHANCED_SCORE_PCBT90_CvsB_low_t0p70_inclusive_20_40')
        records=fit_yield_contract.electron_pcbt_histogram_records(args,'l','90',20,40,sample_blocks=[block])
        self.assertEqual(records[0]['histogram_path'],path)
        bad={**block,'HistoNames':path.replace('WMax2_lt_WP90','WMax2_ge_WP90')}
        with self.assertRaisesRegex(RuntimeError,'active selection'):
            fit_yield_contract.electron_pcbt_histogram_records(args,'l','90',20,40,sample_blocks=[bad])

    def test_base_path_keeps_partition_application_at_the_renderer(self):
        args=SimpleNamespace(reco_alg='HyPER',ttbar_b_enh_sel='base',ttbar_b_enh_partition_wps=('90',),
            blep_score_split=SimpleNamespace(score='cvsb',parents=('90',)))
        path=histonames.blep_score_histoname(args,'90','CvsB_low_t0p70','b',(40,60))
        self.assertNotIn('WMax2',path)
        self.assertIn('Electron_basic_final_HyPER_B_passPCBTWP90',path)

if __name__=='__main__':unittest.main()
