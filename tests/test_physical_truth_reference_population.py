"""Likelihood omissions preserve the default physical calibration reference."""
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from config_tools import fit_yield_contract, truth_reference, antisf_policy

class PhysicalTruthPopulationTest(unittest.TestCase):
    def setUp(self):
        self.args=SimpleNamespace(calibration_profile='ttbar_sl',omitted_regions=('unsupported_cell',))
        self.full=[{'Sample':'physical_parent'}]
        self.retained=[{'Sample':'retained_cell'}]

    def test_omissions_keep_default_truth_on_full_inventory(self):
        with patch('config_tools.sample_renderer.build_samples',return_value=self.full),patch.object(truth_reference,'source_samples',return_value=['signal']),patch.object(truth_reference.effmc_utils,'get_mc_eff_pt_sim',return_value=(.2,.01)) as read:
            point=truth_reference.truth_sf_pcbt(self.args,'l','70',140,400)
        self.assertEqual(point.ratio,1.)
        self.assertTrue(all(call.kwargs['sample_blocks'] is self.full for call in read.call_args_list))

    def test_scoped_truth_default_uses_full_population(self):
        with patch('config_tools.sample_renderer.build_samples',return_value=self.full),patch.object(truth_reference,'source_samples',return_value=['signal']),patch.object(truth_reference.effmc_utils,'ttbar_scope_pass_fail_yields',return_value=(2.,8.,2.,8.)) as read:
            point=truth_reference.ttbar_truth_sf_point(self.args,'l','70',140,400)
        self.assertEqual(point['truth_sf'],1.)
        self.assertTrue(all(call.kwargs['sample_blocks'] is self.full for call in read.call_args_list))

    def test_explicit_retained_inventory_remains_authoritative(self):
        with patch('config_tools.sample_renderer.build_samples') as build,patch.object(truth_reference,'source_samples',return_value=['signal']),patch.object(truth_reference.effmc_utils,'ttbar_scope_pass_fail_yields',return_value=(2.,8.,2.,8.)) as read:
            point=truth_reference.ttbar_truth_sf_point(self.args,'l','70',140,400,sample_blocks=self.retained)
        build.assert_not_called()
        self.assertEqual(point['truth_sf'],1.)
        self.assertTrue(all(call.kwargs['sample_blocks'] is self.retained for call in read.call_args_list))

    def test_no_omission_path_is_unchanged(self):
        self.args.omitted_regions=()
        with patch('config_tools.sample_renderer.build_samples') as build,patch.object(truth_reference,'source_samples',return_value=['signal']),patch.object(truth_reference.effmc_utils,'get_mc_eff_pt_sim',return_value=(.2,.01)) as read:
            truth_reference.truth_sf_pcbt(self.args,'l','70',140,400)
            self.assertTrue(all(call.kwargs['sample_blocks'] is None for call in read.call_args_list))
            self.assertIsNone(fit_yield_contract.physical_reference_sample_blocks(self.args))
            self.assertIs(fit_yield_contract.physical_reference_sample_blocks(self.args,self.retained),self.retained)
        build.assert_not_called()

    def test_antisf_default_and_explicit_populations(self):
        with patch('config_tools.sample_renderer.build_samples',return_value=self.full),patch.object(antisf_policy.effmc_utils,'get_mc_pass_fail_yields_pt_sim_allmc',return_value=(2.,8.)) as read:
            antisf_policy.default_yield_reader('l',self.args,'70',140,400)
            self.assertIs(read.call_args.kwargs['sample_blocks'],self.full)
            antisf_policy.default_yield_reader('l',self.args,'70',140,400,sample_blocks=self.retained)
            self.assertIs(read.call_args.kwargs['sample_blocks'],self.retained)

if __name__=='__main__':unittest.main()
