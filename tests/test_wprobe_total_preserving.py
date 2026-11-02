"""Source-only conservation/ownership prerequisites, not likelihood recovery."""
from pathlib import Path
import sys
import unittest
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'Fit/src')]
from config_tools import wprobe_model
from config_tools.fit_settings import WProbeNormSettings, ParameterSetting


class TotalPreservingTests(unittest.TestCase):
    def test_conservation_and_lc_cl_preservation_with_independent_rate(self):
        for light, lc, cl in ((101., 23., 71.), (0.2, 800., 21.), (900., 0.5, 0.3)):
            for ratio in (0.3, 0.8, 1., 1.4, 2.):
                a, b = wprobe_model.total_preserving_weights(light, lc + cl, ratio)
                for rate in (0.7, 1., 1.3):
                    self.assertAlmostEqual(rate * (a * light + b * (lc + cl)), rate * (light + lc + cl))
                self.assertAlmostEqual((b * lc) / (b * cl), lc / cl)
                self.assertAlmostEqual(b / a, ratio)
    def test_invalid_support_fails(self):
        for values in ((0., 1., 1.), (1., -1., 1.), (1., 1., 0.), (float('nan'), 1., 1.)):
            with self.assertRaises(ValueError):
                wprobe_model.total_preserving_weights(*values)
    def test_complete_source_parent_is_exhaustive_and_ordinary(self):
        args = SimpleNamespace(working_points=('90','85','77','70','65'), reco_alg='HyPER')
        # Only RECOALG/WP substitutions are needed for these maintained parents.
        with patch('config_tools.line_filler.fill_line', side_effect=lambda text,args,wp: text.replace('{RECOALG}',args.reco_alg).replace('{WP}',wp)), \
             patch('config_tools.line_filler.fill_line_PCBT', side_effect=lambda text,args,wp1,wp2: text.replace('2bTWP90',f'passPCBTWP{wp1}_passPCBTWP{wp2}')):
            records = wprobe_model.complete_parent_records(args, 'lc', (40,60), (20,40))
        self.assertEqual(len(records),36)
        self.assertEqual(len({r['histogram_path'] for r in records}),36)
        self.assertTrue(all('ptW1_40to60_ptW2_20to40' in r['histogram_path'] for r in records))

    def test_complete_source_parent_uses_only_exact_scoped_tag_pairs(self):
        args = SimpleNamespace(working_points=('90','85','77','70','65'), reco_alg='HyPER')
        with patch('config_tools.line_filler.fill_line', side_effect=lambda text,args,wp: text.replace('{RECOALG}',args.reco_alg).replace('{WP}',wp)), \
             patch('config_tools.line_filler.fill_line_PCBT', side_effect=lambda text,args,wp1,wp2: text.replace('2bTWP90',f'passPCBTWP{wp1}_passPCBTWP{wp2}')):
            records = wprobe_model.complete_parent_records(
                args, 'lc', (40,60), (20,40), tag_pairs=('65x100','100x65')
            )
        self.assertEqual(len(records),2)
        observed = set()
        for record in records:
            for first, second in (('65','100'),('100','65')):
                if f'passPCBTWP{first}_passPCBTWP{second}' in record['histogram_path']:
                    observed.add((first, second))
        self.assertEqual(observed,{('65','100'),('100','65')})

    def test_semantic_m2_and_oracle_parse(self):
        import argparse
        import configparser
        import tempfile
        from config_tools import legacy_settings as arguments_utils
        base = ROOT / 'Fit/settings/examples/physics_models/ttbar_one_charm_composition.ini'
        config = configparser.ConfigParser(interpolation=None)
        config.read(base)
        config['ttbar.wprobe']['composition_model'] = 'total_preserving_r1c'
        config['ttbar.wprobe.one_charm']['grouping'] = 'inclusive'
        config['ttbar.wprobe.one_charm']['policy'] = 'float'
        config['ttbar.wprobe.one_charm']['tag_pairs'] = '65x100, 100x65'
        del config['ttbar.wprobe.one_charm']['charm_pt_bins']
        config['ttbar.wprobe.raw_gn2'] = {
            'enabled': 'true', 'parents': '65x100, 100x65', 'preset': 'threshold_6'
        }
        with tempfile.TemporaryDirectory(dir=base.parent) as directory:
            path = Path(directory) / 'trial.ini'
            for model in ('total_preserving_r1c','fixed'):
                config['ttbar.wprobe']['composition_model'] = model
                if model == 'fixed':
                    config.remove_section('ttbar.wprobe.one_charm')
                    config['ttbar.wprobe']['rate_model'] = 'per_flavour_pair'
                with path.open('w') as handle:
                    config.write(handle)
                args = arguments_utils.args_from_config(argparse.Namespace(settings_file=str(path),mode='development',dry_run=True,postprocess_root_override=None))
                self.assertEqual(args.wprobe_norms.composition_model,model)
                self.assertEqual(args.wprobe_norms.model,model if model != 'fixed' else 'independent_ll_lc_cl')
                if model == 'total_preserving_r1c':
                    self.assertEqual(args.wprobe_norms.one_charm_tag_pairs, ('65x100','100x65'))
                else:
                    self.assertIsNone(args.wprobe_norms.one_charm_tag_pairs)

    def test_denominator_includes_every_actual_aggregate_owner(self):
        args = SimpleNamespace()
        with patch('config_tools.samples_utils.resolve_yield_source_samples', return_value=['ttbar_run3','Wjets_run3']), \
             patch.object(wprobe_model, 'complete_parent_records', return_value=[{'histogram_path':'ordinary_parent'}]), \
             patch('config_tools.fit_yield_contract.sum_histogram_records', side_effect=lambda args,sample,records: (10.,2.) if sample=='ttbar_run3' else (3.,1.)):
            points = wprobe_model.total_preserving_cell_points(args,(20,40),(20,40))
        self.assertEqual(points, {'ll':(13.,3.),'lc':(13.,3.),'cl':(13.,3.)})

    def _truth_fixture(self, nominal_sources, alternative_sources):
        from config_tools import normfactor_policy
        import math
        values = {
            'nom': {'ll': (100.,25.), 'lc': (20.,4.), 'cl': (30.,9.)},
            'alt': {'ll': (120.,36.), 'lc': (30.,9.), 'cl': (40.,16.)},
            'background': {'ll': (10.,2.), 'lc': (4.,1.), 'cl': (6.,1.)},
        }
        args = SimpleNamespace(wprobe_norms=WProbeNormSettings(rate_model='per_pt_pair',composition_model='total_preserving_r1c',pair_pt_bins=(20,40)))
        with patch('config_tools.samples_utils.resolve_yield_source_samples', side_effect=lambda args,topology,source_kind,with_run_tag: nominal_sources if source_kind=='nominal' else alternative_sources), \
             patch.object(wprobe_model, 'complete_parent_records', side_effect=lambda args,pair,lead,sub,**kwargs: [{'pair':pair}]), \
             patch('config_tools.fit_yield_contract.sum_histogram_records', side_effect=lambda args,sample,records: values[sample][records[0]['pair']]):
            return normfactor_policy.total_preserving_wprobe_truth_points(args)['parameters']

    def test_identical_truth_pools_have_exact_zero_uncertainty(self):
        points = self._truth_fixture(['nom','background'],['nom','background'])
        for point in points.values():
            self.assertEqual(point['ratio'],1.)
            self.assertEqual(point['ratio_error'],0.)

    def test_independent_primary_truth_uncertainty(self):
        import math
        points=self._truth_fixture(['nom'],['alt'])
        rate=points['Norm_W_recoPair_lead20_40_sub20_40']
        self.assertAlmostEqual(rate['ratio_error'],(190/150)*math.sqrt(61/190**2+38/150**2))
        odds=points['Ratio_W_1c']
        self.assertAlmostEqual(odds['ratio_error'],(70/120)/(50/100)*math.sqrt(25/70**2+36/120**2+13/50**2+25/100**2))
        self.assertEqual(odds['light_cross_pool_covariance'],0.)

    def test_shared_background_truth_covariance(self):
        import math
        points=self._truth_fixture(['nom','background'],['alt','background'])
        rate=points['Norm_W_recoPair_lead20_40_sub20_40']
        self.assertEqual(rate['cross_pool_covariance'],4.)
        self.assertAlmostEqual(rate['ratio_error'],(210/170)*math.sqrt(65/210**2+42/170**2-8/(210*170)))
        odds=points['Ratio_W_1c']
        self.assertEqual(odds['charm_cross_pool_covariance'],2.)
        self.assertEqual(odds['light_cross_pool_covariance'],2.)
        expected=(80/130)/(60/110)*math.sqrt(27/80**2+38/130**2+15/60**2+27/110**2-4/(80*60)-4/(130*110))
        self.assertAlmostEqual(odds['ratio_error'],expected)

    def test_global_low_rank_ownership(self):
        settings = WProbeNormSettings(rate_model='per_pt_pair', composition_model='total_preserving_r1c',
                                      pair_pt_bins=(20,40,60,140,400))
        specs = wprobe_model.factor_specs(settings)
        ratios = [s for s in specs if s.family == 'Ratio_W_1c']
        self.assertEqual(len(ratios), 1)
        self.assertEqual(len(ratios[0].attachments), 20)
        self.assertEqual({a[0] for a in ratios[0].attachments}, {'lc','cl'})
        self.assertEqual(len([s for s in specs if s.family == 'Norm_W_recoPair']), 10)
        self.assertEqual(len([s for s in specs if s.family in ('Norm_W_lb','Norm_W_bl')]),20)

    def test_local_r1c_scopes_only_the_ratio_and_denominator_to_c65_parents(self):
        from config_tools import parameter_policy
        settings = WProbeNormSettings(
            rate_model='per_pt_pair', composition_model='total_preserving_r1c',
            pair_pt_bins=(20,40,60,140,400), one_charm_tag_pairs=('65x100','100x65'),
        )
        args = SimpleNamespace(
            fit_model=SimpleNamespace(ttbar_sl=SimpleNamespace(enabled=True)),
            wprobe_norms=settings,
        )
        with patch.object(parameter_policy, 'normalisation_block',
                          side_effect=lambda args, **kwargs: {
                              'NormFactor': kwargs['name'], 'Samples': kwargs['samples']
                          }), \
             patch.object(wprobe_model, 'build_total_preserving_corrections', return_value=[]):
            factors = parameter_policy.build_w_probe_norm_factors(args, sample_blocks=[])
        ratios = [row for row in factors if row['NormFactor'] == 'Ratio_W_1c']
        self.assertEqual(len(ratios),1)
        ratio_samples = ratios[0]['Samples'].split(', ')
        self.assertTrue(ratio_samples)
        self.assertTrue(all(
            pattern.startswith(('clenh_PCBT65_PCBT100*_', 'clenh_PCBT100_PCBT65*_'))
            for pattern in ratio_samples
        ))
        self.assertTrue(all(
            any(f'_{role}_' in pattern for role in ('ll','lc','cl'))
            for pattern in ratio_samples
        ))
        rate = next(row for row in factors if row['NormFactor'] == 'Norm_W_recoPair_lead20_40_sub20_40')
        self.assertIn('clenh_PCBT*_PCBT*_ll_2040_2040', rate['Samples'])
        self.assertFalse(any(row['NormFactor'].startswith('Ratio_W_1c_') for row in factors))
    def test_charm_pt_groups_and_priors_rejected(self):
        for extra in ({'charm_pt_bins': (20,40,140,400)},
                      {'policies': {'one_charm': ParameterSetting('gaussian', sigma_relative=.2)}}):
            settings = WProbeNormSettings(rate_model='per_pt_pair', composition_model='total_preserving_r1c',
                                          pair_pt_bins=(20,40,60,140,400), **extra)
            with self.assertRaises(ValueError):
                wprobe_model.factor_specs(settings)
    def test_correction_denominator_uses_complete_source_marginal(self):
        settings = WProbeNormSettings(rate_model='per_pt_pair', composition_model='total_preserving_r1c',
                                      pair_pt_bins=(20,40))
        args = SimpleNamespace(wprobe_norms=settings)
        with patch.object(wprobe_model, 'total_preserving_cell_points', return_value={'ll': (100.,1.),'lc': (30.,1.),'cl': (70.,1.)}), \
             patch('config_tools.fit_yield_contract.wprobe_attachment_records', return_value=[{'sample_block':'ll_child'},{'sample_block':'lc_child'},{'sample_block':'cl_child'}]):
            factors = wprobe_model.build_total_preserving_corrections(args, [])
        self.assertEqual(len(factors), 1)
        expression = factors[0]['Expression'].split(':')[0]
        for ratio in (.3,1.,2.):
            value = eval(expression, {'Ratio_W_1c':ratio})
            self.assertAlmostEqual(100 * value + 100 * ratio * value, 200)
        self.assertEqual(set(factors[0]['Samples'].split(', ')), {'ll_child','lc_child','cl_child'})

    def test_local_correction_uses_only_the_two_c65_tag_pairs_and_keeps_total(self):
        settings = WProbeNormSettings(
            rate_model='per_pt_pair', composition_model='total_preserving_r1c',
            pair_pt_bins=(20,40), one_charm_tag_pairs=('65x100','100x65'),
        )
        args = SimpleNamespace(wprobe_norms=settings)
        sample_records = []
        for first, second in (('65','100'),('100','65')):
            for role in ('ll','lc','cl'):
                sample_records.append({'sample_block':f'clenh_PCBT{first}_PCBT{second}_GN2ge6_{role}_2040_2040'})
        sample_records.append({'sample_block':'clenh_PCBT70_PCBT77_ll_2040_2040'})
        with patch.object(wprobe_model, 'total_preserving_cell_points', return_value={
                'll': (100.,1.), 'lc': (30.,1.), 'cl': (70.,1.)}), \
             patch('config_tools.fit_yield_contract.wprobe_attachment_records', return_value=sample_records):
            factors = wprobe_model.build_total_preserving_corrections(args, [])
        self.assertEqual(len(factors),1)
        attached = factors[0]['Samples'].split(', ')
        self.assertEqual(len(attached),6)
        self.assertTrue(all(
            sample.startswith(('clenh_PCBT65_PCBT100_', 'clenh_PCBT100_PCBT65_'))
            for sample in attached
        ))
        expression = factors[0]['Expression'].split(':')[0]
        for ratio in (.3,1.,2.):
            denominator = eval(expression, {'Ratio_W_1c':ratio})
            self.assertAlmostEqual(denominator * 100 + denominator * ratio * 100, 200)

if __name__ == '__main__':
    unittest.main()
