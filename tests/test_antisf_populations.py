"""Non-unity conservation and rendered-attachment regression for AntiSF.

Synthetic distinct response vectors deliberately expose the old pooled model.
This tests generation algebra; real TREx injected fits are a separate gate.
"""
from pathlib import Path
from types import SimpleNamespace
from functools import partial
from unittest.mock import patch
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'Fit/src'), str(ROOT / 'Postprocess')]
from config_tools import antisf_policy, arguments_utils, effmc_utils
from config_tools import normfactor_renderer, sample_renderer, sf_samples

WPS = ('90', '85', '77', '70', '65')
PROBS = {
    'blep': np.array([.15, .06, .10, .09, .06, .54]),
    'w1': np.array([.50, .14, .12, .09, .05, .10]),
    'w2': np.array([.60, .12, .10, .07, .04, .07]),
    'zll': np.array([.80, .08, .05, .03, .02, .02]),
}


def reader(flavour, args, wp, lo, hi, sample_blocks=None, *, population):
    p = PROBS[population][('100', *WPS).index(str(wp))]
    return 10000 * p, 10000 * (1-p)


class AntiSFPopulationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.args = arguments_utils.args_from_config(SimpleNamespace(
            settings_file=str(ROOT / 'Fit/settings_combined.ini')))
        cls.samples = sample_renderer.build_samples(cls.args)
        cls.normal, cls.squared = normfactor_renderer._resolve_wprobe_tagging_attachments(
            cls.args, cls.samples)
        templates = [dict(NormFactor=f'AntiSF{f}', Nominal=1, Min=.1, Max=3,
                          Samples=[f'{label}_jets_fail', f'Zll_{label}_jets_fail'])
                     for f, label in [('b','b'), ('c','c'), ('l','light')]]
        with patch.object(effmc_utils, 'response_population_yields', reader):
            cls.blocks = normfactor_renderer._render_antisf_blocks(
                templates, cls.args, WPS, cls.normal, cls.samples)

    def test_distinct_vectors_conserve_at_nonunity_and_pooled_vector_fails(self):
        rng = np.random.default_rng(319)
        for pop, probs in PROBS.items():
            c = antisf_policy.antisf_coefficients(
                self.args, WPS, 'c', 20, 40,
                yield_reader=partial(reader, population=pop))
            for sf in rng.uniform(.85, 1.15, (100, 5)):
                anti, _ = antisf_policy.evaluate_antisf(c, dict(zip(WPS,sf)), dict.fromkeys(WPS,0))
                self.assertGreaterEqual(anti, 0)
                self.assertAlmostEqual(probs[0]*anti + probs[1:]@sf, 1, places=14)
        sf = np.array([1.08,.95,1.03,.98,1.05])
        pooled = np.mean(list(PROBS.values()),axis=0)
        anti = (1-pooled[1:]@sf)/pooled[0]
        self.assertGreater(max(abs(p[0]*anti+p[1:]@sf-1) for p in PROBS.values()), .01)

    def test_rendered_domains_and_two_ordered_fail_factors(self):
        self.assertEqual(len(self.blocks), 4*3*4)
        by_sample = {}
        for block in self.blocks:
            population = block['NormFactor'].split('_')[1]
            parsed = antisf_policy.parse_antisf_expression(block['Expression'])
            self.assertAlmostEqual(parsed['denominator'], PROBS[population][0], places=15)
            self.assertTrue(all(name.startswith('SF') for name in parsed['variables']))
            for name in block['Samples'].split(', '):
                by_sample.setdefault(name, []).append(population)
                if name.startswith('Zll_'):
                    self.assertEqual(population, 'zll')
                elif name.startswith('clenh_'):
                    self.assertIn(population, ('w1', 'w2'))
                else:
                    self.assertEqual(population, 'blep')
        for sample in self.samples:
            ident = sf_samples.resolve_wprobe_tagging_identity(self.args, sample.get('Sample',''))
            if ident is None:
                continue
            expected = [role for role, wp in [('w1',ident.w1_wp), ('w2',ident.w2_wp)] if wp=='100']
            self.assertCountEqual(by_sample.get(ident.sample, []), expected, ident.sample)
        self.assertFalse(any(key.startswith('AntiSF') for key in self.squared))

    def test_rendered_nonunity_injections_recover_shared_sfs(self):
        from scipy.optimize import least_squares
        blocks = [b for b in self.blocks if b['NormFactor'].endswith('_20_40')]
        def prediction(sfs):
            result=[]
            for b in blocks:
                f=b['NormFactor'][6]
                pop=b['NormFactor'].split('_')[1]
                values={f'SF{f}_pcbt{wp}_20_40':v for wp,v in zip(WPS,sfs['bcl'.index(f)])}
                anti=eval(b['Expression'].split(':')[0], {'__builtins__':{}}, values)
                result.extend(PROBS[pop]*np.r_[anti,sfs['bcl'.index(f)]]*10000)
            return np.asarray(result)
        injections = [np.ones((3,5)),
                      np.array([[1.03,.97,1.02,.98,1.01],[.95,1.08,1.03,.98,1.12],[1.06,.96,1.1,.9,1.15]]),
                      np.array([[1.04,.96,1.03,.97,1.02],[.8,.8,.8,.8,1.35],[.9,.9,.9,.9,1.2]])]
        for injected in injections:
            data=prediction(injected)
            self.assertTrue(np.all(data>0))
            fit=least_squares(lambda x:(prediction(x.reshape(3,5))-data)/np.sqrt(data),
                              np.ones(15), bounds=(.1,3),gtol=1e-12,ftol=1e-12,xtol=1e-12)
            self.assertTrue(fit.success)
            np.testing.assert_allclose(fit.x.reshape(3,5), injected, atol=1e-10)

    def test_response_reader_uses_calibrated_sl_and_ordered_role(self):
        a = arguments_utils.args_from_config(SimpleNamespace(
            settings_file=str(ROOT / 'Fit/settings/ttbar_sherpa_validation.ini')))
        points = {wp:(float(i+1),1.) for i,wp in enumerate(('100',*WPS))}
        with patch.object(effmc_utils, '_wprobe_sample_block_bin_points', return_value=points) as read:
            value = effmc_utils.response_population_yields(
                'c', a, '65', 20, 40, sample_blocks=self.samples, population='w2')
        self.assertGreater(value[0], 0)
        self.assertTrue(all(call.kwargs['role']==2 for call in read.call_args_list))
        sources = [call.args[1] for call in read.call_args_list]
        self.assertIn('ttbar_nonallhad_SherpaSL_run3', sources)
        self.assertNotIn('ttbar_nonallhad_SherpaSL_PPy8DL_run3', sources)
        self.assertNotIn('ttbar_dilep_PPy8_fixed_run3', sources)
        self.assertNotIn('Zll_Z_jets_MadGraph_run3', sources)

    def test_z_response_uses_mg_yields_and_never_sherpa_shape_yields(self):
        with patch.object(effmc_utils, '_fit_interval_pass_fail_point', return_value=(1.,9.,1.,9.)) as read:
            effmc_utils.response_population_yields(
                'c', self.args, '65', 20, 40, sample_blocks=self.samples, population='zll')
        sources = [call.args[1] for call in read.call_args_list]
        self.assertIn('Zll_Z_jets_MadGraph_run3', sources)
        self.assertNotIn('Zll_Z_jets_Sherpa_run3', sources)
        self.assertNotIn('Zll_Z_jets_SherpaShape_MadGraphYield_run3', sources)
        self.assertNotIn('ttbar_nonallhad_run3', sources)

    def test_negative_interval_is_rejected(self):
        def negative(f,a,wp,lo,hi):
            return (-1,10) if wp=='90' else (10,1)
        with self.assertRaisesRegex(RuntimeError,'Negative exclusive'):
            antisf_policy.antisf_coefficients(self.args,WPS,'c',20,40,yield_reader=negative)


if __name__=='__main__':
    unittest.main(verbosity=2)
