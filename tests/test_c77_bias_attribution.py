"""Numerical contracts for the bounded C77 diagnostic."""
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'Postprocess'))
from diagnostics.c77_bias_attribution import restore, snapshot, substitute


class C77DiagnosticTests(unittest.TestCase):
    def test_complete_component_shape_and_parent_rate(self):
        nominal = [2., 3., 5.]  # concatenated low/high/invalid children
        alternative = [4., 1., 5.]
        injected = np.array(nominal)*1.1
        rate = substitute(nominal, alternative, injected, 1.3, 'RATE_ONLY')
        shape = substitute(nominal, alternative, injected, 1.3, 'SHAPE_ONLY')
        combined = substitute(nominal, alternative, injected, 1.3, 'RATE_PLUS_SHAPE')
        np.testing.assert_allclose(rate/injected, [1.3]*3)
        self.assertAlmostEqual(shape.sum(), injected.sum())
        np.testing.assert_allclose(shape/shape.sum(), np.array(alternative)/10.)
        np.testing.assert_allclose(combined, shape*1.3)

    def test_unsupported_sources_fail(self):
        for alternative in ([1., 2.], [-1., 3.], [0., 0.], [float('nan'), 2.]):
            with self.assertRaises(ValueError):
                substitute([0., 2.], alternative, [0., 2.], 1., 'SHAPE_ONLY')

    def test_roofit_state_restores_bounds_flags_and_global(self):
        import ROOT
        sf = ROOT.RooRealVar('sf', 'sf', 1., .3, 3.)
        glob = ROOT.RooRealVar('glob', 'glob', 1., .1, 2.)
        glob.setConstant(True)
        variables = [sf, glob]
        state = snapshot(variables)
        sf.setRange(.4, 4.)
        sf.setVal(2.)
        sf.setConstant(True)
        glob.setVal(1.5)
        glob.setConstant(False)
        restore(variables, state)
        self.assertEqual(snapshot(variables), state)

if __name__ == '__main__':
    unittest.main()
