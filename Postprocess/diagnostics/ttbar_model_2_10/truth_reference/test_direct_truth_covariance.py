"""Event-pair covariance protects precision of the conditional efficiency."""
import unittest
from audit_truth_reference import point_from_sums

class DirectCovarianceTest(unittest.TestCase):
    def test_one_pass_one_fail_per_event_has_zero_efficiency_variance(self):
        # Event weights 1 and 2, each carrying one pass and one fail probe.
        p=point_from_sums((3.,3.,5.,5.,5.,5.,5.))
        self.assertEqual(p['efficiency'],.5)
        self.assertEqual(p['efficiency_error'],0.)
        self.assertGreater(p['marginal_efficiency_error'],0.)
        self.assertAlmostEqual(p['denominator_neff'],1.8)
    def test_same_interval_double_probe_counts_event_weight_twice(self):
        p=point_from_sums((6.,0.,10.,0.,20.,0.,0.))
        self.assertEqual(p['efficiency'],1.)
        self.assertEqual(p['event_pass_sumw2'],20.)
        self.assertAlmostEqual(p['denominator_neff'],1.8)
    def test_single_role_reduces_to_independent_pass_fail(self):
        p=point_from_sums((3.,2.,5.,4.,5.,4.,0.))
        self.assertEqual(p['efficiency_error'],p['marginal_efficiency_error'])
    def test_nonfinite_is_rejected(self):
        with self.assertRaises(RuntimeError):point_from_sums((float('nan'),1.,1.,1.,1.,1.,0.))

if __name__=='__main__':unittest.main()
