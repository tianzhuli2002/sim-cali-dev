import unittest
from summarize_truth_reference import ratio_point,comparison,ratio_covariance

class ScopeCovarianceTest(unittest.TestCase):
    def test_identical_population_difference_has_zero_variance(self):
        points={('n','muon'):(3.,7.,5.,9.,1.),('a','muon'):(4.,6.,6.,8.,2.)}
        point=ratio_point(['n'],['a'],('muon',),points)
        c=comparison(point,point,points)
        self.assertEqual(c['sigma_difference'],0.)
        self.assertEqual(c['global_minus_muon'],0.)
        self.assertAlmostEqual(c['global_muon_covariance'],c['global_event_sigma']**2)
    def test_identical_generator_pool_has_zero_ratio_variance(self):
        points={('same','muon'):(3.,7.,5.,9.,1.)}
        point=ratio_point(['same'],['same'],('muon',),points)
        self.assertEqual(point[0],1.)
        self.assertEqual(ratio_covariance(point[1],point[1],points),0.)
    def test_common_background_derivatives_cancel_at_equal_generator_totals(self):
        points={('n','muon'):(3.,7.,5.,9.,0.),('a','muon'):(3.,7.,5.,9.,0.),('bg','muon'):(2.,5.,4.,6.,0.)}
        point=ratio_point(['n','bg'],['a','bg'],('muon',),points)
        self.assertEqual(point[1]['bg','muon'],(0.,0.))
    def test_same_event_pair_fixed_fraction_has_zero_variance(self):
        points={('n','muon'):(3.,3.,5.,5.,5.),('a','muon'):(4.,4.,8.,8.,8.)}
        point=ratio_point(['n'],['a'],('muon',),points)
        self.assertEqual(ratio_covariance(point[1],point[1],points),0.)

if __name__=='__main__':unittest.main()
