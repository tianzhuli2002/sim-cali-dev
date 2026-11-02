"""Numerical same-event/nested-selection covariance checks for the tag-side source scan."""
import unittest
from scan_tag_side import efficiency,efficiency_covariance,truth_sf_covariance


class TagCovarianceTest(unittest.TestCase):
    def test_nested_binomial_subset(self):
        self.assertAlmostEqual(efficiency_covariance(10,10,20,80,10,10,0),.0025)

    def test_same_selection_and_pooled_probe_multiplicity(self):
        variance=efficiency(3,1,5,1,1)[1]**2
        self.assertAlmostEqual(variance,.03125)
        self.assertAlmostEqual(efficiency_covariance(3,1,3,1,5,1,1),variance)

    def test_signed_weights_match_event_level_gradient_covariance(self):
        # Tuple = weight, pass-probe multiplicity, fail-probe multiplicity, tighter-tag acceptance.
        events=((2.,1,0,True),(1.,0,1,True),(-.5,1,0,False),(3.,0,1,False))
        na=sum(w*n for w,n,f,keep in events if keep);fa=sum(w*f for w,n,f,keep in events if keep)
        nb=sum(w*n for w,n,f,keep in events);fb=sum(w*f for w,n,f,keep in events)
        vn=sum(w*w*n*n for w,n,f,keep in events if keep);vf=sum(w*w*f*f for w,n,f,keep in events if keep);cross=sum(w*w*n*f for w,n,f,keep in events if keep)
        direct=sum(w*w*((fa*n-na*f)/(na+fa)**2)*((fb*n-nb*f)/(nb+fb)**2) for w,n,f,keep in events if keep)
        self.assertAlmostEqual(efficiency_covariance(na,fa,nb,fb,vn,vf,cross),direct)

    def test_independent_generator_ratio_covariance(self):
        self.assertAlmostEqual(truth_sf_covariance(.5,.6,.2,.25,.0025,.001),.0475)

    def test_nonpositive_denominator_fails(self):
        with self.assertRaises(ValueError):efficiency_covariance(0,0,10,10,0,0,0)
        with self.assertRaises(ValueError):truth_sf_covariance(0,.6,.2,.25,0,0)


if __name__=='__main__':unittest.main()
