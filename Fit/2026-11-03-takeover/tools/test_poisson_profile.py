import unittest
import numpy as np
from scipy.optimize import minimize_scalar
from poisson_profile import profile_deviance

class ProfileTest(unittest.TestCase):
    def test_profile_against_numerical_minimum(self):
        for n in (0., .2, 5., 100.):
            for mu in (.1, 3., 80.):
                for v in (.001, .2, 3.):
                    value, gamma = profile_deviance(n,mu,v)
                    def objective(g):
                        poisson=2*(mu*g-n+(n*np.log(n/(mu*g)) if n else 0))
                        return poisson+(g-1)**2/v
                    fit=minimize_scalar(objective,bounds=(1e-12,100),method='bounded',options={'xatol':1e-12})
                    self.assertAlmostEqual(value,min(fit.fun,objective(1e-15)),places=5)
    def test_finite_upper_bound(self):
        value, gamma = profile_deviance(100, 2, .2, gamma_max=1.1)
        self.assertAlmostEqual(float(gamma),1.1)
        expected=2*(2.2-100+100*np.log(100/2.2))+.1**2/.2
        self.assertAlmostEqual(value,expected)
        with self.assertRaises(ValueError): profile_deviance(1,1,.2,gamma_max=.9)

    def test_support_and_asimov(self):
        self.assertEqual(profile_deviance([0,3],[0,3],[0,.1])[0],0)
        self.assertTrue(np.isinf(profile_deviance(1,0,0)[0]))
        with self.assertRaises(ValueError): profile_deviance(1,-1,0)
        self.assertAlmostEqual(profile_deviance(0,2,0)[0],4)

if __name__=='__main__': unittest.main()
