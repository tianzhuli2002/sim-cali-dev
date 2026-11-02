"""Check the exact likelihood-space mapping before interpreting correlations."""
import unittest
import numpy as np
from config_tools.wprobe_model import total_preserving_weights

class RateCoordinatesTest(unittest.TestCase):
    def test_same_odds_law_preserves_every_observation_bin(self):
        # Distinct ll/lc/cl shapes, with arbitrary physical tagging responses.
        templates=np.array([[12.,5.,1.],[3.,8.,2.],[6.,1.,4.]])
        response=np.array([[.8,1.2,.9],[1.1,.7,1.5],[.6,1.4,1.3]])
        tagged=templates*response
        light,charm=templates[0].sum(),templates[1:].sum()
        old_rate,ratio=1.15,1.2
        common,one_charm=total_preserving_weights(light,charm,ratio)
        old=old_rate*(tagged[0]+ratio*(tagged[1]+tagged[2]))
        new=(old_rate/common)*(common*tagged[0]+one_charm*(tagged[1]+tagged[2]))
        np.testing.assert_allclose(new,old,rtol=1e-14,atol=1e-14)

if __name__=='__main__':unittest.main()
