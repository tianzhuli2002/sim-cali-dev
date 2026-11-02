import importlib.util
from pathlib import Path
import unittest
import numpy as np
spec=importlib.util.spec_from_file_location('source_granularity',Path(__file__).with_name('source_granularity.py'))
source=importlib.util.module_from_spec(spec);spec.loader.exec_module(source)

class SourceLawTest(unittest.TestCase):
    def test_total_preserving_ordered_law_recovered(self):
        nominal={'pt_cell':'60-140x20-40','N_ll':100.,'N_lc':20.,'N_cl':30.,'V_ll':100.,'V_lc':20.,'V_cl':30.}
        r_w1,r_w2=0.8,1.2
        scale=150./(100.+r_w2*20.+r_w1*30.)
        alternative=dict(nominal,N_ll=scale*100.,N_lc=scale*r_w2*20.,N_cl=scale*r_w1*30.)
        self.assertAlmostEqual(sum(alternative['N_'+f] for f in ('ll','lc','cl')),150.)
        transfer,cov=source.estimate(nominal,alternative)
        np.testing.assert_allclose(transfer,[r_w2,r_w1])
        self.assertGreater(cov[0,1],0.)
        self.assertGreater(np.linalg.eigvalsh(cov)[0],0.)
    def test_missing_signed_odds_support_fails(self):
        record={'pt_cell':'x','N_ll':100.,'N_lc':-1.,'N_cl':30.}
        with self.assertRaisesRegex(ValueError,'unsupported source cell'):source.estimate(record,record)

if __name__=='__main__':unittest.main()
