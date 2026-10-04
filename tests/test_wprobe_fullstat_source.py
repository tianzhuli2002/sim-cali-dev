"""Signed source arithmetic and exact ordered observation semantics."""
import unittest
import numpy as np
from diagnostics.wprobe_fullstat_1_10.scan_fullstat_wprobe import (
    W_FLAVOURS,GROUPS,metrics,ratio,sv_state,ordered_score,scalar_scores,validate_edges,grid,
    shape_contrast,coarse_current,PCBT_PAIRS,proxy_mixture_decomposition)

class FullstatSourceTests(unittest.TestCase):
    def test_ordered_truth_groups_and_variance(self):
        self.assertEqual(W_FLAVOURS,('ll','lc','lb','cl','cc','cb','bl','bc','bb'))
        self.assertEqual(GROUPS['1c'],('lc','cl'))
        self.assertEqual(set(GROUPS['b_containing']),{'lb','bl','cb','bc','bb'})
        a=np.zeros((9,4));a[0,:2]=10,4;a[1,:2]=2,1;a[3,:2]=3,2;a[2,:2]=4,8
        m=metrics(a);self.assertEqual(m['N_1c'],5);self.assertEqual(m['V_1c'],3)
        self.assertEqual(m['N_lc'],2);self.assertEqual(m['N_cl'],3)
        self.assertEqual(m['N_b_containing'],4);self.assertAlmostEqual(m['R_1c'],.5)
        self.assertAlmostEqual(m['sigma_R_1c']**2,3/100+25*4/10000)
        self.assertAlmostEqual(m['A_lc_cl'],-.2)
    def test_signed_support_and_pathological_denominator(self):
        a=np.zeros((9,4));a[0]=[-2,4,1,-3]
        m=metrics(a);self.assertEqual(m['N_eff'],1);self.assertEqual(m['net_status'],'NEGATIVE_NET')
        self.assertIsNone(ratio(3,1,-2,4)[0]);self.assertIsNone(ratio(3,1,1,4)[0])
        self.assertIsNone(ratio(-1,1,10,1)[0])
    def test_scores_ordering_and_invalid(self):
        c1=np.array([.2,.8,1.]);c2=np.array([.8,.2,1.])
        maximum,exact,vsll=scalar_scores(c1,c2)
        np.testing.assert_allclose(maximum,[.8,.8,1.]);np.testing.assert_allclose(exact,[.68,.68,0])
        np.testing.assert_allclose(vsll,[.68/.84,.68/.84,-1])
        cat=ordered_score(c1,c2,np.array([0,0,1]),np.array([0,0,0]),.7)
        np.testing.assert_equal(cat,[1,2,4]);self.assertNotEqual(cat[0],cat[1])
    def test_sv_order_and_exhaustive_signed_grid(self):
        np.testing.assert_equal(sv_state(np.array([-1000,500,-1000,500]),np.array([-1000,-1000,500,500])),[0,1,2,3])
        g=grid(np.array([2.,-.5,3.]),np.array([4.,.25,9.]),np.zeros(3,int),np.zeros(3,int),np.array([0,1,3]),np.array([0,1,2]),3)
        self.assertEqual(g[...,0].sum(),4.5);self.assertEqual(g[...,1].sum(),13.25)
        self.assertEqual(g[...,3].sum(),-.5)
    def test_edges_are_exact(self):
        validate_edges([0,.5,1],[.5])
        with self.assertRaises(ValueError):validate_edges([0,.5,1],[.625])

    def test_contrast_rejects_negative_probability_interpretation(self):
        rows=[]
        for a,b in [(30.,10.),(-1.,20.)]:
            v=np.zeros((9,4));v[0,:2]=a,2;v[1,:2]=b,2
            rows.append(metrics(v))
        effect,status,_=shape_contrast(rows,'ll','1c')
        self.assertIsNone(effect);self.assertEqual(status,'NEGATIVE_NET_CHILD')
        # A zero class component in one child is legitimate, not missing total support.
        rows[1]['N_ll']=0
        effect,status,_=shape_contrast(rows,'ll','1c')
        self.assertIsNotNone(effect);self.assertEqual(status,'NONNEGATIVE_SUPPORTED')

    def test_current_sv_merges_single_probe_and_tagged_states(self):
        pc=np.array([PCBT_PAIRS.index('100x77')]*4+[PCBT_PAIRS.index('77x77')]*4)
        encoded=np.array([-1000,2000,11000,21000]*2)
        np.testing.assert_equal(coarse_current(encoded,pc),[0,1,2,2,0,0,0,0])

    def test_proxy_mixture_covariance_matches_numerical_derivatives(self):
        x=np.zeros((2,9));y=np.zeros((2,9))
        x[:,0]=[80,20];x[:,1]=[20,80]
        y[:,0]=[60,20];y[:,1]=[40,180]
        vx=x.copy();vy=y.copy()
        def evaluate(a,b):
            rows=[]
            for gen,means,var in [('Sherpa',a,vx),('Powheg+Pythia',b,vy),('Powheg+Herwig',b,vy)]:
                for i,child in enumerate(('GOOD','BAD')):
                    v=np.stack([means[i],var[i],np.maximum(means[i],0),np.minimum(means[i],0)],axis=-1)
                    rows.append(dict(scope='inclusive',pt_cell='all',pcbt_cell='all',generator=gen,child=child,**metrics(v)))
            return next(r for r in proxy_mixture_decomposition(rows) if r['nominal']=='Sherpa')
        result=evaluate(x,y)
        self.assertAlmostEqual(result['R_1c_proxy_mixture_only'],1.5)
        self.assertAlmostEqual(result['fraction_of_R1c_shift_from_visible_proxy_mixture'],2/7)
        for value,sigma in [('R_1c_proxy_mixture_only','sigma_R_1c_proxy_mixture_only'),('fraction_of_R1c_shift_from_visible_proxy_mixture','sigma_fraction_of_shift')]:
            expected=0.;step=1e-4
            for side,var in [(0,vx),(1,vy)]:
                for i,j in zip(*np.nonzero(var)):
                    plus=[x.copy(),y.copy()];minus=[x.copy(),y.copy()]
                    plus[side][i,j]+=step;minus[side][i,j]-=step
                    gradient=(evaluate(*plus)[value]-evaluate(*minus)[value])/(2*step)
                    expected+=var[i,j]*gradient**2
            self.assertAlmostEqual(result[sigma]**2,expected,places=8)
        empty=x.copy();empty[0]=0
        blocked=evaluate(empty,y)
        self.assertEqual(blocked['status'],'UNSUPPORTED_PROXY_CHILD')
        self.assertIsNone(blocked['R_1c_proxy_mixture_only'])

if __name__=='__main__':unittest.main()
