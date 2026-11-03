"""Compare candidate kernel differences with RooPoisson x RooGaussian."""
import json
from pathlib import Path
import numpy as np
import ROOT
from poisson_profile import profile_deviance
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
rows=[]
for n in (0.,5.,100.):
 for mu in (.5,8.,80.):
  variance=.2; upper=1.3
  value,g=profile_deviance(n,mu,variance,gamma_max=upper)
  obs=ROOT.RooRealVar('n','n',n); obs.setConstant(True)
  mean=ROOT.RooRealVar('mu','mu',mu); mean.setConstant(True)
  gamma=ROOT.RooRealVar('gamma','gamma',float(g),0,upper)
  lam=ROOT.RooProduct('lambda','lambda',ROOT.RooArgList(mean,gamma))
  poisson=ROOT.RooPoisson('pois','pois',obs,lam)
  one=ROOT.RooConstVar('one','one',1.)
  sigma=ROOT.RooConstVar('sigma','sigma',np.sqrt(variance))
  gaussian=ROOT.RooGaussian('constraint','constraint',gamma,one,sigma)
  def objective(): return -2*(poisson.getLogVal()+gaussian.getLogVal())
  fitted=objective(); gamma.setVal(1.); nominal=objective()
  baseline,_=profile_deviance(n,mu,0.)
  delta=float(value-baseline)
  residual=float(fitted-nominal-delta)
  if abs(residual)>1e-8: raise AssertionError((n,mu,residual))
  rows.append(dict(n=n,mu=mu,gamma=float(g),delta=delta,residual=residual))
Path('2026-11-03-takeover/results/POISSON_ROOFIT_KERNEL.json').write_text(json.dumps(rows,indent=2))
print('Passed 9 RooFit Poisson/Gaussian objective-difference comparisons')
