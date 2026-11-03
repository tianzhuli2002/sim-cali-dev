"""Poisson deviance with independent Gaussian multiplicative MC constraints.

This kernel assumes gamma~N(1, relative_variance), constrained to gamma>=0.
It is not yet a claim of equivalence to any particular TREx workspace.
Alternative-template MC variance is deliberately not a collision-data term.
"""
import numpy as np
from scipy.special import xlogy


def profile_deviance(data, mean, relative_variance, gamma_max=np.inf):
    n, mu, v = np.broadcast_arrays(np.asarray(data, float), np.asarray(mean, float),
                                    np.asarray(relative_variance, float))
    if not all(np.isfinite(a).all() for a in (n, mu, v)):
        raise ValueError('Non-finite Poisson inputs')
    if (n < 0).any() or (mu < 0).any() or (v < 0).any():
        raise ValueError('Negative data, expected mean or MC relative variance')
    if ((mu == 0) & (n > 0)).any():
        return float('inf'), np.ones_like(mu)
    upper = np.broadcast_to(np.asarray(gamma_max, float), mu.shape)
    if np.isnan(upper).any() or (upper < 1).any():
        raise ValueError("Gamma upper bounds must be at least the nominal value 1")
    gamma = np.ones_like(mu)
    active = (v > 0) & (mu > 0)
    # Stationarity: gamma^2 + (mu*v-1)*gamma - n*v = 0.
    b = mu[active]*v[active]-1
    c = n[active]*v[active]
    root = np.sqrt(b*b+4*c)
    g = np.empty_like(b)
    pos = b >= 0
    np.divide(2*c, root+b, out=g, where=pos & ((root+b)>0))
    g[pos & ((root+b)==0)] = 0
    g[~pos] = (root[~pos]-b[~pos])/2
    gamma[active] = np.minimum(g, upper[active])
    lam = mu*gamma
    term = lam-n+xlogy(n,n)-xlogy(n,lam)
    penalty = np.zeros_like(mu)
    penalty[active] = (gamma[active]-1)**2/v[active]
    return float(np.sum(2*term+penalty)), gamma
