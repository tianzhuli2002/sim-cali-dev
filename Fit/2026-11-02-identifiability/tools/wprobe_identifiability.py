#!/usr/bin/env python3
"""W-probe identifiability and closure-estimand study on exact source parents.

Analytic multilinear model of the muon W-probe likelihood built directly from
the full-stat pre-tag truth parent (W_SV_<sample>_run3.npz):

    mu[g,i,j,r1,r2,v] = sum_{pair,fL,fH} T[g,i,j,r1,r2,v,pair,fL,fH]
                        * Norm[pair,i,j] * A_theta[pair,i,j]
                        * R_W1[f1,r1,i] * R_W2[f2,r2,j]
                        * E_L[g,fL] * E_H[g,fH]

g     : b-leg tag group (G0 bLep85&bHad77, G1 bLep85&bHadFail77, G2 bLepFail85&bHad77)
i, j  : W1, W2 pT groups 20-40, 40-60, 60-140, 140-400 [GeV, low-inclusive]
r1,r2 : physical PCBT ranks 1..6 (1 = 100-90, 6 = 65-0)
v     : SV-presence state, binned as in production (region_renderer
        cl_enhanced_sv_mass_binning): {none, both, one} in cells with a rank-1
        W jet, a single bin otherwise.  'collapsed' merges it everywhere.

R_W1/R_W2 : shared SF_{f,s,k} for s>=2; rank-1 complement with W1-/W2-specific
            nominal efficiencies over the included groups (response populations).
A_theta   : ll <-> lc+cl log-odds mode per pT pair, conserving ll+lc+cl.
E_L/E_H   : aggregate pass-efficiency multipliers kappa on the b legs.

The template response is evaluated without linearisation. The fitter uses a
fixed-variance quadratic objective; it is not an exact Poisson MLE.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

PAIR_NAMES = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
PAIR_FLAV = [(p // 3, p % 3) for p in range(9)]
FLAV = ("l", "c", "b")
PT_EDGES = ("20-40", "40-60", "60-140", "140-400")
RANK_NAMES = ("100-90", "90-85", "85-77", "77-70", "70-65", "65-0")
LCL = (0, 1, 3)
OTHER_PAIRS = (4, 5, 7, 8)  # cc, cb, bc, bb


# --------------------------------------------------------------------------
# inputs
# --------------------------------------------------------------------------
def load_groups(path: Path, sv_mode: str, groups: tuple[int, ...]):
    """Return T[g,i,j,r1,r2,v,pair,fL,fH] (sumw, sumw2) and pre-tag tag-side efficiencies."""
    with np.load(path) as d:
        sumw, sumw2 = d["sumw"], d["sumw2"]
    if sumw.shape != (6, 6, 8, 8, 8, 8, 9, 3, 3, 4):
        raise ValueError(f"unexpected parent shape {sumw.shape} in {path}")

    def reduce(a):
        src = a[1:5, 1:5, 2:8, 2:8]                    # i,j,r1,r2,rL,rH,pair,fL,fH,v
        lep_rank = np.arange(8) - 1
        valid = (lep_rank >= 1)
        lpass = valid & (lep_rank >= 3)
        lfail = valid & ~(lep_rank >= 3)
        hpass = valid & (lep_rank >= 4)
        hfail = valid & ~(lep_rank >= 4)
        masks = [(lpass, hpass), (lpass, hfail), (lfail, hpass)]
        out = []
        for g in groups:
            ml, mh = masks[g]
            x = src[:, :, :, :, ml][:, :, :, :, :, mh].sum(axis=(4, 5))  # i,j,r1,r2,pair,fL,fH,v
            out.append(x)
        x = np.stack(out)                                 # g,i,j,r1,r2,pair,fL,fH,v
        x = np.moveaxis(x, -1, 5)                         # g,i,j,r1,r2,v,pair,fL,fH
        return x, src

    t, src = reduce(sumw)
    t2, _ = reduce(sumw2)
    # SV binning
    t = rebin_sv(t, sv_mode)
    t2 = rebin_sv(t2, sv_mode)
    # pre-tag b-leg pass efficiencies by truth flavour (valid ranks only)
    lep = src.sum(axis=(0, 1, 2, 3, 5, 6, 8, 9))         # rL, fL
    had = src.sum(axis=(0, 1, 2, 3, 4, 6, 7, 9))         # rH, fH
    eps_l = lep[4:8].sum(0) / lep[2:8].sum(0)
    eps_h = had[5:8].sum(0) / had[2:8].sum(0)
    # pre-tag pair yields over valid b-leg ranks: oracle parent-rate reference
    pretag = src[:, :, :, :, 2:8, 2:8].sum(axis=(2, 3, 4, 5, 7, 8, 9))   # i,j,pair
    return t, t2, eps_l, eps_h, pretag


def rebin_sv(t: np.ndarray, mode: str) -> np.ndarray:
    """v axis (index 5): none, both, W1only, W2only -> analysis binning."""
    if mode == "full4":
        return t
    none, both, one = t[:, :, :, :, :, 0], t[:, :, :, :, :, 1], t[:, :, :, :, :, 2] + t[:, :, :, :, :, 3]
    total = none + both + one
    if mode == "collapsed":
        return total[:, :, :, :, :, None]
    if mode != "prod":
        raise ValueError(mode)
    out = np.zeros(t.shape[:5] + (3,) + t.shape[6:], dtype=t.dtype)
    rank1 = np.zeros((6, 6), dtype=bool)
    rank1[0, :] = True
    rank1[:, 0] = True
    out[:, :, :, :, :, 0] = np.where(rank1[None, None, None, :, :, None, None, None], none, total)
    out[:, :, :, :, :, 1] = np.where(rank1[None, None, None, :, :, None, None, None], both, 0.0)
    out[:, :, :, :, :, 2] = np.where(rank1[None, None, None, :, :, None, None, None], one, 0.0)
    return out


def role_efficiencies(t: np.ndarray) -> np.ndarray:
    """eps[role,f,k,rank] from nominal included groups (response populations W1, W2)."""
    eps = np.zeros((2, 3, 4, 6))
    for p, (f1, f2) in enumerate(PAIR_FLAV):
        x = t[..., p, :, :].sum(axis=(-1, -2, 5))  # g,i,j,r1,r2
        eps[0, f1] += x.sum(axis=(0, 2, 4))        # i, r1
        eps[1, f2] += np.moveaxis(x.sum(axis=(0, 1, 3)), 0, 0)  # j, r2
    tot = eps.sum(axis=-1, keepdims=True)
    if np.any(tot <= 0):
        raise ValueError("empty W response population")
    return eps / tot


# --------------------------------------------------------------------------
# model
# --------------------------------------------------------------------------
@dataclass
class Config:
    name: str
    groups: tuple[int, ...] = (0,)
    sv_mode: str = "prod"
    theta: str = "global"            # global | per_group | fixed
    other_rates: str = "fixed"       # fixed | free
    kappa_prior: tuple = (0.05, 0.20, 0.02)   # light, charm, b ; None = free
    sf_prior: tuple = (None, None, None)       # external prior sigma per flavour (l,c,b)
    sf_free: tuple = (True, True, True)        # float SF_l, SF_c, SF_b on W jets
    mc_stat: bool = True
    single_top_prior: float = 0.10


class WModel:
    def __init__(self, cfg: Config, t: np.ndarray, t2: np.ndarray, eps_l, eps_h,
                 st: np.ndarray | None, st2: np.ndarray | None, eps_override=None):
        self.cfg = cfg
        self.t, self.t2 = t, t2
        self.eps_l, self.eps_h = eps_l, eps_h
        self.st, self.st2 = st, st2
        self.ng = t.shape[0]
        self.eps = role_efficiencies(t)
        self.eps_response = self.eps if eps_override is None else eps_override
        lcl = t[..., list(LCL), :, :].sum(axis=(0, 3, 4, 5, 7, 8))   # i,j,pair3
        # W1 is pT-leading: pairs with pT(W1) < pT(W2) are empty; give them a
        # harmless placeholder fraction (no events are ever scaled there).
        tot = lcl.sum(-1)
        self.f1c = np.where(tot > 0, (lcl[..., 1] + lcl[..., 2]) / np.where(tot > 0, tot, 1), 0.5)
        self.f1c_group = None
        if cfg.theta == "per_group":
            x = t[..., list(LCL), :, :].sum(axis=(3, 4, 5, 7, 8))   # g,i,j,pair3
            tg = x.sum(-1)
            self.f1c_group = np.where(tg > 0, (x[..., 1] + x[..., 2]) / np.where(tg > 0, tg, 1), 0.5)
        self._build_params()

    # parameter bookkeeping ---------------------------------------------------
    def _build_params(self):
        c = self.cfg
        names, prior, kind = [], [], []
        for f in range(3):
            for k in range(4):
                for s in range(1, 6):
                    if not c.sf_free[f]:
                        continue
                    names.append(f"SF{FLAV[f]}_{RANK_NAMES[s]}_pt{PT_EDGES[k]}")
                    prior.append(c.sf_prior[f])
                    kind.append(("sf", f, s, k))
        if c.theta == "global":
            names.append("thetaA"); prior.append(None); kind.append(("theta", None))
        elif c.theta == "per_group":
            for g in range(self.ng):
                names.append(f"thetaA_G{c.groups[g]}"); prior.append(None); kind.append(("theta", g))
        rate_pairs = [("lcl", LCL), ("lb", (2,)), ("bl", (6,))]
        if c.other_rates == "free":
            rate_pairs += [(PAIR_NAMES[p], (p,)) for p in OTHER_PAIRS]
        for i in range(4):
            for j in range(4):
                for rn, pairs in rate_pairs:
                    tot = self.t[:, i, j][..., list(pairs), :, :].sum()
                    if tot <= 0:
                        continue
                    names.append(f"Norm_{rn}_{PT_EDGES[i]}_{PT_EDGES[j]}")
                    prior.append(None)
                    kind.append(("rate", pairs, i, j))
        for side in ("L", "H"):
            for f in range(3):
                names.append(f"kappa_{side}_{FLAV[f]}")
                prior.append(c.kappa_prior[f])
                kind.append(("kappa", side, f))
        if self.st is not None:
            names.append("Norm_single_top"); prior.append(c.single_top_prior); kind.append(("st",))
        self.names, self.prior, self.kind = names, prior, kind
        self.n = len(names)
        self.p0 = np.array([0.0 if k[0] == "theta" else 1.0 for k in kind])

    def unpack(self, p):
        sf = np.ones((3, 6, 4))  # f, s, k  (s index 1..5 explicit)
        theta = np.zeros(max(self.ng, 1))
        rate = np.ones((9, 4, 4))
        kap = np.ones((2, 3))
        stn = 1.0
        for v, k in zip(p, self.kind):
            if k[0] == "sf":
                sf[k[1], k[2], k[3]] = v
            elif k[0] == "theta":
                if k[1] is None:
                    theta[:] = v
                else:
                    theta[k[1]] = v
            elif k[0] == "rate":
                for pr in k[1]:
                    rate[pr, k[2], k[3]] = v
            elif k[0] == "kappa":
                kap[0 if k[1] == "L" else 1, k[2]] = v
            elif k[0] == "st":
                stn = v
        return sf, theta, rate, kap, stn

    def response(self, sf):
        """R[role,f,k,rank] with population-specific rank-1 complement."""
        R = np.empty((2, 3, 4, 6))
        for role in range(2):
            e = self.eps_response[role]                # f,k,rank
            explicit = np.moveaxis(sf[:, 1:, :], 1, 2)  # f,k,5
            R[role, :, :, 1:] = explicit
            R[role, :, :, 0] = (1.0 - (e[:, :, 1:] * explicit).sum(-1)) / e[:, :, 0]
        return R

    def tagfac(self, kap):
        pass_l = (True, True, False)
        pass_h = (True, False, True)
        EL = np.empty((self.ng, 3)); EH = np.empty((self.ng, 3))
        for gi, g in enumerate(self.cfg.groups):
            EL[gi] = kap[0] if pass_l[g] else (1 - kap[0] * self.eps_l) / (1 - self.eps_l)
            EH[gi] = kap[1] if pass_h[g] else (1 - kap[1] * self.eps_h) / (1 - self.eps_h)
        return EL, EH

    def theta_fac(self, theta):
        """A[g,pair,i,j]."""
        A = np.ones((self.ng, 9, 4, 4))
        for gi in range(self.ng):
            f = self.f1c if self.f1c_group is None else self.f1c_group[gi]
            lo = np.log(f / (1 - f)) + theta[gi]
            fn = 1.0 / (1.0 + np.exp(-lo))
            A[gi, 0] = (1 - fn) / (1 - f)
            A[gi, 1] = fn / f
            A[gi, 3] = fn / f
        return A

    def _mu_one(self, t, p, use_theta=True, use_rate=True, stn=1.0):
        sf, theta, rate, kap, _ = self.unpack(p)
        R = self.response(sf)
        EL, EH = self.tagfac(kap)
        A = self.theta_fac(theta) if use_theta else np.ones((self.ng, 9, 4, 4))
        rr = rate if use_rate else np.ones_like(rate)
        tr = np.einsum("gijxyvpab,ga,gb->gijxyvp", t, EL, EH, optimize=True)
        F = np.empty((self.ng, 4, 4, 6, 6, 9))
        for pidx, (f1, f2) in enumerate(PAIR_FLAV):
            F[..., pidx] = (rr[pidx][None, :, :, None, None] * A[:, pidx][:, :, :, None, None]
                            * R[0, f1][None, :, None, :, None] * R[1, f2][None, None, :, None, :])
        return stn * np.einsum("gijxyvp,gijxyp->gijxyv", tr, F, optimize=True)

    def mu(self, p):
        m = self._mu_one(self.t, p)
        if self.st is not None:
            stn = self.unpack(p)[4]
            m = m + self._mu_one(self.st, p, use_theta=False, use_rate=False, stn=stn)
        return m.reshape(-1)

    def mc_var(self):
        v = self.t2.sum(axis=(-1, -2, -3))
        if self.st2 is not None:
            v = v + self.st2.sum(axis=(-1, -2, -3))
        return v.reshape(-1)

    def jacobian(self, p, h=1e-5):
        J = np.empty((self.mu(p).size, self.n))
        for a in range(self.n):
            dp = np.zeros(self.n); dp[a] = h
            J[:, a] = (self.mu(p + dp) - self.mu(p - dp)) / (2 * h)
        return J

    def prior_precision(self):
        return np.array([0.0 if s is None else 1.0 / s**2 for s in self.prior])


# --------------------------------------------------------------------------
# statistics
# --------------------------------------------------------------------------
def fisher(model: WModel, p=None):
    p = model.p0 if p is None else p
    mu = model.mu(p)
    keep = mu > 0
    var = mu + (np.maximum(model.mc_var(), 0) if model.cfg.mc_stat else 0)
    J = model.jacobian(p)
    W = np.zeros_like(mu); W[keep] = 1.0 / var[keep]
    I = J.T @ (W[:, None] * J) + np.diag(model.prior_precision())
    return I, J, W


def fit(model: WModel, data: np.ndarray, fixed: dict[int, float] | None = None,
        prior_centre: np.ndarray | None = None, max_iter=40, tol=1e-9, extra_var=None):
    """Fixed-variance quadratic Asimov fit by Fisher scoring.

    Objective: sum (data - mu)^2/(2 V) with V = data + sumw2_nom (chi2 form
    with fixed variance), plus Gaussian priors. Exact nominal Asimov recovery
    does not establish an unbiased target under model misspecification.
    """
    fixed = fixed or {}
    p = model.p0.copy()
    for a, v in fixed.items():
        p[a] = v
    free = np.array([a not in fixed for a in range(model.n)])
    centre = model.p0 if prior_centre is None else prior_centre
    prec = model.prior_precision()
    V = data + (np.maximum(model.mc_var(), 0) if model.cfg.mc_stat else 0)
    if extra_var is not None:
        V = V + np.maximum(extra_var, 0)
    W = np.where(V > 0, 1.0 / np.where(V > 0, V, 1), 0.0)
    last = None
    for it in range(max_iter):
        mu = model.mu(p)
        r = data - mu
        chi2 = float((W * r * r).sum() + (prec * (p - centre) ** 2).sum())
        J = model.jacobian(p)[:, free]
        H = J.T @ (W[:, None] * J) + np.diag(prec[free])
        g = J.T @ (W * r) - prec[free] * (p[free] - centre[free])
        step = np.linalg.solve(H, g)
        lam = 1.0
        c2 = chi2
        trial = p.copy()
        while lam > 1e-4:
            trial = p.copy(); trial[free] += lam * step
            mu_t = model.mu(trial)
            if np.all(np.isfinite(mu_t)):
                c2 = float((W * (data - mu_t) ** 2).sum() + (prec * (trial - centre) ** 2).sum())
                if c2 <= chi2 + 1e-12:
                    break
            lam *= 0.5
        p = trial
        if last is not None and abs(last - c2) < tol * max(1.0, c2):
            chi2 = c2
            break
        last = c2
    mu = model.mu(p)
    J = model.jacobian(p)[:, free]
    H = J.T @ (W[:, None] * J) + np.diag(prec[free])
    cov = np.full((model.n, model.n), np.nan)
    cov[np.ix_(free, free)] = np.linalg.inv(H)
    chi2 = float((W * (data - mu) ** 2).sum())
    return p, cov, chi2, it + 1


def pooled_eps_from_trex_config(path) -> np.ndarray:
    """Historical pooled AntiSF coefficients (one vector per flavour/pT) -> eps[2,f,k,rank]."""
    import re
    txt = open(path).read()
    eps = np.zeros((2, 3, 4, 6))
    pts = ("20_40", "40_60", "60_140", "140_400")
    wps = ("90", "85", "77", "70", "65")
    for f, fl in enumerate("lcb"):
        for k, pt in enumerate(pts):
            m = re.search(rf"NormFactor: AntiSF{fl}_{pt}\n(?:  .*\n)*?  Expression: (.*)", txt)
            if not m:
                raise KeyError(f"AntiSF{fl}_{pt} expression missing in {path}")
            expr = m.group(1)
            row = [float(re.search(rf"SF{fl}_pcbt{wp}_{pt}\*([0-9.eE+-]+)", expr).group(1)) for wp in wps]
            den = float(re.search(r"\)\)/\(([0-9.eE+-]+)\)", expr).group(1))
            eps[:, f, k, 0] = den
            eps[:, f, k, 1:] = row
    if not np.allclose(eps.sum(-1), 1.0, atol=1e-6):
        raise ValueError(f"pooled vectors do not sum to one: {eps.sum(-1)}")
    return eps


def profiled_summary(model: WModel, I: np.ndarray):
    cov = np.linalg.pinv(I, rcond=1e-14)
    sig = np.sqrt(np.clip(np.diag(cov), 0, None))
    ev = np.linalg.eigvalsh(I / np.sqrt(np.outer(np.diag(I), np.diag(I))))
    return cov, sig, ev


# --------------------------------------------------------------------------
# truth targets
# --------------------------------------------------------------------------
def truth_targets(nom: WModel, alt_t: np.ndarray, eps_l_alt, eps_h_alt,
                  pretag_nom: np.ndarray, pretag_alt: np.ndarray):
    """Oracle non-SF parameter values and direct W-role SF responses for the alternative."""
    eps_alt = role_efficiencies(alt_t)
    r_role = eps_alt / nom.eps                             # role,f,k,rank
    # combined W response: pool both roles weighted by nominal yields
    num = np.zeros((3, 4, 6)); den = np.zeros((3, 4, 6))
    lcl = alt_t[..., list(LCL), :, :].sum(axis=(0, 3, 4, 5, 7, 8))
    tot = lcl.sum(-1)
    f_alt = np.where(tot > 0, (lcl[..., 1] + lcl[..., 2]) / np.where(tot > 0, tot, 1), 0.5)
    theta_ij = np.log(f_alt / (1 - f_alt)) - np.log(nom.f1c / (1 - nom.f1c))
    w = nom.t[..., list(LCL), :, :].sum(axis=(0, 3, 4, 5, 6, 7, 8))
    theta_global = float((theta_ij * w).sum() / w.sum())
    rate = {}
    for a, k in enumerate(nom.kind):
        if k[0] == "rate":
            rate[a] = float(pretag_alt[k[2], k[3], list(k[1])].sum()
                            / pretag_nom[k[2], k[3], list(k[1])].sum())
    kappa = {}
    for a, k in enumerate(nom.kind):
        if k[0] == "kappa":
            kappa[a] = float((eps_l_alt if k[1] == "L" else eps_h_alt)[k[2]]
                             / (nom.eps_l if k[1] == "L" else nom.eps_h)[k[2]])
    pooled_alt = np.zeros((3, 4, 6)); pooled_nom = np.zeros((3, 4, 6))
    for t, out in ((alt_t, pooled_alt), (nom.t, pooled_nom)):
        for pidx, (f1, f2) in enumerate(PAIR_FLAV):
            x = t[..., pidx, :, :].sum(axis=(-1, -2, 5))
            out[f1] += x.sum(axis=(0, 2, 4))
            out[f2] += x.sum(axis=(0, 1, 3))
    r_pooled = (pooled_alt / pooled_alt.sum(-1, keepdims=True)) / (pooled_nom / pooled_nom.sum(-1, keepdims=True))
    return r_role, r_pooled, theta_global, theta_ij, rate, kappa


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--configs", nargs="*", default=None)
    args = ap.parse_args()
    raise SystemExit("use run_wprobe_study.py")


if __name__ == "__main__":
    main()
