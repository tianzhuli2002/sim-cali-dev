"""Exact numpy clone of a saved HistFactory combined likelihood.

nu_b = gamma_b * sum_s T_sb * prod_k f_ks(theta)
NLL  = sum_b [nu_b - n_b log nu_b] + sum_g [(nom_g-gamma_g)^2/(2 sigma_g^2) + log Z_g(gamma_g)]
Z_g  = Phi((hi-gamma)/sigma) - Phi((lo-gamma)/sigma), the RooGaussian normalisation over the
       bounded global observable.

Built only from extract_ws.py dumps, and validated against RooFit in validate_clone.py.
Bin order is channel order then bin order; `obs` can be replaced freely (pseudo-data, toys).
"""
import pickle, re
import numpy as np
from scipy.special import ndtr, xlogy

class Clone:
    def __init__(self, path_or_dump, use_truncation=True, tau=None):
        d = pickle.load(open(path_or_dump, 'rb')) if isinstance(path_or_dump, str) else path_or_dump
        self.d = d
        self.fit = d['fit']
        self.use_truncation = use_truncation
        self.names = list(d['fit']['names'])
        self.pidx = {n: i for i, n in enumerate(self.names)}
        self.isgamma = np.array([n.startswith('gamma_stat') for n in self.names])
        self.ng = np.where(~self.isgamma)[0]          # non-gamma parameter indices
        self.ngpos = -np.ones(len(self.names), int); self.ngpos[self.ng] = np.arange(len(self.ng))
        self.lo = np.array([d['params'][n]['lo'] for n in self.names]); self.hi = np.array([d['params'][n]['hi'] for n in self.names])
        self.theta_fit = np.array(d['fit']['val'], float)
        # Gaussian NormFactor constraints are added by TREx at fit time and are NOT in the workspace
        self.tau2 = np.zeros(len(self.names)); self.tau_mean = np.ones(len(self.names))
        for n_, t_ in (tau or {}).items():
            if n_ in self.pidx:
                self.tau2[self.pidx[n_]] = float(t_)**2
        self.tau2_ng = self.tau2[self.ng]
        self.constvals = {k: v for k, v in d['fit']['const'].items()}
        # bins
        self.chan_names, self.chan_of_bin, self.bin_of_bin, gam, self.obs = [], [], [], [], []
        self.chan_slices = {}
        k = 0
        for c in d['channels']:
            nb = len(c['edges']) - 1
            self.chan_slices[c['name']] = (k, k + nb); k += nb
            self.chan_names.append(c['name'])
            self.chan_of_bin += [c['name']] * nb
            self.bin_of_bin += list(range(nb))
            gam += c['gammas']
            self.obs += list(c['obs'])
        self.nb = k
        self.obs = np.array(self.obs, float)
        self.gamma_names = gam
        self.fam = np.array([0 if c.startswith('B_ENH') else 1 if c.startswith('CL_') else 2 for c in self.chan_of_bin])
        self.g_param = np.array([self.pidx.get(g, -1) for g in gam])    # -1: gamma held constant
        self.g_const = np.array([self.constvals.get(g, 1.) if self.pidx.get(g, -1) < 0 else 1. for g in gam])
        self.sigma = np.array([d['constraints'][g]['sigma'] for g in gam])
        self.nom = np.array([d['constraints'][g]['nom'] for g in gam])
        self.nomlo = np.array([d['constraints'][g]['nom_lo'] for g in gam]); self.nomhi = np.array([d['constraints'][g]['nom_hi'] for g in gam])
        # factors
        fkeys, fidx = [], {}
        def key(t):
            if t not in fidx:
                fidx[t] = len(fkeys); fkeys.append(t)
            return fidx[t]
        self.s_name, self.s_chan = [], []
        ent_s, ent_b, ent_T, flat, offs = [], [], [], [], []
        k = 0; ns = 0
        for c in d['channels']:
            b0 = self.chan_slices[c['name']][0]
            for s in c['samples']:
                eps = 1.
                offs.append(len(flat))
                for typ, v in s['factors']:
                    if typ == 'c':
                        eps *= v
                    else:
                        flat.append(key((typ, v)))
                for i, t in enumerate(s['T']):
                    if t != 0.:
                        ent_s.append(ns); ent_b.append(b0 + i); ent_T.append(t * eps)
                self.s_name.append(s['name']); self.s_chan.append(c['name'])
                ns += 1
        self.ns = ns
        self.flat = np.array(flat); self.offs = np.array(offs)
        self.ent_s, self.ent_b, self.ent_T = np.array(ent_s), np.array(ent_b), np.array(ent_T, float)
        self.fkeys = fkeys
        # variables and formulas
        self.nf = len(fkeys)
        self.f_var = np.array([self.pidx.get(v, -1) if t == 'v' else -1 for t, v in fkeys])
        self.f_const = np.array([self.constvals.get(v, np.nan) if t == 'v' and self.pidx.get(v, -1) < 0 else 1. for t, v in fkeys])
        if np.isnan(self.f_const).any():
            raise RuntimeError('Unresolved constant variable')
        self.formulas = []
        for k, (t, v) in enumerate(fkeys):
            if t != 'f':
                continue
            f = d['formulas'][v]
            ex = f['expr'].replace('^', '**')
            deps = f['deps']
            code = compile(ex, v, 'eval')
            def fun(*a, _c=code, _d=tuple(deps)):
                return eval(_c, {'__builtins__': {}}, dict(zip(_d, a)))
            def dfun(*a, _f=fun):
                # complex-step derivative: exact to machine precision for these rational formulas
                out = []
                for i in range(len(a)):
                    b = [complex(x) for x in a]; b[i] += 1e-30j
                    out.append(_f(*b).imag / 1e-30)
                return out
            cvals = [self.constvals.get(x, np.nan) for x in deps]
            self.formulas.append((k, np.array([self.pidx.get(x, -1) for x in deps]), np.array(cvals), fun, dfun))
        # sample <-> factor sparse map
        fac_s = np.repeat(np.arange(ns), np.diff(np.append(self.offs, len(self.flat))))
        self.fac_s = fac_s
        # non-gamma parameter dependency of each factor, filled on evaluation
        self._fp = [(k, self.f_var[k]) for k in range(self.nf) if self.f_var[k] >= 0]

    # ---- evaluation
    def factors(self, th):
        v = self.f_const.copy()
        m = self.f_var >= 0
        v[m] = th[self.f_var[m]]
        for k, idx, cv, fun, _ in self.formulas:
            a = np.where(idx >= 0, th[np.maximum(idx, 0)], cv)
            v[k] = fun(*a)
        return v
    def sample_prod(self, fv):
        return np.multiply.reduceat(fv[self.flat], self.offs)
    def gammas(self, th):
        return np.where(self.g_param >= 0, th[np.maximum(self.g_param, 0)], self.g_const)
    def nu_tilde(self, th):
        """Expected counts without gamma, and the per-entry yields."""
        p = self.sample_prod(self.factors(th))
        w = self.ent_T * p[self.ent_s]
        return np.bincount(self.ent_b, weights=w, minlength=self.nb), w
    def nu(self, th):
        return self.nu_tilde(th)[0] * self.gammas(th)
    def cons(self, g, nom=None):
        """Constraint value, gradient, curvature for gamma array (full bin length)."""
        nom = self.nom if nom is None else nom
        s = self.sigma; dx = (g - nom) / s
        val = .5 * dx**2; d1 = dx / s; d2 = 1. / s**2
        if self.use_truncation:
            a, b = (self.nomhi - g) / s, (self.nomlo - g) / s
            z = ndtr(a) - ndtr(b)
            pa, pb = np.exp(-.5 * a**2) / np.sqrt(2 * np.pi), np.exp(-.5 * b**2) / np.sqrt(2 * np.pi)
            z = np.maximum(z, 1e-300)
            val = val + np.log(z)
            dz = (-pa + pb) / s
            d2z = (-a * pa + b * pb) / s**2
            d1 = d1 + dz / z
            d2 = d2 + d2z / z - (dz / z)**2
        return val, d1, d2
    def nll(self, th, obs=None, nom=None):
        n = self.obs if obs is None else obs
        nu = self.nu(th)
        g = self.gammas(th); fl = self.g_param >= 0
        return (nu - xlogy(n, nu)).sum() + self.cons(g, nom)[0][fl].sum() + .5 * (self.tau2 * (th - self.tau_mean)**2).sum()
    # ---- derivatives
    def _dlogp(self, th, fv):
        """Sparse d log p_s / d theta_j for non-gamma j as (s, j, v) triplets, summed on assembly."""
        S, Jn, V = [], [], []
        # direct variables
        m = (self.f_var[self.flat] >= 0)
        fac = self.flat[m]; s = self.fac_s[m]
        S.append(s); Jn.append(self.ngpos[self.f_var[fac]]); V.append(1. / fv[fac])
        # formulas
        fpos = {k: (idx, cv, dfun) for k, idx, cv, _, dfun in self.formulas}
        for pos in np.where(self.f_var[self.flat] < 0)[0]:
            k = self.flat[pos]
            if k not in fpos:
                continue
            idx, cv, dfun = fpos[k]
            a = np.where(idx >= 0, th[np.maximum(idx, 0)], cv)
            dv = dfun(*a)
            for i, dd in zip(idx, dv):
                if i >= 0:
                    S.append(np.array([self.fac_s[pos]])); Jn.append(np.array([self.ngpos[i]])); V.append(np.array([dd / fv[k]]))
        return np.concatenate(S), np.concatenate(Jn), np.concatenate(V)
    def jac_ng(self, th):
        """d nu_tilde / d theta_ng (gamma excluded) as a dense bins x n_ng matrix."""
        fv = self.factors(th); p = self.sample_prod(fv)
        S, Jn, V = self._dlogp(th, fv)
        import scipy.sparse as sps
        L = sps.csr_matrix((V, (S, Jn)), shape=(self.ns, len(self.ng)))
        Y = sps.csr_matrix((self.ent_T * p[self.ent_s], (self.ent_b, self.ent_s)), shape=(self.nb, self.ns))
        return (Y @ L).toarray()
    def grad_hess(self, th, obs=None, nom=None, full_hess=False):
        n = self.obs if obs is None else obs
        nt, _ = self.nu_tilde(th)
        g = self.gammas(th); nu = nt * g
        Jt = self.jac_ng(th)
        pos = nu > 0
        r = np.ones(self.nb); r[pos] = 1. - n[pos] / nu[pos]        # n=0, nu=0 bins contribute 0 to d/dnu*0
        gr_ng = Jt.T @ (g * r) + self.tau2_ng * (th[self.ng] - self.tau_mean[self.ng])
        fl = self.g_param >= 0
        cv, c1, c2 = self.cons(g, nom)
        gr_g = np.where(fl, nt * r + c1, 0.)
        w = np.zeros(self.nb); w[pos] = n[pos] / nu[pos]**2
        A = (Jt.T * (w * g**2)) @ Jt + np.diag(self.tau2_ng)
        Dg = np.where(fl, w * nt**2 + c2, 1.)
        return gr_ng, gr_g, A, Jt, Dg, nt, g, fl
    def _bin_nll(self, g, nt, n, nom):
        """Per-bin conditional NLL of the gamma (Poisson term + truncated-Gaussian constraint)."""
        return nt * g - xlogy(n, np.maximum(g, 1e-300) * np.where(nt > 0, nt, 1.)) + self.cons(g, nom)[0]

    def solve_gammas(self, th, n, nom=None):
        """Conditional optimum of every floating gamma given the other parameters.

        Closed-form Gaussian start, then Newton steps on the truncated-Gaussian objective that are accepted only if
        they lower that bin's own conditional NLL (bisection back-tracking). The earlier version took four unguarded
        steps; in bins with relative MC error sigma >~ 1 and n < 1 a step overshot and the gamma was clipped to 1e-9
        although its conditional optimum is near 1."""
        th = th.copy(); fl = self.g_param >= 0; pi = self.g_param[fl]
        nom_ = self.nom if nom is None else nom
        nt, _ = self.nu_tilde(th)
        s2 = self.sigma**2
        b = s2 * nt - nom_
        g = (-b + np.sqrt(b**2 + 4 * s2 * n)) / 2
        lo = np.full(self.nb, 1e-9); hi = np.full(self.nb, 10.)
        lo[fl] = np.where(n[fl] > 0, np.maximum(self.lo[pi], 1e-9), self.lo[pi]); hi[fl] = self.hi[pi]
        lo_c = np.maximum(lo, 1e-12)
        g = np.clip(g, lo_c, hi)
        f = self._bin_nll(g, nt, n, nom_)
        for _ in range(40):
            _, c1, c2 = self.cons(g, nom_)
            d1 = nt - n / g + c1; d2 = n / g**2 + c2
            step = np.where(d2 > 0, -d1 / np.maximum(d2, 1e-300), -np.sign(d1) * 0.25 * g)
            new = np.clip(g + step, lo_c, hi); fn = self._bin_nll(new, nt, n, nom_)
            for _k in range(30):
                worse = fn > f
                if not worse.any():
                    break
                new = np.where(worse, 0.5 * (g + new), new); fn = np.where(worse, self._bin_nll(new, nt, n, nom_), fn)
            acc = fn <= f
            moved = np.abs(np.where(acc, new, g) - g)
            g = np.where(acc, new, g); f = np.where(acc, fn, f)
            if moved[fl].max(initial=0.) < 1e-13:
                break
        th[pi] = g[fl]
        return th
    def minimise(self, th0=None, obs=None, nom=None, maxit=300, tol=1e-8, verbose=False, fixed=None, step_guard=True):
        """Newton on the gamma-profiled NLL. `fixed`: full parameter indices held at th0."""
        n = self.obs if obs is None else obs
        th = self.solve_gammas(self.theta_fit if th0 is None else th0, n, nom)
        fixed_pos = np.array(sorted(self.ngpos[list(fixed)]), int) if fixed is not None and len(fixed) else np.array([], int)
        free_pos = np.setdiff1d(np.arange(len(self.ng)), fixed_pos)
        lam = 1e-7
        f = self.nll(th, n, nom)
        edm = np.inf
        for it in range(maxit):
            gn, gg, A, Jt, Dg, nt, g, fl = self.grad_hess(th, n, nom)
            atb = fl & ((g >= self.hi[np.maximum(self.g_param, 0)] - 1e-10) | (g <= np.maximum(self.lo[np.maximum(self.g_param, 0)], 1e-9) + 1e-10))
            act = fl & ~atb
            B = Jt[act]
            D = Dg[act]
            Sch = A - (B.T / D) @ B
            Sch = Sch[np.ix_(free_pos, free_pos)]; rhs = gn[free_pos]
            ok = False
            for _ in range(40):
                M = Sch + lam * np.diag(np.maximum(np.diag(Sch), 1e-9))
                try:
                    dp = -np.linalg.solve(M, rhs)
                except np.linalg.LinAlgError:
                    lam = max(lam, 1e-8) * 10; continue
                new = th.copy()
                new[self.ng[free_pos]] = np.clip(th[self.ng[free_pos]] + dp, self.lo[self.ng[free_pos]], self.hi[self.ng[free_pos]])
                new = self.solve_gammas(new, n, nom)
                nu = self.nu(new)
                if ((nu > 0) | (n == 0)).all():
                    fn = self.nll(new, n, nom)
                    if fn <= f + 1e-7:
                        ok = True; break
                lam = max(lam, 1e-8) * 10
            if not ok:
                break
            df = f - fn
            th, f = new, fn; lam = max(lam / 10, 1e-10)
            edm = .5 * abs(rhs @ dp)
            if verbose:
                print(it, f, df, edm, lam, flush=True)
            if edm < tol and df < 1e-5:
                break
        return th, f, dict(iters=it + 1, edm=float(edm))
    def covariance(self, th, obs=None, nom=None, return_info=False):
        """Inverse Hessian on non-gamma parameters, gammas profiled. Includes the exact second-derivative term."""
        n = self.obs if obs is None else obs
        H = self.hessian_ng(th, n, nom)
        return np.linalg.inv(H)
    def profiled_grad(self, x, n, nom, th_ref):
        """Gradient on non-gamma parameters with gammas re-solved for each x."""
        th = th_ref.copy(); th[self.ng] = x
        th = self.solve_gammas(th, n, nom)
        g = self.gammas(th); nt, _ = self.nu_tilde(th); nu = nt * g
        r = np.ones(self.nb); pos = nu > 0; r[pos] = 1 - n[pos] / nu[pos]
        return self.jac_ng(th).T @ (g * r) + self.tau2_ng * (th[self.ng] - self.tau_mean[self.ng]), th
    def hessian_ng(self, th, n=None, nom=None, eps=1e-5):
        """Second derivative of the profile NLL in non-gamma parameters, central differences of the analytic gradient."""
        n = self.obs if n is None else n
        x0 = th[self.ng].copy()
        H = np.zeros((len(x0), len(x0)))
        for i in range(len(x0)):
            h = eps * max(abs(x0[i]), 1e-3)
            x = x0.copy(); x[i] += h; gp, _ = self.profiled_grad(x, n, nom, th)
            x[i] -= 2 * h; gm, _ = self.profiled_grad(x, n, nom, th)
            H[:, i] = (gp - gm) / (2 * h)
        return .5 * (H + H.T)

class _NoSlices:
    """Stands in for chan_slices on a merged clone, so that fine-bin slices cannot be applied to merged bins."""
    def _fail(self, *a, **k):
        raise AttributeError('merged clone: chan_slices are fine-bin slices; use chan_bins (merged-bin indices) or chan_of_bin')
    __getitem__ = __iter__ = __contains__ = items = keys = values = get = _fail

def merged(M, label, thr=0.02):
    """Copy of a clone with bins merged. label(chan, bin) -> hashable group or None to keep the bin.

    Parameters keep their positions: a merged bin uses the gamma of one member, its sigma is the
    quadrature sum of the member absolute MC errors, and the 2% threshold is reapplied. Member gammas
    no longer referenced are simply unused.
    """
    import copy
    C = copy.copy(M)
    groups, newb, g_of = {}, [], []
    mp = np.zeros(M.nb, int)
    for b in range(M.nb):
        l = label(M.chan_of_bin[b], M.bin_of_bin[b])
        key = ('k', b) if l is None else ('g', l)
        if key not in groups:
            groups[key] = len(groups); g_of.append([])
        mp[b] = groups[key]; g_of[groups[key]].append(b)
    nb = len(g_of)
    C.nb = nb; C.mp = mp; C.g_of = g_of
    C.ent_b = mp[M.ent_b]
    S = np.bincount(M.ent_b, weights=M.ent_T, minlength=M.nb)
    C.g_param = np.zeros(nb, int); C.g_const = np.ones(nb); C.sigma = np.zeros(nb); C.nom = np.ones(nb)
    C.nomlo = np.zeros(nb); C.nomhi = np.full(nb, 10.); C.fam = np.zeros(nb, int); C.chan_of_bin = [None] * nb; C.bin_of_bin = [0] * nb
    C.hi = M.hi.copy(); C.lo = M.lo.copy()
    for i, mem in enumerate(g_of):
        mem = np.array(mem); tot = S[mem].sum()
        sig = np.sqrt(((M.sigma[mem] * S[mem])**2).sum()) / tot if tot > 0 else M.sigma[mem[0]]
        C.sigma[i] = sig; C.fam[i] = M.fam[mem[0]]; C.chan_of_bin[i] = M.chan_of_bin[mem[0]]
        fl = M.g_param[mem]
        if sig >= thr and (fl >= 0).any():
            p = fl[fl >= 0][0]; C.g_param[i] = p; C.hi[p] = max(1 + 5 * sig, 1.0001)
        else:
            C.g_param[i] = -1
    C.obs = np.bincount(mp, weights=M.obs, minlength=nb)
    # Merged bins are not contiguous and may span channels: the fine (a, b) slices mean nothing here.
    # chan_bins[c] lists the merged bins fed by channel c; a merged bin belongs to chan_of_bin of its first member.
    C.chan_bins = {c: np.unique(mp[a:b]) for c, (a, b) in M.chan_slices.items()}
    C.chan_slices = _NoSlices()
    return C

def map_obs(C, n):
    return np.bincount(C.mp, weights=n, minlength=C.nb)

def fast_cov(C, th):
    """Covariance on non-gamma parameters from J J^T / (nu + sigma^2 nu^2), agrees with the numerical Hessian to ~0.1% in median."""
    Jt = C.jac_ng(th); nt, _ = C.nu_tilde(th); g = C.gammas(th); nu = nt * g
    J = Jt * g[:, None]
    s2 = np.where(C.g_param >= 0, C.sigma**2, 0.)
    v = nu + s2 * nu**2
    w = np.zeros(C.nb); w[v > 0] = 1 / v[v > 0]
    I = (J.T * w) @ J + np.diag(C.tau2_ng)
    d = np.sqrt(np.maximum(np.diag(I), 1e-300))
    return np.linalg.pinv(I / np.outer(d, d), rcond=1e-11, hermitian=True) / np.outer(d, d)

def all_gammas(M, threshold=0.):
    """Copy of a clone in which every bin with sigma >= threshold has a floating gamma (the workspace has them as constants)."""
    import copy
    C = copy.copy(M)
    C.names = list(M.names); C.pidx = dict(M.pidx); C.g_param = M.g_param.copy()
    add = [b for b in range(M.nb) if M.g_param[b] < 0 and M.sigma[b] >= threshold and np.isfinite(M.sigma[b]) and M.sigma[b] > 0]
    n0 = len(C.names)
    for k, b in enumerate(add):
        nm = M.gamma_names[b]; C.names.append(nm); C.pidx[nm] = n0 + k; C.g_param[b] = n0 + k
    m = len(add)
    C.isgamma = np.append(M.isgamma, np.ones(m, bool))
    C.lo = np.append(M.lo, np.zeros(m)); C.hi = np.append(M.hi, 1 + 5 * M.sigma[add])
    C.theta_fit = np.append(M.theta_fit, np.ones(m)); C.tau2 = np.append(M.tau2, np.zeros(m)); C.tau_mean = np.append(M.tau_mean, np.ones(m))
    C.ngpos = np.append(M.ngpos, -np.ones(m, int))
    return C
