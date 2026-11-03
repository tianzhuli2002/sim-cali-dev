#!/usr/bin/env python3
"""Rendered TREx template response and local quadratic likelihood approximation.

Reads a TREx .config (or the generated model.json), the exact template
histograms it references, all NormFactor attachments (wildcards, Regions
restrictions), Expression factors (AntiSF complements etc.), Constant factors
and Tau regularisation.  Provides mu(p), Jacobian, Fisher information with
analytically profiled per-bin Gaussian MC-stat gammas (MCstatThreshold), and an
fixed-variance quadratic Fisher-scoring fitter (not exact Poisson likelihood).

Hard failures: missing files/histograms, non-finite contents, binning that
does not align with source histogram edges, unknown NormFactor dependencies.
"""
from __future__ import annotations

import fnmatch
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import uproot


# ---------------------------------------------------------------- parsing
def parse_trex_config(path: Path) -> dict:
    blocks = {"Job": [], "Fit": [], "Region": [], "Sample": [], "NormFactor": [], "Systematic": []}
    cur = None
    for raw in Path(path).read_text().splitlines():
        line = raw.split("%")[0].rstrip()
        if not line.strip() or line.strip().startswith("#"):
            continue
        if not raw[0].isspace():
            key, _, val = line.partition(":")
            key = key.strip()
            if key not in blocks:
                raise ValueError(f"unknown TREx block type {key!r} in {path}")
            cur = {"_name": val.strip().strip('"')}
            blocks[key].append(cur)
        else:
            key, _, val = line.strip().partition(":")
            cur[key.strip()] = val.strip().strip('"')
    if blocks["Systematic"]:
        raise NotImplementedError("systematic blocks are not supported by this reimplementation")
    job = blocks["Job"][0]
    regions = [dict(b, Region=b["_name"]) for b in blocks["Region"]]
    samples = [dict(b, Sample=b["_name"]) for b in blocks["Sample"]]
    nfs = [dict(b, NormFactor=b["_name"]) for b in blocks["NormFactor"]]
    return {"job": job, "regions": regions, "samples": samples, "norm_factors": nfs}


def parse_model_json(path: Path) -> dict:
    m = json.loads(Path(path).read_text())["statistical_model"]
    return {"job": m["job"], "regions": m["regions"], "samples": m["samples"], "norm_factors": m["norm_factors"]}


def split_list(s: str) -> list[str]:
    return [x.strip() for x in str(s).split(",") if x.strip()]


# ---------------------------------------------------------------- histograms
class HistCache:
    def __init__(self, histo_path: str, virtual: dict | None = None):
        self.base = Path(histo_path)
        self.files: dict[str, uproot.ReadOnlyDirectory] = {}
        self.cache: dict[tuple[str, str], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        # virtual hybrid: {file: {"shape": file, "yield": file}}
        self.virtual = virtual or {}
        self.hybrid_log = {"children": 0, "negative_child_bins": 0, "negative_child_sumw": 0.0,
                           "max_parent_closure_residual": 0.0}

    def _raw(self, fname: str, hname: str, flow: bool):
        if fname not in self.files:
            p = self.base / f"{fname}.root"
            if not p.is_file():
                raise FileNotFoundError(p)
            self.files[fname] = uproot.open(p)
        f = self.files[fname]
        if hname not in f:
            raise KeyError(f"missing histogram {hname} in {fname}.root")
        h = f[hname]
        if not h.classname.startswith("TH1"):
            raise TypeError(f"{hname} in {fname}: class {h.classname} is not TH1")
        vals = h.values(flow=flow).astype(np.float64)
        var = h.variances(flow=flow)
        var = (vals * 0 if var is None else var).astype(np.float64)
        if not (np.all(np.isfinite(vals)) and np.all(np.isfinite(var))):
            raise ValueError(f"non-finite content in {fname}:{hname}")
        return h.axis().edges(), vals, var

    def _hybrid(self, fname: str, hname: str):
        """MG parent yield x Sherpa conditional shape (Postprocess/mapped_templates contract).

        mapped_i = S_i * Y_MG(P) / S(P);  sumw2_i = sumw2_MG(P) * mapped_i / Y_MG(P)
        (parent integrals include flow bins).  Signed Sherpa child bins are kept
        and counted, never clipped.
        """
        import sys as _sys
        _sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "Postprocess"))
        from mapped_templates import parent_path
        v = self.virtual[fname]
        parent = parent_path(hname)
        edges, s_child, _ = self._raw(v["shape"], hname, flow=True)
        _, s_par, _ = self._raw(v["shape"], parent, flow=True)
        _, y_par, w2_par = self._raw(v["yield"], parent, flow=True)
        S, Y, W2 = s_par.sum(), y_par.sum(), w2_par.sum()
        if S == 0 or Y == 0:
            raise ZeroDivisionError(f"zero hybrid parent integral for {hname} (S={S}, Y={Y})")
        mapped = s_child * (Y / S)
        var = W2 * mapped / Y
        neg = mapped < 0
        self.hybrid_log["children"] += 1
        self.hybrid_log["negative_child_bins"] += int(neg.sum())
        self.hybrid_log["negative_child_sumw"] += float(mapped[neg].sum())
        return edges, mapped[1:-1], var[1:-1]

    def get(self, fname: str, hname: str):
        key = (fname, hname)
        if key not in self.cache and fname in self.virtual:
            self.cache[key] = self._hybrid(fname, hname)
        if key not in self.cache:
            if fname not in self.files:
                p = self.base / f"{fname}.root"
                if not p.is_file():
                    raise FileNotFoundError(p)
                self.files[fname] = uproot.open(p)
            f = self.files[fname]
            if hname not in f:
                raise KeyError(f"missing histogram {hname} in {fname}.root")
            h = f[hname]
            if not h.classname.startswith("TH1"):
                raise TypeError(f"{hname} in {fname}: class {h.classname} is not TH1")
            vals = h.values(flow=False).astype(np.float64)
            var = h.variances(flow=False)
            var = (vals * 0 if var is None else var).astype(np.float64)
            edges = h.axis().edges()
            if not (np.all(np.isfinite(vals)) and np.all(np.isfinite(var))):
                raise ValueError(f"non-finite content in {fname}:{hname}")
            self.cache[key] = (edges, vals, var)
        return self.cache[key]


def rebin(edges, vals, var, target):
    idx = []
    for t in target:
        m = np.where(np.isclose(edges, t, rtol=0, atol=1e-6 * max(1.0, abs(t))))[0]
        if m.size != 1:
            raise ValueError(f"target edge {t} not an edge of source histogram ({edges[:4]}...{edges[-3:]})")
        idx.append(int(m[0]))
    v = np.array([vals[a:b].sum() for a, b in zip(idx[:-1], idx[1:])])
    w = np.array([var[a:b].sum() for a, b in zip(idx[:-1], idx[1:])])
    return v, w


# ---------------------------------------------------------------- model
_IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


@dataclass
class TrexModel:
    spec: dict
    histo_path: str | None = None
    tau_sigma: str = "inv_tau"        # 'inv_tau' sigma=1/tau ; 'inv_sqrt2tau'
    data_override: dict | None = None  # {"files": [...]} replace DATA HistoFiles
    virtual: dict | None = None        # virtual hybrid files
    skip_data: bool = False

    def __post_init__(self):
        sp = self.spec
        hp = self.histo_path or sp["job"]["HistoPath"]
        self.hc = HistCache(hp, self.virtual)
        self.extra = {}                  # pseudo-NF name -> (func(vals) -> float)
        self.mc_threshold = float(sp["job"].get("MCstatThreshold", 0.0))
        self.regions = [r["Region"] for r in sp["regions"]]
        self.edges = {r["Region"]: [float(x) for x in split_list(r["Binning"])] for r in sp["regions"]}
        self.offset = {}
        n = 0
        for r in self.regions:
            self.offset[r] = n
            n += len(self.edges[r]) - 1
        self.nbins = n
        self._load_samples()
        self._load_normfactors()

    # samples ---------------------------------------------------------------
    def _load_samples(self):
        mc, data = [], {}
        for s in self.spec["samples"]:
            regs = split_list(s["Regions"])
            if len(regs) != 1:
                raise ValueError(f"sample block {s['Sample']} spans {len(regs)} regions; expected 1")
            reg = regs[0]
            files = split_list(s["HistoFiles"])
            if s.get("Type", "").upper() == "DATA" and self.skip_data:
                continue
            if s.get("Type", "").upper() == "DATA" and self.data_override is not None:
                files = list(self.data_override["files"])
            v = np.zeros(len(self.edges[reg]) - 1)
            w = np.zeros_like(v)
            for f in files:
                e, vals, var = self.hc.get(f, s["HistoNames"])
                a, b = rebin(e, vals, var, self.edges[reg])
                v += a
                w += b
            if s.get("Type", "").upper() == "DATA":
                if reg in data:
                    raise ValueError(f"two DATA samples in region {reg}")
                data[reg] = v
            elif s.get("Type", "").upper() == "GHOST":
                continue
            else:
                mc.append({"name": s["Sample"], "region": reg, "values": v, "sumw2": w})
        self.mc = mc
        self.data_hist = data

    # normfactors -------------------------------------------------------------
    def _load_normfactors(self):
        free, derived, const, tau = [], {}, {}, {}
        bounds = {}
        for nf in self.spec["norm_factors"]:
            name = nf["NormFactor"]
            if "Expression" in nf:
                expr, _, deps = nf["Expression"].partition(":")
                # dependency list may carry RooFit ranges: name[nom,min,max]
                dep_names = re.findall(r"([A-Za-z_][A-Za-z0-9_]*)(?:\[[^\]]*\])?", deps)
                derived[name] = (expr, dep_names)
            elif str(nf.get("Constant", "")).upper() == "TRUE":
                const[name] = float(nf.get("Nominal", 1))
            else:
                free.append(name)
                bounds[name] = (float(nf.get("Min", -1e9)), float(nf.get("Max", 1e9)))
                if "Tau" in nf:
                    tau[name] = float(nf["Tau"])
        self.free = free
        self.index = {n: i for i, n in enumerate(free)}
        self.bounds = bounds
        self.const = const
        self.tau = tau
        self.derived = {}
        for name, (expr, deps) in derived.items():
            for d in deps:
                if d not in self.index and d not in self.const:
                    raise KeyError(f"Expression {name} depends on unknown parameter {d}")
            used = set(_IDENT.findall(expr))
            if not used <= set(deps):
                raise KeyError(f"Expression {name} uses undeclared {used - set(deps)}")
            code = compile(expr, name, "eval")
            self.derived[name] = (code, deps)
        # attachment: per MC sample list of NF names
        nf_specs = []
        for nf in self.spec["norm_factors"]:
            pats = split_list(nf["Samples"])
            exact = {p for p in pats if not any(ch in p for ch in "*?[")}
            wild = [re.compile(fnmatch.translate(p)) for p in pats if p not in exact]
            regs = split_list(nf["Regions"]) if "Regions" in nf else None
            nf_specs.append((nf["NormFactor"], exact, wild, regs))
        self.attach = []
        for s in self.mc:
            names = []
            for name, exact, wild, regs in nf_specs:
                if regs is not None and not any(fnmatch.fnmatchcase(s["region"], r) for r in regs):
                    continue
                if s["name"] in exact or any(w.match(s["name"]) for w in wild):
                    names.append(name)
            self.attach.append(names)
        # assemble dense arrays: sample bins into global bins
        self.sample_bins = [np.arange(self.offset[s["region"]], self.offset[s["region"]] + s["values"].size) for s in self.mc]
        tot = np.zeros(self.nbins); w2 = np.zeros(self.nbins)
        for s, b in zip(self.mc, self.sample_bins):
            tot[b] += s["values"]; w2[b] += s["sumw2"]
        self.nominal_total = tot
        self.nominal_sumw2 = w2
        rel = np.sqrt(np.clip(w2, 0, None)) / np.where(tot > 0, tot, np.inf)
        self.gamma_on = rel > self.mc_threshold
        self.data = np.zeros(self.nbins)
        for r, v in self.data_hist.items():
            self.data[self.offset[r]: self.offset[r] + v.size] = v
        self.p0 = np.array([1.0 for _ in free])
        self.n = len(free)
        self._group()

    def _group(self):
        # group samples by identical attachment list for speed
        groups: dict[tuple, list[int]] = {}
        for i, names in enumerate(self.attach):
            groups.setdefault(tuple(sorted(names)), []).append(i)
        self.groups = []
        for names, members in groups.items():
            vec = np.zeros(self.nbins)
            for i in members:
                vec[self.sample_bins[i]] += self.mc[i]["values"]
            self.groups.append((names, vec))

    def add_free(self, name: str, nominal: float):
        if name in self.index:
            raise ValueError(f"parameter {name} already exists")
        self.free.append(name)
        self.index[name] = len(self.free) - 1
        self.p0 = np.append(self.p0, nominal)
        self.n = len(self.free)

    def add_theta_mode(self, name: str = "thetaA"):
        """ll <-> lc+cl log-odds mode per W pT pair, conserving ll+lc+cl (all W regions).

        f(pair) is the nominal one-charm fraction of the ll+lc+cl parent summed over
        every W-probe region; ll scales by (1-f')/(1-f), lc and cl by f'/f with
        logit f' = logit f + theta.
        """
        pat = re.compile(r"^clenh_PCBT\w+?_PCBT\w+?_(ll|lc|cl)_(\d+_\d+)$")
        tot: dict[str, list[float]] = {}
        who: dict[int, tuple[str, str]] = {}
        for i, smp in enumerate(self.mc):
            m = pat.match(smp["name"])
            if not m:
                continue
            kind, key = m.group(1), m.group(2)
            t = tot.setdefault(key, [0.0, 0.0])
            t[0 if kind == "ll" else 1] += float(smp["values"].sum())
            who[i] = (kind, key)
        if not who:
            raise ValueError("no W ll/lc/cl samples found for theta mode")
        self.add_free(name, 0.0)
        for key, (ll, one) in tot.items():
            f = one / (ll + one)
            if not 0 < f < 1:
                raise ValueError(f"invalid one-charm fraction {f} for W pT pair {key}")
            lo = math.log(f / (1 - f))

            def fprime(v, lo=lo):
                return 1.0 / (1.0 + math.exp(-(lo + v[name])))
            self.extra[f"__theta_ll_{key}"] = (lambda v, f=f, fp=fprime: (1 - fp(v)) / (1 - f))
            self.extra[f"__theta_1c_{key}"] = (lambda v, f=f, fp=fprime: fp(v) / f)
        for i, (kind, key) in who.items():
            self.attach[i].append(f"__theta_{'ll' if kind == 'll' else '1c'}_{key}")
        self._group()
        self.theta_fractions = {k: v[1] / sum(v) for k, v in tot.items()}

    def nf_values(self, p) -> dict[str, float]:
        vals = {n: float(p[i]) for n, i in self.index.items()}
        vals.update(self.const)
        for name, (code, deps) in self.derived.items():
            vals[name] = float(eval(code, {"__builtins__": {}}, {d: vals[d] for d in deps}))
        for name, func in self.extra.items():
            vals[name] = func(vals)
        return vals

    def mu(self, p) -> np.ndarray:
        v = self.nf_values(p)
        out = np.zeros(self.nbins)
        for names, vec in self.groups:
            f = 1.0
            for n in names:
                f *= v[n]
            out += f * vec
        return out

    def jacobian(self, p, h=1e-5) -> np.ndarray:
        """Exact for multilinear factors; central differences cover Expression factors."""
        J = np.empty((self.nbins, self.n))
        for a in range(self.n):
            dp = np.zeros(self.n); dp[a] = h
            J[:, a] = (self.mu(p + dp) - self.mu(p - dp)) / (2 * h)
        return J

    def prior_precision(self) -> np.ndarray:
        pr = np.zeros(self.n)
        for n, t in self.tau.items():
            sig = 1.0 / t if self.tau_sigma == "inv_tau" else 1.0 / math.sqrt(2 * t)
            pr[self.index[n]] = 1.0 / sig**2
        return pr

    def variance(self, data, mu=None):
        """Poisson variance (data) plus analytically profiled Gaussian gamma variance."""
        mc = np.where(self.gamma_on, np.clip(self.nominal_sumw2, 0, None), 0.0)
        if mu is not None:
            # gamma scales the *current* prediction: sigma_gamma^2 * mu^2
            rel2 = mc / np.where(self.nominal_total > 0, self.nominal_total**2, np.inf)
            mc = rel2 * mu**2
        return data + mc

    def fisher(self, p=None, data=None):
        p = self.p0 if p is None else p
        mu = self.mu(p)
        data = mu if data is None else data
        V = self.variance(data, mu)
        W = np.where(V > 0, 1.0 / np.where(V > 0, V, 1), 0.0)
        J = self.jacobian(p)
        return J.T @ (W[:, None] * J) + np.diag(self.prior_precision()), J, W

    def fit(self, data, fixed=None, centre=None, max_iter=60, tol=1e-10, verbose=False, extra_var=None):
        """Minimise a fixed-variance quadratic approximation, not exact Poisson NLL.

        Historical TREx agreement is a local validation only. Do not label this
        estimator an exact shared-SF Poisson oracle.
        """
        fixed = fixed or {}
        p = self.p0.copy()
        for k, v in fixed.items():
            p[self.index[k]] = v
        free = np.array([n not in fixed for n in self.free])
        centre = self.p0 if centre is None else centre
        prec = self.prior_precision()
        V = self.variance(data)
        if extra_var is not None:
            V = V + np.clip(extra_var, 0, None)
        W = np.where(V > 0, 1.0 / np.where(V > 0, V, 1), 0.0)

        def obj(q):
            r = data - self.mu(q)
            return float((W * r * r).sum() + (prec * (q - centre) ** 2).sum())

        c_old = obj(p)
        for it in range(max_iter):
            mu = self.mu(p)
            J = self.jacobian(p)[:, free]
            H = J.T @ (W[:, None] * J) + np.diag(prec[free])
            g = J.T @ (W * (data - mu)) - prec[free] * (p[free] - centre[free])
            step = np.linalg.lstsq(H, g, rcond=None)[0]
            lam, c_new, trial = 1.0, c_old, p
            while lam > 1e-6:
                t = p.copy(); t[free] += lam * step
                c = obj(t)
                if np.isfinite(c) and c <= c_old:
                    trial, c_new = t, c
                    break
                lam *= 0.5
            p = trial
            if verbose:
                print(f"  it {it} chi2 {c_new:.6f} lam {lam:.3g}", flush=True)
            if abs(c_old - c_new) < tol * max(1.0, c_new):
                c_old = c_new
                break
            c_old = c_new
        J = self.jacobian(p)[:, free]
        H = J.T @ (W[:, None] * J) + np.diag(prec[free])
        cov = np.full((self.n, self.n), np.nan)
        cov[np.ix_(free, free)] = np.linalg.pinv(H, rcond=1e-15)
        return p, cov, c_old, it + 1


def load(path: str | Path, **kw) -> TrexModel:
    path = Path(path)
    spec = parse_model_json(path) if path.suffix == ".json" else parse_trex_config(path)
    return TrexModel(spec, **kw)
