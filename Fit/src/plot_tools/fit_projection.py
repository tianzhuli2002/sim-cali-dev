"""Linear projections of the exact fitted prediction of a fit (`plotdistributions fit --figures export`).

The likelihood is a product of factors per sample: the expected yield of one entry e (one sample in one likelihood
bin b) is Y_e = T_e p_s(theta) gamma_b(theta). `NativePrediction` stores Y_e and its gradient dY_e/dtheta in the full
parameter basis (MC-stat gammas included) at the prefit and postfit points, with the observed counts, the saved fit
covariance and the prior widths, so that any linear projection of the fitted prediction

    Y_k = sum_e W_ke Y_e,     V_k = (W G) V (W G)^T

is exact without re-reading the workspace. A projection is a set of display components, each a sparse K x n_entries
weight matrix; the observed counts follow the bin-level multiplicity matrix A (K x n_bins), whose data covariance is
A diag(n) A^T (each likelihood bin is an independent Poisson count). Exact aggregates (PCBT sums, conditional
children, SV states), event-to-jet projections of the W-pair regions (an event whose two probes share a displayed bin
counts twice, so its variance counts four times) and conditional fine-template projections (weights K_aci inside one
native bin and component) are all of this form.

Prefit bands follow plotdistributions: only constrained parameters (Gaussian priors, MC-stat gammas) contribute,
free parameters have no prior width. Postfit bands use the saved full covariance of the fit result. The stage
"sf_only" is the prefit point with only the fitted flavour SFs (and through them the derived 100-90 AntiSFs) at their
postfit values; its band propagates the fit covariance of the SFs alone.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import scipy.sparse as sps

STAGES = ("prefit", "postfit")
SF_PREFIX = ("SFb_", "SFc_", "SFl_")


@dataclass
class NativePrediction:
    params: list                      # parameter names (full basis)
    covariance: np.ndarray            # postfit covariance (full basis)
    prior: np.ndarray                 # prior variance per parameter (0: free)
    obs: np.ndarray                   # observed count per likelihood bin
    bin_region: np.ndarray            # region index per likelihood bin
    bin_local: np.ndarray             # bin index inside its region
    regions: list                     # dicts: name, family, pt, pcbt, child, labels or edges, xlabel
    ent_bin: np.ndarray               # likelihood bin of each entry
    ent_comp: np.ndarray              # component (truth flavour or ordered W pair) of each entry
    templates: np.ndarray = None      # T_e: the input template of each entry (every factor and gamma at 1)
    yields: dict = field(default_factory=dict)      # stage -> Y_e
    gradients: dict = field(default_factory=dict)   # stage -> csr (n_entries x n_params)
    provenance: dict = field(default_factory=dict)

    # ------------------------------------------------------------------------------------------ construction
    @classmethod
    def from_model(cls, model, points, covariance, prior, regions, meanings, provenance):
        """points: {stage: theta}; regions: list of region dicts in model.chan_names order; meanings: sample -> comp."""
        index = {r["name"]: i for i, r in enumerate(regions)}
        nb = model.nb
        bin_region = np.empty(nb, int)
        bin_local = np.empty(nb, int)
        for name, (lo, hi) in model.chan_slices.items():
            bin_region[lo:hi] = index[name]
            bin_local[lo:hi] = np.arange(hi - lo)
        comps = np.array([meanings[(model.s_chan[s], model.s_name[s])] for s in model.ent_s])
        out = cls(list(model.names), np.asarray(covariance, float), np.asarray(prior, float),
                  np.asarray(model.obs, float), bin_region, bin_local, regions, np.asarray(model.ent_b), comps,
                  np.asarray(model.ent_T, float), provenance=provenance)
        gamma_col = model.g_param[model.ent_b]
        for stage, theta in points.items():
            fv = model.factors(theta)
            p = model.sample_prod(fv)
            gammas = model.gammas(theta)
            unscaled = model.ent_T * p[model.ent_s]
            y = unscaled * gammas[model.ent_b]
            S, Jn, V = model._dlogp(theta, fv)
            L = sps.csr_matrix((V, (S, model.ng[Jn])), shape=(model.ns, len(model.names)))
            G = sps.diags(y) @ L[model.ent_s]                          # d log p_s / d theta, times Y_e
            floating = gamma_col >= 0
            Gg = sps.csr_matrix((unscaled[floating], (np.flatnonzero(floating), gamma_col[floating])),
                                shape=G.shape)
            out.yields[stage] = y
            out.gradients[stage] = (G + Gg).tocsr()
        return out

    def save(self, path: Path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        arrays = dict(covariance=self.covariance, prior=self.prior, obs=self.obs, bin_region=self.bin_region,
                      bin_local=self.bin_local, ent_bin=self.ent_bin, ent_comp=self.ent_comp.astype("U8"),
                      templates=self.templates)
        for stage in self.yields:
            G = self.gradients[stage]
            arrays.update({f"{stage}_y": self.yields[stage], f"{stage}_g_data": G.data,
                           f"{stage}_g_indices": G.indices, f"{stage}_g_indptr": G.indptr})
        np.savez_compressed(path, **arrays)
        path.with_suffix(".json").write_text(json.dumps(dict(params=self.params, regions=self.regions,
                                                             provenance=self.provenance), indent=1))

    @classmethod
    def load(cls, path: Path):
        path = Path(path)
        a = np.load(path)
        meta = json.loads(path.with_suffix(".json").read_text())
        out = cls(meta["params"], a["covariance"], a["prior"], a["obs"], a["bin_region"], a["bin_local"],
                  meta["regions"], a["ent_bin"], a["ent_comp"], a["templates"] if "templates" in a else None,
                  provenance=meta["provenance"])
        shape = (len(out.ent_bin), len(out.params))
        for stage in (*STAGES, "sf_only"):
            if f"{stage}_y" in a:
                out.yields[stage] = a[f"{stage}_y"]
                out.gradients[stage] = sps.csr_matrix((a[f"{stage}_g_data"], a[f"{stage}_g_indices"],
                                                       a[f"{stage}_g_indptr"]), shape=shape)
        return out

    # ------------------------------------------------------------------------------------------ evaluation
    def bin_totals(self, stage):
        return np.bincount(self.ent_bin, weights=self.yields[stage], minlength=len(self.obs))

    def project(self, components: dict, multiplicity, stage: str):
        """components: {display key: sparse K x n_entries}; multiplicity: sparse K x n_bins (observed counts).

        Returns dict(total, pieces, band, cov, data, data_cov): `cov` is the K x K prediction covariance (prefit:
        prior widths of constrained parameters; postfit: fit covariance), `data_cov` = A diag(n) A^T."""
        W = sum(components.values())
        y = self.yields[stage]
        WG = (W @ self.gradients[stage])
        WG = WG.toarray() if sps.issparse(WG) else np.asarray(WG)
        if stage == "sf_only":
            WG = WG * np.array([name.startswith(SF_PREFIX) for name in self.params])
        cov = (WG * self.prior) @ WG.T if stage == "prefit" else WG @ self.covariance @ WG.T
        var = np.diag(cov).copy()
        if not np.isfinite(var).all() or np.any(var < -1e-8 * np.maximum(1, np.abs(W @ y) ** 2)):
            raise ValueError(f"Invalid propagated variance: {var}")
        A = sps.csr_matrix(multiplicity)
        data = A @ self.obs
        data_cov = (A @ sps.diags(self.obs) @ A.T).toarray()
        return dict(total=np.asarray(W @ y).ravel(), pieces={k: np.asarray(C @ y).ravel()
                                                             for k, C in components.items()},
                    band=np.sqrt(np.maximum(var, 0)), cov=cov, data=np.asarray(data).ravel(), data_cov=data_cov)


class Projection:
    """Builder of a linear projection: rows (output bins) receive weighted entries per display component."""

    def __init__(self, native: NativePrediction, n_rows: int):
        self.native = native
        self.n = n_rows
        self._c = {}                          # key -> (rows, entries, weights)
        self._a = ([], [], [])                # bin-level multiplicity triplets

    def add_bins(self, row: int, bins, weight=1.0, route=None):
        """Every entry of likelihood `bins` into `row` with `weight`; route(comp) -> display key (None: skip).

        The observed counts of those bins enter the row with the same weight."""
        bins = np.atleast_1d(bins)
        route = route or (lambda comp: comp)
        mask = np.isin(self.native.ent_bin, bins)
        for e in np.flatnonzero(mask):
            key = route(self.native.ent_comp[e])
            if key is None:
                continue
            r, c, w = self._c.setdefault(key, ([], [], []))
            r.append(row); c.append(e); w.append(weight)
        a = self._a
        a[0].extend([row] * len(bins)); a[1].extend(bins); a[2].extend([weight] * len(bins))

    def add_entries(self, row, entries, weights, key):
        """Explicit entry weights (conditional projections) for display component `key`: `row` is one row or one row
        per entry; no observed counts."""
        r, c, w = self._c.setdefault(key, ([], [], []))
        r.extend(np.broadcast_to(row, len(entries)).tolist()); c.extend(entries); w.extend(weights)

    def add_split_bins(self, rows, bins, route_rows):
        """Event-to-jet projection: route_rows(comp) -> [(row, key), ...] per entry; data multiplicity per row is the
        number of times an entry of the bin is routed there (identical for all components of one bin)."""
        bins = np.atleast_1d(bins)
        for b in bins:
            ents = np.flatnonzero(self.native.ent_bin == b)
            counts = {}
            for e in ents:
                routed = route_rows(self.native.ent_comp[e])
                local = {}
                for row, key in routed:
                    r, c, w = self._c.setdefault(key, ([], [], []))
                    r.append(row); c.append(e); w.append(1.0)
                    local[row] = local.get(row, 0) + 1
                for row, m in local.items():
                    if counts.setdefault(row, m) != m:
                        raise ValueError(f"bin {b}: inconsistent multiplicity over its components")
            if not len(ents):
                continue
            for row, m in counts.items():
                self._a[0].append(row); self._a[1].append(b); self._a[2].append(float(m))

    def matrices(self):
        ne, nb = len(self.native.ent_bin), len(self.native.obs)
        comps = {k: sps.csr_matrix((w, (r, c)), shape=(self.n, ne)) for k, (r, c, w) in self._c.items()}
        A = sps.csr_matrix((self._a[2], (self._a[0], self._a[1])), shape=(self.n, nb))
        return comps, A

    def evaluate(self, stages=STAGES):
        comps, A = self.matrices()
        return {stage: self.native.project(comps, A, stage) for stage in stages}
