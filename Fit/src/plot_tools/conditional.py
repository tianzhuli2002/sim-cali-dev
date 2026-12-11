"""Conditional projections of continuous observables inside the fitted cells (`plotdistributions conditional`).

A native entry e of the fit (one sample in one likelihood bin: fitted cell a, component c = truth flavour or ordered W
pair) is spread over the display bins j of an observable with the within-cell shape of its source parents:

    K_ej = H(cell, j) / D(cell),     Y_j(theta) = sum_e K_ej Y_e(theta),     V = (K G) C (K G)^T

cell = (fitted bin, component), D = complete source yield of the cell (every value of the observable and of the other
axes), H = the source yield in display bin j. Views restricted inside a cell keep their acceptance, and a jet-level
view of the W pairs maps every entry once per probe (sum_j K_ej = 2), so the two probes of one event stay correlated
through G. Y_e and G = dY/dtheta are the exact fitted prediction (plot_tools.fit_projection): the fitted SFs and NFs
enter only through them. The within-cell shapes are fixed, so the band propagates the fit covariance only (not the MC
statistics of the fine shapes, nor any within-cell shape uncertainty).

Sources are the merged Postprocess parents of the fitted samples (<parents>/<file stem>.root), read as the maintained
FastFrames THnSparse parents (PARENTS). A TREx sample sums several files, so the shape of an entry is the
yield-weighted mixture of its files. A mapped template product (yields x templates) takes its shape from the template
owner's parent, weighted per cell by the product's own fit-input yield (read from the fit inputs, not recomputed). A
fitted subdivision whose defining axis the parent lacks shares one source cell over its children (merged; the spread
of their fitted scaling is recorded). Before any projection the routed sources must reproduce the fit: D vs the prefit
entries, the template owner's parent vs its own fit inputs, and the routed data vs the observed counts.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
import scipy.sparse as sps

from config_tools.settings import ZLL_CVSLIGHT_THRESHOLD, ZLL_DB_THRESHOLD
from selection_catalogue import diagnostic_selection

from . import scientific_style as ss
from .distribution_render import Distribution, prefit_line, save_overlay, save_pair, save_responses, write_numbers
from .fit_projection import Projection

RANK = {"100": 1, "90": 2, "85": 3, "77": 4, "70": 5, "65": 6}         # PCBT rank axes of every parent
TRUTH = {"blep": ("light", "c", "b"), "zll": ("light", "c", "b"),         # truth axes (FastFrames bin order)
         "wprobe": ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")}
TOL = 1e-6                                     # relative source closure
NEGLIGIBLE = 0.05                              # events: largest |prefit| of an entry that may lack a source shape
BAND_LABEL = "Postfit projection unc."


@dataclass(frozen=True)
class Parent:
    """One maintained THnSparse parent (FastFramesConfig): variables in order; roles = kept axes (others summed)."""
    mc: str
    data: str
    variables: tuple
    truth: str
    roles: dict

    def path(self, mc):
        region = self.mc if mc else self.data
        return f"NOSYS/{region}/hist_nd_{'_vs_'.join(self.variables + ((self.truth,) if mc else ()))}_{region}"


_W = ("average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt", "jet_W1_HyPER_PCBT_rank",
      "jet_W2_HyPER_PCBT_rank", "probe_W1_HyPER_GN2", "probe_W2_HyPER_GN2", "probe_W1_HyPER_GN2_c_vs_light",
      "probe_W2_HyPER_GN2_c_vs_light", "probe_W1_HyPER_GN2_probability_status",
      "probe_W2_HyPER_GN2_probability_status", "probe_W_D1c", "probe_W_exact1c", "probe_W_exact1c_vs_ll",
      "probe_W_D1c_status")
_Z = ("jet1_SV_mass", "jet1_pt", "jet_Zll_probe_GN2_pcbt_rank")
# Per family the first parent present in every source file is used: the Z joint parent resolves the 65-0
# D_b x CvsLight children and carries D_b; with the CvsLight parent those children are merged.
PARENTS = {
    "blep": (Parent("ElectronCalibrationTruthParent", "ElectronCalibrationParent",
                    ("jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt", "jet_bLep_HyPER_GN2_quantile",
                     "max_W_HyPER_GN2_WP_rank", "probe_HyPER_m_lb"), "jet_bLep_HyPER_fit_flavour",
                    dict(sv=0, pt=1, pcbt=2, wmax=3, mlb=4)),),
    "wprobe": (Parent("MuonCalibrationRawGN2TruthParent", "MuonCalibrationRawGN2Parent", _W,
                      "jet_W_HyPER_ordered_fit_flavour", dict(sv=0, pt1=1, pt2=2, pcbt1=3, pcbt2=4, db1=5, db2=6)),),
    "zll": (Parent("ZllCalibrationGN2NominalPtJointTruth", "ZllCalibrationGN2NominalPtJointReco",
                   _Z + ("jet_Zll_probe_GN2_b_discriminant", "jet_Zll_probe_GN2_c_vs_light",
                         "jet_Zll_probe_GN2_probability_status"), "jet_Zll_probe_fit_flavour",
                   dict(sv=0, pt=1, pcbt=2, db=3, cvsl=4, status=5)),
            Parent("ZllCalibrationGN2NominalPtTruth", "ZllCalibrationGN2NominalPtReco",
                   _Z + ("jet_Zll_probe_GN2_c_vs_light", "jet_Zll_probe_GN2_probability_status"),
                   "jet_Zll_probe_fit_flavour", dict(sv=0, pt=1, pcbt=2, cvsl=3, status=4))),
}
CATEGORICAL = {"pcbt", "pcbt1", "pcbt2", "wmax", "status", "truth"}


# ================================================================================================ sources
def _root():
    import ROOT

    if not hasattr(ROOT, "conditional_dump"):
        ROOT.gInterpreter.Declare(r"""
        #include "THnSparse.h"
        void conditional_dump(THnSparse* h, int* coords, double* w, double* w2) {
          const int nd = h->GetNdimensions();
          std::vector<int> idx(nd);
          for (Long64_t b = 0; b < h->GetNbins(); ++b) {
            w[b] = h->GetBinContent(b, idx.data());
            w2[b] = h->GetCalculateErrors() ? h->GetBinError2(b) : w[b] * w[b];
            for (int d = 0; d < nd; ++d) coords[b * nd + d] = idx[d];
          }
        }""")
    return ROOT


def has(path, name):
    handle = _root().TFile.Open(str(path), "READ")
    try:
        return bool(handle and not handle.IsZombie() and handle.Get(name))
    finally:
        if handle:
            handle.Close()


def read(path, parent, mc):
    """Filled bins of one parent: ({role: coordinate per entry}, {role: axis edges}, w, w2). Continuous coordinates
    are the lower edge of the entry's bin (-inf underflow, the last edge for overflow), categories the bin value."""
    import array

    ROOT = _root()
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise OSError(f"Cannot read {path}")
    try:
        hist = handle.Get(parent.path(mc))
        if not hist or not hist.InheritsFrom("THnSparse"):
            raise KeyError(f"{path}: no {parent.path(mc)}")
        if mc and not hist.GetCalculateErrors():
            raise ValueError(f"{path}: {parent.mc} has no Sumw2")
        roles = dict(parent.roles, **({"truth": len(parent.variables)} if mc else {}))
        keep = sorted(roles.values())
        reduced = hist.Projection(len(keep), array.array("i", keep), "E")
        n, nd = reduced.GetNbins(), reduced.GetNdimensions()
        coords, w, w2 = np.zeros(n * nd, np.int32), np.zeros(n), np.zeros(n)
        ROOT.conditional_dump(reduced, coords, w, w2)
        coords = coords.reshape(n, nd)
        x, edges = {}, {}
        for role, index in roles.items():
            axis = reduced.GetAxis(keep.index(index))
            e = np.array([axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)])
            c = coords[:, keep.index(index)]
            if role in CATEGORICAL:
                mid = np.r_[np.nan, 0.5 * (e[:-1] + e[1:]), np.nan][c]
                x[role] = np.where(np.isfinite(mid), np.rint(mid), -99).astype(int)
            else:
                x[role], edges[role] = np.r_[-np.inf, e[:-1], e[-1]][c], e
        reduced.Delete()
    finally:
        handle.Close()
    if not (np.isfinite(w).all() and np.isfinite(w2).all()):
        raise ValueError(f"{path}: non-finite {parent.path(mc)}")
    return x, edges, w, w2


@dataclass
class Source:
    """Routed filled bins: representative native bin (-1: outside the fitted cells), component, weights, coordinates."""
    rep: np.ndarray
    comp: np.ndarray
    w: np.ndarray
    w2: np.ndarray
    x: dict
    edges: dict                  # source axis edges of every continuous coordinate

    @staticmethod
    def concat(parts):
        keys = set.intersection(*(set(p.x) for p in parts))
        return Source(*(np.concatenate([getattr(p, a) for p in parts]) for a in ("rep", "comp", "w", "w2")),
                      {k: np.concatenate([p.x[k] for p in parts]) for k in keys}, parts[0].edges)


def coordinates(family, x, edges):
    """Derived W coordinates of the pair SV code (Calibrator averageLightJetsSVMass, MeV: -1000 no SV, [0, 10000)
    both SVs at their mean mass, 10000 + m1 only W1, 20000 + m2 only W2): SV state, mean mass, single-SV jet mass."""
    if family != "wprobe":
        return x, edges
    v, e = x["sv"], edges["sv"]
    state = np.select([v < 0, v < 10000, v < 20000], [0, 3, 1], 2)
    return (dict(x, state=state, svmean=np.where(state == 3, v, np.nan),
                 svone1=np.where(state == 1, v - 10000, np.nan), svone2=np.where(state == 2, v - 20000, np.nan)),
            dict(edges, svmean=e, svone1=e - 10000, svone2=e - 20000))


# ================================================================================================ routing
def child_mask(child, x, pcbt):
    """Entries of one fitted subdivision, decoded from its maintained name and the input-contract thresholds; None
    when the parent lacks the defining axis."""
    if child in (None, "INCL"):
        return np.ones(len(x["sv"]), bool)
    if child.startswith("mLB_"):
        lo, hi = (float(v) for v in child[4:].split("_"))
        return (x["mlb"] >= lo) & (x["mlb"] < hi)
    if child.startswith("GN2"):                                     # raw D_b of the W jet in 65-0
        db = x.get("db1" if pcbt[0] == "65" else "db2")
        return None if db is None else (db < float(child[5:])) == (child[3:5] == "lt")
    high = None if "cvsl" not in x else (x["status"] == 0) & (x["cvsl"] >= ZLL_CVSLIGHT_THRESHOLD - 1e-9)
    if child.startswith("C_"):                                      # Z CvsLight; invalid scores fold into low
        if abs(float(child.rsplit("_t", 1)[1].replace("p", ".")) - ZLL_CVSLIGHT_THRESHOLD) > 1e-9:
            raise ValueError(f"{child}: CvsLight threshold differs from the input contract")
        return high if child.startswith("C_high") else ~high
    if child.startswith("RAW_"):                                    # Z 65-0: D_b, then CvsLight below it
        if "db" not in x:
            return None
        raw_high = x["db"] >= ZLL_DB_THRESHOLD - 1e-9
        return {"RAW_HIGH": raw_high, "RAW_LOW_C_HIGH": ~raw_high & high, "RAW_LOW_C_LOW": ~raw_high & ~high}[child]
    if child in ("DbL", "DbM", "DbH"):           # b-enhanced 65-0 raw D_b: no SV parent carries it (merged children)
        return None
    raise ValueError(f"Unknown fitted subdivision {child!r}")


class Cells:
    """Fitted cells of the native prediction (region metadata: family, pT, PCBT, child, binning) and the
    representative bin of merged children."""

    def __init__(self, native):
        self.native = native
        self.lookup = np.full((len(native.regions), int(native.bin_local.max()) + 1), -1)
        self.lookup[native.bin_region, native.bin_local] = np.arange(len(native.obs))
        self.rep = np.arange(len(native.obs))
        self.merged = []                                           # groups of native bins sharing one source cell

    def bins(self, family, predicate=lambda region: True):
        regions = [i for i, r in enumerate(self.native.regions) if r["family"] == family and predicate(r)]
        return np.flatnonzero(np.isin(self.native.bin_region, regions))

    @staticmethod
    def local(region, sv):
        """Fitted bin inside one region: SV-mass encoded axes (first edge -1000: No SV) by the SV coordinate; a
        one-bin count region without an SV axis holds every entry."""
        edges = np.asarray(region["binning"], float)
        if edges[0] != -1000:
            if len(edges) != 2:
                raise ValueError(f"{region['name']}: unsupported fitted axis {list(edges)}")
            return np.zeros(len(sv), int)
        k = np.searchsorted(edges, sv, side="right") - 1
        return np.where((k >= 0) & (k < len(edges) - 1), k, -1)

    def route(self, family, x, selected):
        """Representative native bin of every source entry of one family (-1: outside the fitted cells)."""
        regions = [(i, r) for i, r in enumerate(self.native.regions) if r["family"] == family]
        jets = ("1", "2") if family == "wprobe" else ("",)
        pts = (lambda r: [tuple(p) for p in r["pt"]]) if family == "wprobe" else (lambda r: [tuple(r["pt"])])
        intervals = sorted({p for _, r in regions for p in pts(r)})
        lows, highs = (np.array([p[k] for p in intervals], float) for k in (0, 1))
        columns = []
        for jet in jets:
            pt, rank = x["pt" + jet], x["pcbt" + jet]
            k = np.clip(np.searchsorted(lows, pt, side="right") - 1, 0, len(lows) - 1)
            columns += [np.where((pt >= lows[k]) & (pt < highs[k]), k, -1), np.where((rank >= 1) & (rank <= 6), rank, -1)]
        parents = {}
        for i, r in regions:
            key = tuple(v for p, c in zip(pts(r), r["pcbt"]) for v in (intervals.index(p), RANK[c]))
            parents.setdefault(key, []).append((r["child"], i))
        keys = np.stack(columns, axis=1)
        inside = np.flatnonzero(selected & (keys >= 0).all(axis=1))
        rep = np.full(len(keys), -1)
        unique, inverse = np.unique(keys[inside], axis=0, return_inverse=True)
        order = np.argsort(inverse.ravel(), kind="stable")
        bounds = np.searchsorted(inverse.ravel()[order], np.arange(len(unique) + 1))
        for u, key in enumerate(unique):
            members = parents.get(tuple(int(v) for v in key))
            if members:                                             # else not a fitted cell (e.g. W2 harder than W1)
                ent = inside[order[bounds[u]:bounds[u + 1]]]
                rep[ent] = self._children(members, {k: v[ent] for k, v in x.items()})
        return rep

    def _children(self, members, x):
        regions = [self.native.regions[i] for _, i in members]
        masks = [child_mask(child, x, r["pcbt"]) for (child, _), r in zip(members, regions)]
        n = len(x["sv"])
        if any(m is None for m in masks):                           # the parent lacks the axis: one shared cell
            if len({tuple(r["binning"]) for r in regions}) != 1:
                raise ValueError(f"cannot merge children with different binnings: {[r['name'] for r in regions]}")
            for k in range(len(regions[0]["binning"]) - 1):
                group = [int(b) for b in self.lookup[[i for _, i in members], k]]
                if group not in self.merged:
                    self.merged.append(group)
                self.rep[group] = group[0]
            masks = [np.ones(n, bool)] + [np.zeros(n, bool)] * (len(members) - 1)
        if np.any(np.sum(masks, axis=0) != 1):
            raise ValueError(f"children {[r['name'] for r in regions]} are not an exhaustive partition")
        out = np.full(n, -1)
        for (_, i), region, mask in zip(members, regions, masks):
            k = self.local(region, x["sv"][mask])
            out[np.flatnonzero(mask)] = np.where(k >= 0, self.lookup[i, np.maximum(k, 0)], -1)
        return np.where(out >= 0, self.rep[np.maximum(out, 0)], -1)


def cell_index(cells, comps, rep, comp):
    """Cell = representative native bin x component (-1: outside)."""
    names, inverse = np.unique(comp, return_inverse=True)
    code = np.array([comps.index(c) if c in comps else -1 for c in names], int)[inverse.ravel()]
    if np.any((rep >= 0) & (code < 0)):
        raise ValueError(f"source components {sorted(set(names) - set(comps))} are not fitted components")
    return np.where(rep >= 0, cells.rep[np.maximum(rep, 0)] * len(comps) + code, -1)


def build(family, cells, settings, parents_dir, files, mapped):
    """Routed MC and data sources of one family. files: {"mc": [stems], "data": [stems]} of the shape owners;
    mapped: {owner stem: {(native bin, component): fit-input yield of the mapped product}}. Returns the parent, the
    sources and, per owner of a mapped product, its own routed cell yields."""
    paths = {role: [Path(parents_dir) / f"{stem}.root" for stem in stems] for role, stems in files.items()}
    for path in paths["mc"] + paths["data"]:
        if not path.exists():
            raise FileNotFoundError(f"merged parent file {path} (Postprocess merge output) not found")
    parent = next((p for p in PARENTS[family] if all(has(path, p.path(role == "mc"))
                                                    for role in paths for path in paths[role])), None)
    if parent is None:
        raise KeyError(f"{family}: the parent files lack every maintained parent {[p.mc for p in PARENTS[family]]}")
    comps = sorted(set(cells.native.ent_comp))
    sources, owners = {}, {}
    for role in ("mc", "data"):
        parts = []
        for stem, path in zip(files[role], paths[role]):
            x, edges, w, w2 = read(path, parent, role == "mc")
            if family == "blep":                            # the fitted W anti-tag selection on the max-W rank
                token = "Base" if settings.blep.selection == "base" else settings.blep.selection
                selected = np.isin(x["wmax"], diagnostic_selection(token).ranks)
            else:
                selected = np.ones(len(w), bool)
            rep = cells.route(family, x, selected)
            truth = x.pop("truth", None)
            comp = np.array(TRUTH[family] + ("",))[np.where((truth >= 0) & (truth < len(TRUTH[family])), truth, -1)] \
                if role == "mc" else np.full(len(w), "")
            part = Source(rep, comp, w, w2, *coordinates(family, x, edges))
            if role == "mc" and stem in mapped:             # owner shape x the product's own cell yield
                cell = cell_index(cells, comps, rep, comp)
                own = np.bincount(cell[cell >= 0], w[cell >= 0], minlength=len(cells.rep) * len(comps))
                target = np.zeros_like(own)
                for (b, c), y in mapped[stem].items():
                    target[cells.rep[b] * len(comps) + comps.index(c)] += y
                if np.any((own == 0) & (np.abs(target) > NEGLIGIBLE)):
                    raise ValueError(f"{stem}: mapped cells without a template-owner yield")
                scale = np.divide(target, own, out=np.zeros_like(own), where=own != 0)
                s = np.where(cell >= 0, scale[np.maximum(cell, 0)], 0.0)
                owners[stem] = own
                part = replace(part, w=w * s, w2=w2 * s**2)
            parts.append(part)
        sources[role] = Source.concat(parts)
    return parent, sources["mc"], sources["data"], owners


# ================================================================================================ engine
@dataclass
class Conditional:
    """Within-cell shapes of one family: cell = (representative native bin, component)."""
    cells: Cells
    mc: Source
    data: Source
    skipped: list = field(default_factory=list)

    def __post_init__(self):
        native = self.cells.native
        self.comps = sorted(set(native.ent_comp))
        self.n = len(native.obs) * len(self.comps)
        self.mc_cell = cell_index(self.cells, self.comps, self.mc.rep, self.mc.comp)
        inside = self.mc_cell >= 0
        self.D = np.bincount(self.mc_cell[inside], self.mc.w[inside], minlength=self.n)
        index = {c: i for i, c in enumerate(self.comps)}
        key = native.ent_bin * len(self.comps) + np.array([index[c] for c in native.ent_comp])
        if np.any(np.bincount(key) > 1):   # a cell's shape mixes all its sources: one fitted entry per (bin, component)
            raise ValueError("several fitted samples share one (bin, component); their shapes cannot be separated")

    def entry_cells(self, native):
        return cell_index(self.cells, self.comps, native.ent_bin, native.ent_comp)

    def closure(self, bins):
        """Before any redistribution, for the cells of `bins`: (cells, D, summed input templates of the entries: every
        factor at 1, so fits with fixed SFs close too) and (representative bins, routed data, observed counts)."""
        native = self.cells.native
        fitted = np.bincount(self.entry_cells(native), native.templates, minlength=self.n)
        reps = np.unique(self.cells.rep[bins])
        cells = (reps[:, None] * len(self.comps) + np.arange(len(self.comps))).ravel()
        obs = np.bincount(self.cells.rep, native.obs, minlength=len(native.obs))
        inside = self.data.rep >= 0
        routed = np.bincount(self.data.rep[inside], self.data.w[inside], minlength=len(native.obs))
        return (cells, self.D[cells], fitted[cells]), (reps, routed[reps], obs[reps])

    def add(self, projection, bins, j, nrows, route):
        """Every native entry of `bins` into `projection` with K_ej = H(cell, j) / D(cell); j: display bin of every
        MC source entry (-1: not drawn); route(component) -> display key."""
        native = projection.native
        use = (self.mc_cell >= 0) & (j >= 0)
        H = np.bincount(self.mc_cell[use] * nrows + j[use], self.mc.w[use], minlength=self.n * nrows)
        H = H.reshape(self.n, nrows)
        entries = np.flatnonzero(np.isin(native.ent_bin, bins))
        cell = self.entry_cells(native)[entries]
        empty = self.D[cell] <= 0                                  # no source, or a signed-weight cell floored in TREx
        prefit = native.yields["prefit"][entries]
        if np.any(np.abs(prefit[empty]) > NEGLIGIBLE):
            e = entries[empty][np.argmax(np.abs(prefit[empty]))]
            raise ValueError(f"entry {e} ({native.regions[native.bin_region[native.ent_bin[e]]]['name']}, "
                             f"{native.ent_comp[e]}) has prefit {native.yields['prefit'][e]:.4g} but no source shape")
        if native is self.cells.native:                            # entries of the compared fit are not recorded
            self.skipped += [e for e in entries[empty].tolist() if e not in self.skipped]
        entries, cell = entries[~empty], cell[~empty]
        K = H[cell] / self.D[cell][:, None]
        keys = np.array([route(c) for c in native.ent_comp[entries]])
        for key in sorted(set(keys)):
            rows, cols = np.nonzero(K[keys == key])
            projection.add_entries(cols, entries[keys == key][rows], K[keys == key][rows, cols], key)

    def observed(self, parts, nrows):
        """Observed counts per display bin and their covariance: a routed data entry (one joint source cell of
        Poisson events) entering a display bin m times adds m^2 n to its variance (one W event, both probes)."""
        rows, cols = [], []
        for bins, j in parts:
            use = np.isin(self.data.rep, np.unique(self.cells.rep[bins])) & (j >= 0)
            rows.append(np.flatnonzero(use))
            cols.append(j[use])
        U = sps.csr_matrix((np.ones(sum(map(len, rows))), (np.concatenate(rows), np.concatenate(cols))),
                           shape=(len(self.data.w), nrows))
        return U.T @ self.data.w, (U.T @ sps.diags(self.data.w2) @ U).toarray()

    def spread(self, native):
        """Merged cells: weighted rms over the merged children of their postfit/prefit ratio, per component."""
        out, cell = [], self.entry_cells(native)
        y0, y1 = native.yields["prefit"], native.yields["postfit"]
        for group in self.cells.merged:
            for c in np.unique(cell[np.isin(native.ent_bin, group)]):
                e = np.flatnonzero((cell == c) & (y0 > 0))
                if len(e) > 1:
                    mean = y1[e].sum() / y0[e].sum()
                    out.append(dict(regions=[native.regions[native.bin_region[b]]["name"] for b in group],
                                    component=self.comps[c % len(self.comps)], ratio=float(mean),
                                    weighted_rms=float(np.sqrt(np.average((y1[e] / y0[e] / mean - 1) ** 2,
                                                                          weights=y0[e])))))
        return out


# ================================================================================================ observables
@dataclass(frozen=True)
class Observable:
    """One observable of one family: continuous (edges, source units) or categorical (labels). views(regions) ->
    [(stem, title, [(region predicate, coordinate, route)])]; the parts of a view add their native entries."""
    name: str
    xlabel: str
    unit: str
    views: object
    edges: tuple = ()
    labels: tuple = ()
    scale: float = 1.0           # source units -> display units
    width: float | None = None   # unequal bins: drawn per this reference width (display units)
    sv_slot: bool = False        # first bin [-1000, 0) MeV is No SV (a category, not a mass)
    log: bool = False
    responses: bool = False      # also the unit-area prefit template of every component (responses/)

    @property
    def nrows(self):
        return len(self.labels) or len(self.edges) - 1

    def index(self, value):
        """Display bin of every source entry (-1: outside); source bins nest in display bins."""
        if self.labels:
            return np.where((value >= 0) & (value < len(self.labels)), value, -1).astype(int)
        edges = np.asarray(self.edges, float)
        k = np.searchsorted(edges, value + 1e-6 * np.diff(edges).min(), side="right") - 1
        return np.where(np.isfinite(value) & (k >= 0) & (k < len(edges) - 1), k, -1)


PCBT_TEXT = {"100": "100–90", "90": "90–85", "85": "85–77", "77": "77–70", "70": "70–65", "65": "65–0"}
FAMILY = {"blep": "b-enhanced", "wprobe": "W probes", "zll": "Z+jets"}
FLAVOUR = {"l": "light", "c": "c", "b": "b"}
FLAVOUR_LABEL = {"b": "b", "c": "c", "light": "l"}
PAIR_GROUP = {pair: f"pair:{group}" for group, members in ss.PAIR_GROUPS.items() for pair in members}
PAIR_ROUTE = PAIR_GROUP.get                     # route of the W-pair views (one object: identifies them)


def per_pcbt(family, coordinate):
    """The PCBT-inclusive view and one view per fitted PCBT interval (b-enhanced, Z+jets)."""
    def views(regions):
        out = [("all", FAMILY[family], [(lambda r: True, coordinate, str)])]
        for code in sorted({r["pcbt"][0] for r in regions}, key=list(RANK).index):
            out.append((f"pcbt{code}", f"{FAMILY[family]} · PCBT {PCBT_TEXT[code]}",
                        [(lambda r, c=code: r["pcbt"][0] == c, coordinate, str)]))
        return out
    return views


def w_jets(jets, coordinate, who):
    """W-jet views, each jet (0: W1, 1: W2) with its own truth flavour: all jets and per own PCBT interval."""
    def views(regions):
        def parts(code):
            return [(lambda r, j=j: code is None or r["pcbt"][j] == code, f"{coordinate}{j + 1}",
                     lambda comp, j=j: FLAVOUR[comp[j]]) for j in jets]
        return [("all", FAMILY["wprobe"], parts(None))] + [
            (f"pcbt{code}", f"{FAMILY['wprobe']} · {who} in PCBT {PCBT_TEXT[code]}", parts(code)) for code in RANK]
    return views


def w_pairs(coordinate):
    """W-pair views (ordered pairs grouped for display): all pairs, and the pairs with a 100-90 jet (the fitted SV
    states)."""
    def views(regions):
        return [("all", FAMILY["wprobe"], [(lambda r: True, coordinate, PAIR_ROUTE)]),
                ("untagged_jet", f"{FAMILY['wprobe']} · a jet in PCBT 100–90",
                 [(lambda r: "100" in r["pcbt"], coordinate, PAIR_ROUTE)])]
    return views


PT = "$p_{\\mathrm{T}}$ [GeV]"
PT_EDGES = (*range(20, 60, 5), *range(60, 140, 10), 140, 160, 180, 200, 250, 300, 400)
SV_EDGES = (-1000, *range(0, 6001, 500))
OBSERVABLES = {
    "blep": (Observable("pt", f"b-probe jet {PT}", "events_5gev", per_pcbt("blep", "pt"), PT_EDGES, width=5, log=True),
             Observable("sv_mass", "SV mass [GeV]", "events", per_pcbt("blep", "sv"), SV_EDGES, scale=1e-3,
                        sv_slot=True, log=True, responses=True),
             Observable("mlb", "$m_{\\ell b}$ [GeV]", "events_10gev", per_pcbt("blep", "mlb"),
                        (*range(0, 160, 10), 160, 180, 200, 250, 300), width=10)),
    "wprobe": (Observable("pt", f"W-jet {PT}", "jets_5gev", w_jets((0, 1), "pt", "jets"), PT_EDGES, width=5,
                          log=True),
               Observable("pt_w1", f"W1 jet {PT}", "events_5gev", w_jets((0,), "pt", "W1"), PT_EDGES, width=5,
                          log=True),
               Observable("pt_w2", f"W2 jet {PT}", "events_5gev", w_jets((1,), "pt", "W2"), PT_EDGES, width=5,
                          log=True),
               Observable("sv_state", "W-pair SV state", "pairs", w_pairs("state"),
                          labels=("No SV", "W1 only", "W2 only", "Both"), log=True, responses=True),
               Observable("sv_mean", "Mean SV mass of the two W jets [GeV]", "pairs", w_pairs("svmean"),
                          tuple(range(0, 6001, 500)), scale=1e-3, responses=True),
               Observable("sv_single", "SV mass of the only W jet with an SV [GeV]", "jets",
                          w_jets((0, 1), "svone", "SV jets"), tuple(range(0, 6001, 500)), scale=1e-3, responses=True)),
    "zll": (Observable("pt", f"Probe-jet {PT}", "events_5gev", per_pcbt("zll", "pt"), PT_EDGES, width=5, log=True),
            Observable("sv_mass", "SV mass [GeV]", "events", per_pcbt("zll", "sv"), SV_EDGES, scale=1e-3,
                       sv_slot=True, log=True, responses=True),
            Observable("cvslight", "CvsLight", "events", per_pcbt("zll", "cvsl"),
                       tuple(round(0.1 * k, 1) for k in range(11)), log=True),
            Observable("db", "$D_b$", "events_unit", per_pcbt("zll", "db"),
                       (-6, -4, -2, -1, 0, 1, 2, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 15), width=1, log=True)),
}


# ================================================================================================ evaluation
def evaluate(cond, native, family, obs, parts, stages):
    """Projected prediction of one view on `native` (the fit, or a compared fit of the same cells)."""
    projection = Projection(native, obs.nrows)
    for predicate, coordinate, route in parts:
        cond.add(projection, cond.cells.bins(family, predicate), obs.index(cond.mc.x[coordinate]), obs.nrows, route)
    return projection.evaluate(stages)


def view(cond, native, family, obs, parts, compared=None):
    """Prefit, postfit (and compared postfit) of one view with the observed counts, as yields per display bin, and
    the selected source yields beyond the drawn bins (reported, not drawn)."""
    for _, coordinate, _ in parts:
        if coordinate not in cond.mc.x:
            raise KeyError(f"{family} {obs.name}: the parent has no {coordinate} axis")
        source = cond.mc.edges.get(coordinate, ())
        if not obs.labels and any(not np.any(np.isclose(source, e, rtol=0, atol=1e-6)) for e in obs.edges):
            raise ValueError(f"{family} {obs.name}: display edges {obs.edges} are not edges of the source axis")
    out = evaluate(cond, native, family, obs, parts, ("prefit", "postfit"))
    if compared is not None:
        out["compare"] = evaluate(cond, compared, family, obs, parts, ("postfit",))["postfit"]
    bins = [cond.cells.bins(family, predicate) for predicate, _, _ in parts]
    data, cov = cond.observed([(b, obs.index(cond.data.x[c])) for b, (_, c, _) in zip(bins, parts)], obs.nrows)
    outside = dict(observed=0.0, prediction_source=0.0)
    for b, (_, coordinate, _) in zip(bins, parts):
        for role, source in (("observed", cond.data), ("prediction_source", cond.mc)):
            value = source.x[coordinate]
            domain = ~np.isnan(value) if value.dtype.kind == "f" else value >= 0     # flows included
            beyond = np.isin(source.rep, np.unique(cond.cells.rep[b])) & domain & (obs.index(value) < 0)
            outside[role] += float(source.w[beyond].sum())
    return out, data, cov, outside


def distributions(obs, out, data, cov, display):
    """Distribution objects per stage, in yields (display=False) or in the drawn units (display=True)."""
    f = np.ones(obs.nrows)
    if display and obs.width:
        f = obs.width / (np.diff(obs.edges) * obs.scale)
    axis = dict(labels=list(obs.labels)) if obs.labels else dict(edges=np.asarray(obs.edges, float) * obs.scale)
    err = np.sqrt(np.maximum(np.diag(cov), 0))
    ds = {stage: Distribution(o["total"] * f, {k: v * f for k, v in o["pieces"].items()}, data=data * f,
                              data_err=err * f, band=o["band"] * f, unit=obs.unit, band_label=BAND_LABEL, **axis)
          for stage, o in out.items()}
    ds["prefit"].other, ds["postfit"].other = ds["postfit"].total, ds["prefit"].total
    return ds


def run(native, compared, settings, parents_dir, inputs, output, families, names, views, compare_label, formats):
    """Every requested view of every requested family: figures, CSV companions (yields per stage and component) and
    a JSON record per family with the source closure, merged cells and skipped entries."""
    if settings.tagger != "GN2v01":
        raise ValueError(f"conditional projections route the GN2v01 PCBT parents; tagger {settings.tagger} has none")
    files, mapped, owner_inputs = inputs
    drawn = 0
    for family in families:
        cells = Cells(native)
        parent, mc, data, owners = build(family, cells, settings, parents_dir, files[family], mapped)
        cond = Conditional(cells, mc, data)
        record = closure_record(cond, family, owners, owner_inputs, parent, files[family])
        folder = Path(output) / family
        folder.mkdir(parents=True, exist_ok=True)
        figures = []
        regions = [r for r in native.regions if r["family"] == family]
        for obs in OBSERVABLES[family]:
            if names and obs.name not in names:
                continue
            if any(c not in mc.x for _, _, parts in obs.views(regions) for _, c, _ in parts):
                record["unavailable"].append(f"{obs.name}: {parent.mc} lacks its axis")
                continue
            for stem, title, parts in obs.views(regions):
                if views and stem not in views:
                    continue
                stem = f"{obs.name}_{stem}"
                out, counts, cov, outside = view(cond, native, family, obs, parts, compared)
                render(obs, out, counts, cov, title, folder, stem, compare_label, formats)
                if obs.responses:
                    responses(cond, family, obs, parts, title, folder / "responses" / stem, formats)
                figures.append(dict(stem=stem, title=title, outside_drawn_range=outside))
        record.update(figures=figures, skipped_entries=[dict(region=native.regions[native.bin_region[
            native.ent_bin[e]]]["name"], component=str(native.ent_comp[e]), prefit=float(native.yields["prefit"][e]),
            postfit=float(native.yields["postfit"][e])) for e in cond.skipped], merged=cond.spread(native))
        (folder / "conditional.json").write_text(json.dumps(record, indent=1))
        drawn += len(figures)
        print(f"{family}: {len(figures)} views, parent {parent.mc}, {len(cells.merged)} merged cells, "
              f"{len(cond.skipped)} skipped entries -> {folder}")
    if not drawn:
        raise ValueError(f"no view matches --observable {sorted(names or ())} and --view {sorted(views or ())}")


def closure_record(cond, family, owners, owner_inputs, parent, files):
    """Fail unless the routed sources of one family reproduce the fit. Excepted and recorded: the samples TREx
    repaired (a non-positive bin floored, the sample rescaled to its integral), recognised by a non-positive D."""
    native, comps = cond.cells.native, len(cond.comps)
    (cells, D, fitted), (reps, routed, obs) = cond.closure(cond.cells.bins(family))
    name = lambda c: (f"{native.regions[native.bin_region[c // comps]]['name']}[{native.bin_local[c // comps]}] "
                      f"{cond.comps[c % comps]}")
    sample = native.bin_region[cells // comps] * comps + cells % comps        # (region, component)
    repaired = np.isin(sample, sample[(D <= 0) & (fitted > 0)])
    diff = np.abs(D - fitted)
    bad = (diff > TOL * np.maximum(np.abs(fitted), 1)) & ~repaired
    if bad.any():
        raise ValueError("parents do not reproduce the prefit entries: " + "; ".join(
            f"{name(cells[k])} source {D[k]:.6g} fit {fitted[k]:.6g}" for k in np.argsort(-diff * bad)[:5]))
    if not np.allclose(routed, obs, rtol=0, atol=1e-6):
        k = np.argmax(np.abs(routed - obs))
        raise ValueError(f"data parents do not reproduce the observed counts: {name(reps[k] * comps)} {routed[k]} vs "
                         f"{obs[k]}")
    ok = ~repaired
    record = dict(parent=parent.mc, data_parent=parent.data, files=files, cells=int(np.count_nonzero(fitted)),
                  worst_relative=float(np.max(diff[ok] / np.maximum(np.abs(fitted[ok]), 1), initial=0)),
                  observed=float(obs.sum()), trex_repaired=dict(cells=int(repaired.sum()),
                                                                absolute_difference=float(diff[repaired].sum())),
                  owners={}, unavailable=[])
    for stem, own in owners.items():                                # template owner's parent vs its own fit inputs
        expected = np.zeros_like(own)
        for (b, c), y in owner_inputs[stem].items():
            expected[cond.cells.rep[b] * comps + cond.comps.index(c)] += y
        off = np.abs(own - expected) / np.maximum(np.abs(expected), 1)
        if np.any(off > TOL):
            c = int(np.argmax(off))
            raise ValueError(f"{stem} parents do not reproduce its fit inputs: {name(c)} {own[c]:.6g} vs "
                             f"{expected[c]:.6g}")
        record["owners"][stem] = float(off.max())
    return record


def render(obs, out, data, cov, title, folder, stem, compare_label, formats):
    """Overlay (data, postfit stack and band, prefit), side-by-side stages, the compared fit and the CSV."""
    numbers = distributions(obs, out, data, cov, display=False)
    factor = obs.width / (np.diff(obs.edges) * obs.scale) if obs.width else np.ones(obs.nrows)
    write_numbers(folder / "numbers" / f"{stem}.csv", numbers,
                  dict(note=title, xlabel=obs.xlabel, unit=obs.unit, log=obs.log, sv_slot=obs.sv_slot,
                       display_factor=list(map(float, factor)), band_label=BAND_LABEL, compare_label=compare_label))
    ds = distributions(obs, {k: v for k, v in out.items() if k != "compare"}, data, cov, display=True)
    pre, post = ds["prefit"], ds["postfit"]
    shown = post.data[post.data > 0]
    floor = 0.05 * shown.min() if obs.log and len(shown) else None        # log axis: minority flavours stay visible
    common = dict(log=obs.log, sv_slot=obs.sv_slot, formats=formats)
    save_overlay(post, [prefit_line(pre)], title, obs.xlabel, folder / stem, min_expected=1.0, floor=floor,
                 band_label=BAND_LABEL, **common)
    save_pair(pre, post, title, obs.xlabel, folder / "prefit_postfit" / stem, "Data / pred.", **common)
    if "compare" in out:
        f = obs.width / (np.diff(obs.edges) * obs.scale) if obs.width else 1.0
        line = dict(label=compare_label, ratio_label=compare_label, color=ss.COMPARISON_COLOUR,
                    total=out["compare"]["total"] * f, band=out["compare"]["band"] * f)
        save_overlay(post, [prefit_line(pre), line], title, obs.xlabel, folder / "compare" / stem, min_expected=1.0,
                     floor=floor, band_label=BAND_LABEL, **common)


def responses(cond, family, obs, parts, title, path, formats):
    """Unit-area prefit template of every fitted component in one view: the absolute source yields of its cells are
    summed first, then normalised over the drawn bins (MC-statistical errors). b, c and light in one panel; the nine
    ordered W pairs on a 3 x 3 grid (rows W1 = l, c, b). Numbers: <path>.csv."""
    pairs = parts[0][2] is PAIR_ROUTE                       # W-pair view: the nine ordered pairs
    sums = {}
    for predicate, coordinate, route in parts:
        j = obs.index(cond.mc.x[coordinate])
        use = np.isin(cond.mc.rep, np.unique(cond.cells.rep[cond.cells.bins(family, predicate)])) & (j >= 0)
        for comp in np.unique(cond.mc.comp[use]):
            m = use & (cond.mc.comp == comp)
            key = comp if pairs else route(comp)
            sums[key] = sums.get(key, 0) + np.array([np.bincount(j[m], v[m], minlength=obs.nrows)
                                                     for v in (cond.mc.w, cond.mc.w2)])
    shapes = {}
    for key, (w, w2) in sums.items():
        if w.sum() > 0:
            p = w / w.sum()
            shapes[key] = (p, np.sqrt(np.maximum(w2 * (1 - 2 * p) + p**2 * w2.sum(), 0)) / w.sum(), w)
    curve = lambda key, colour: dict(values=shapes[key][0], err=shapes[key][1], label=key, color=colour)
    if pairs:
        order = [f + g for f in "lcb" for g in "lcb"]
        panels = [(f"W1 {k[0]}, W2 {k[1]}", [curve(k, ss.PAIR_COLOUR[k])] if k in shapes else []) for k in order]
    else:
        panels = [("", [dict(curve(k, ss.FLAVOUR_COLOUR[k]), label=FLAVOUR_LABEL[k])
                         for k in ("b", "c", "light") if k in shapes])]
    axis = dict(labels=list(obs.labels)) if obs.labels else dict(edges=np.asarray(obs.edges, float) * obs.scale)
    path.parent.mkdir(parents=True, exist_ok=True)
    save_responses(panels, obs.xlabel, "Fraction (unit area)", path, columns=3 if pairs else 1, note=title,
                   formats=formats, sv_slot=obs.sv_slot, panel_width=3.9 if pairs else 6.4, **axis)
    with open(path.with_suffix(".csv"), "w") as stream:
        stream.write("component,bin,low,high,label,fraction,error,yield\n")
        for key, (p, e, w) in shapes.items():
            for i in range(obs.nrows):
                low, high = ("", "") if obs.labels else (obs.edges[i] * obs.scale, obs.edges[i + 1] * obs.scale)
                label = obs.labels[i] if obs.labels else ""
                stream.write(f"{key},{i},{low},{high},{label},{p[i]!r},{e[i]!r},{w[i]!r}\n")
