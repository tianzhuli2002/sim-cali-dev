"""Shared Zll inputs for the final MC->MC closure campaign.

Reuses the validated 20 Oct C×V machinery: the exact standalone Zll workspaces
(Sherpa model + one C×V mode, SFb/SFc fixed at generator truth), the linear
projector, and the relineaged per-generator truth-flavour templates.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

FIT = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT / '2026-10-22-final-mcmc-closure'
sys.path.insert(0, str(FIT / '2026-10-18-causal-physics-next/tools'))
sys.path.insert(0, str(FIT / '2026-10-20-causal-integration/tools'))
sys.path.insert(0, str(FIT / '2026-10-20-causal-integration/z'))
import analyze_zll_causal_oracles as oracle  # noqa: E402
import zll_cv_analysis as cva  # noqa: E402
from linear_projection import LinearFit  # noqa: E402

EXACT = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit')
FIT_ID = {g: f'SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_{g.lower()}_cvslall_hier3_sf65_start_1p0'
          for g in ('Powheg', 'MadGraph')}
PT_BINS = oracle.PT_BINS
WPS = ('90', '85', '77', '70', '65')
HIER3 = [r for r in oracle.REGIONS if r.kind == 'hier3']
NORMAL = [r for r in oracle.REGIONS if r.kind == 'normal']
FLAV_SAMPLE = cva.FLAV_SAMPLE


def exact_paths(gen):
    d = EXACT / f'exact_{gen.lower()}_rate_linear_root637_copy2/trex/{FIT_ID[gen]}'
    ws = d / f'RooStats/{FIT_ID[gen]}_combined_{FIT_ID[gen]}_model.root'
    fr = d / f'Fits/{FIT_ID[gen]}.root'
    for p in (ws, fr):
        if not p.exists():
            raise FileNotFoundError(p)
    return ws, fr


def channel(region, low, high):
    if region.kind == 'normal':
        return f'Zll_SCORE_{region.interval.replace("-", "_")}_{region.child}_{low}_{high}'
    return f'Zll_HIER3_{region.child}_{low}_{high}'


class ReleasedFit(LinearFit):
    """LinearFit with extra workspace parameters released at their fixed values.

    The exact fit is an optimum for its floating parameters only; a released
    parameter has a non-zero score, which `released_step` turns into the
    one-Newton-step linearised refit with everything else profiled.
    """

    def __init__(self, workspace_path, fit_path, release=()):
        super().__init__(workspace_path, fit_path)
        for name in release:
            v = self.ws.var(name)
            if not v:
                raise RuntimeError(f'cannot release {name}: absent from workspace')
            if name in self.params:
                raise RuntimeError(f'{name} already floating')
            self.params.append(name)
            self.vars.append(v)
            self.fit_values = np.append(self.fit_values, v.getVal())
            self._deps.append([ch for ch in self.channels if self.ws.pdf(f'{ch}_model').dependsOn(v)])
        self.released = list(release)

    def score(self, mu=None, J=None):
        J = self.jacobian() if J is None else J
        mu = self.mu if mu is None else mu
        return J.T @ ((self.data - mu) / np.clip(mu, 1e-12, None))

    def newton(self, J=None, mu=None, extra_precision=None):
        """One Newton step of the Poisson NLL (Fisher approximation) from the current point."""
        J = self.jacobian() if J is None else J
        mu = self.mu if mu is None else mu
        W = 1.0 / np.clip(mu, 1e-12, None)
        F = J.T @ (W[:, None] * J) + np.diag(self.constraint_curvature())
        if extra_precision is not None:
            F = F + extra_precision
        g = self.score(mu, J)
        # constrained NPs: include the Gaussian prior gradient at the current value
        cov = np.linalg.inv(F)
        return cov @ g, cov, F

    def bin_labels(self):
        out = []
        for ch in self.channels:
            for b in range(len(self.width[ch])):
                out.append((ch, b))
        return out

    def flavour_yields(self, flav):
        """Model yield per likelihood bin from samples of one truth flavour."""
        tag = f'Zll_{FLAV_SAMPLE[flav]}_jets_'
        out = np.zeros(self.nbins)
        for ch in self.channels:
            o = self.offsets[ch]
            for name, y in zip(self.samples[ch], self.mu_samples[ch]):
                if name.startswith(tag):
                    out[o:o + len(y)] += y
        return out


def load_templates():
    """T[(gen, flav, low, high, region)] = (sumw[3], sumw2[3]); B = common backgrounds."""
    return cva.load_templates()


def pseudo_flavour_vector(lf, T, B, gen, flav):
    """Pseudo-data content per likelihood bin for one truth flavour (primary + common)."""
    out = np.zeros(lf.nbins)
    for region in oracle.REGIONS:
        for low, high in PT_BINS:
            ch = channel(region, low, high)
            if ch not in lf.offsets:
                raise RuntimeError(f'missing channel {ch}')
            o = lf.offsets[ch]
            v = T[(gen, flav, low, high, region)][0] + B[(flav, low, high, region)][0]
            if len(v) != len(lf.width[ch]):
                raise RuntimeError(f'bin mismatch {ch}')
            out[o:o + len(v)] += v
    return out


def efficiency(T, B, gen, flav, low, high, regions, with_common=True):
    num = sum(T[(gen, flav, low, high, r)][0].sum() + (B[(flav, low, high, r)][0].sum() if with_common else 0)
              for r in regions)
    den = sum(T[(gen, flav, low, high, r)][0].sum() + (B[(flav, low, high, r)][0].sum() if with_common else 0)
              for r in oracle.REGIONS)
    return num / den


def interval_regions(wp):
    if wp == '65':
        return HIER3
    return [r for r in NORMAL if r.wp == wp]


def direct_truth(T, B, gen, flav, wp, low, high):
    return (efficiency(T, B, gen, flav, low, high, interval_regions(wp))
            / efficiency(T, B, 'Sherpa', flav, low, high, interval_regions(wp)))
