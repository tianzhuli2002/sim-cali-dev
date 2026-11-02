#!/usr/bin/env python3
"""Validate the linearised Zll profile against the exact corrected bounded-V fits.

The direction is (Up - Down)/2 of the Zll_CV_VLogitCommon systematic, read from each exact
candidate's TREx Histograms, applied to the matching baseline workspace and profiled with a
unit Gaussian constraint. Compared with the exact fitted amplitude and normal-WP SFl RMS.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import ROOT

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import zll_cv_analysis as z  # noqa: E402
from linear_projection import LinearFit  # noqa: E402

ROOT.gErrorIgnoreLevel = ROOT.kError
CAND = Path('/home/leet/FF/sim_cali_test/Fit/2026-10-19-causal-completion/z_v/validated_candidate/exact_fits')
SYST = 'Zll_CV_VLogitCommon'
EXACT = {'Powheg': (2.634, 0.832, 0.033), 'MadGraph': (1.047, 1.091, 0.031)}


def main():
    truth = z.oracle.load_direct_truth()
    for gen, fit_id in z.FITS.items():
        job = f'SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}'
        base = z.RUNS / fit_id / 'trex' / job
        L = LinearFit(base / 'RooStats' / f'{job}_combined_{job}_model.root', base / 'Fits' / f'{job}.root')
        hist_dir = CAND / f'closure_{gen.lower()}' / 'trex' / job / 'Histograms'
        rel = {}
        for path in sorted(hist_dir.glob('*_histos.root')):
            region = path.name[len(job) + 1:].removesuffix('_histos.root')
            f = ROOT.TFile.Open(str(path))
            for s in L.samples.get(region, []):
                stem = f'{region}/{s}'
                up = f.Get(f'{stem}/{SYST}/{region}_{s}_{SYST}_Up'); dn = f.Get(f'{stem}/{SYST}/{region}_{s}_{SYST}_Down')
                nom = f.Get(f'{stem}/nominal/{region}_{s}')
                if not (up and dn and nom):
                    continue
                a = lambda h: np.array([h.GetBinContent(i) for i in range(1, h.GetNbinsX() + 1)])
                n = a(nom)
                rel[(region, s)] = np.divide(0.5 * (a(up) - a(dn)), n, out=np.zeros_like(n), where=n != 0)
            f.Close()
        D = L.delta_mu(rel)
        dtheta, alpha, cov = L.profile(D[:, None], [1.0])
        rms, _, _ = z.closure(L, truth, gen, dtheta, cov)
        ex = EXACT[gen]
        print(f'{gen}: samples with systematic={len(rel)}; linear alpha={alpha[0]:.3f}+-{np.sqrt(cov[-1, -1]):.3f} '
              f'(exact {ex[1]:.3f}+-{ex[2]:.3f}); linear SFl RMS={rms:.3f} (exact {ex[0]:.3f})')


if __name__ == '__main__':
    main()
