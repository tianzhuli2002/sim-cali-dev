#!/usr/bin/env python3
"""Fail-fast audit of the corrected W-B systematic after the TREx h step.

Requires, for every W-probe sample carrying the systematic:
  * Down == nominal exactly (Down is read from the nominal HistoPath);
  * Up - nominal == (Up - Down) of the retained tt_hw_sv candidate, i.e. the ttbar-only
    W-B oracle change, so the four background HistoFiles enter Up unchanged;
and no 'Cannot find histogram' message in the h-step log.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
OLD = Path('/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt/Histograms')
OLD_SYST = 'W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT'
SYST = 'W_B_CORRECTED_ALLFILES'


def arr(h):
    return np.array([h.GetBinContent(i) for i in range(0, h.GetNbinsX() + 2)])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--histograms', type=Path, required=True)
    ap.add_argument('--job', required=True)
    ap.add_argument('--log', type=Path, required=True)
    args = ap.parse_args()
    if 'Cannot find histogram' in args.log.read_text(errors='replace'):
        sys.exit('FAIL: h-step log contains "Cannot find histogram"')
    checked = 0; worst_down = 0.0; worst_up = 0.0
    for new in sorted(args.histograms.glob('*CL_ENHANCED*_histos.root')):
        region = new.name.split(f'{args.job}_')[1].removesuffix('_histos.root')
        old = OLD / f'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_{region}_histos.root'
        fn = ROOT.TFile.Open(str(new)); fo = ROOT.TFile.Open(str(old))
        for k in fo.GetListOfKeys():
            n = k.GetName()
            if not n.endswith(f'_{OLD_SYST}_Up_orig'):
                continue
            base = n[:-len(f'_{OLD_SYST}_Up_orig')]
            nom = fn.Get(f'{base}_orig'); up = fn.Get(f'{base}_{SYST}_Up_orig'); down = fn.Get(f'{base}_{SYST}_Down_orig')
            if not (nom and up and down):
                sys.exit(f'FAIL: missing new nominal/Up/Down for {base}')
            o_up = arr(fo.Get(n)); o_down = arr(fo.Get(f'{base}_{OLD_SYST}_Down_orig'))
            scale = max(1.0, np.abs(arr(nom)).max())
            dd = np.abs(arr(down) - arr(nom)).max() / scale
            du = np.abs((arr(up) - arr(nom)) - (o_up - o_down)).max() / scale
            worst_down = max(worst_down, dd); worst_up = max(worst_up, du)
            checked += 1
        fn.Close(); fo.Close()
    if checked != 1140:
        sys.exit(f'FAIL: expected 1140 systematic samples, checked {checked}')
    if worst_down > 1e-9 or worst_up > 1e-6:
        sys.exit(f'FAIL: endpoint mismatch: max|Down-Nom|/scale={worst_down:.3g}, max|dUp|/scale={worst_up:.3g}')
    print(f'PASS: {checked} samples; max|Down-Nom|/scale={worst_down:.2e}; max|(Up-Nom)-(WB_tt-Nom_tt)|/scale={worst_up:.2e}')


if __name__ == '__main__':
    main()
