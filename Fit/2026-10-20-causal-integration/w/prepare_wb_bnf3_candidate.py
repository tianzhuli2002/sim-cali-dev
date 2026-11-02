#!/usr/bin/env python3
"""Corrected W-B (conditional-SV oracle) candidate on the Herwig BNF3 reference.

The retained tt_hw_sv candidate wrote its Up/Down endpoints into one ttbar-only file
while every W-probe sample sums five HistoFiles; TREx therefore dropped W+jets,
Z+jets, single-top and diboson from both endpoints. Here the endpoint directory holds
one file per contributing HistoFile, with the same file names as the samples:

  ttbar_nonallhad_Herwig_run3.root : the validated W-B oracle (ttbar component)
  four background files            : exact copies of the nominal histograms

and the systematic uses HistoPathUp only (no HistoFileUp), so TREx sums all five files.
Down is read from the nominal HistoPath, i.e. it is nominal by construction. The W-probe
templates of the 1_10 and 16_10 inputs are identical, so the 1_10 W-B endpoint content
is valid for the 16_10-based BNF3 reference.

Optional --with-r1c adds the total-preserving R1c expression NFs of the 16 October R1c
config (redundancy diagnostic).
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
D16 = Path('/data/leet/FF/campaign_outputs/sim_cali_fit_16_10')
BASE = D16 / 'ttbar_herwig_pythia_bnf3_lcl_bridge/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_bnf3_lcl_bridge.config'
SV_CONFIG = D16 / 'ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_W_CONDITIONAL_MSV_COMMON_SUPPORT.config'
SV_UP = D16 / 'ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact/trex/inputs/W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT/up/W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT_UP.root'
R1C_CONFIG = D16 / 'ttbar_herwig_pythia_alt_r1c/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_r1c.config'
NOMINAL_PATH = Path('/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt')
OUT = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10')
SYST = 'W_B_CORRECTED_ALLFILES'
NP = 'theta_W_B_CORRECTED_ALLFILES'
TTBAR_FILE = 'ttbar_nonallhad_Herwig_run3'


def blocks(text):
    out = {}
    for m in re.finditer(r'(?ms)^(Sample|Systematic|NormFactor|Region): (\S+)\n(.*?)(?=^\S|\Z)', text):
        out[(m.group(1), m.group(2))] = m.group(3)
    return out


def field(block, name):
    m = re.search(rf'(?m)^  {name}: (.*)$', block)
    if not m:
        raise RuntimeError(f'missing {name}')
    return m.group(1).strip()


def write_hist(f, path, h):
    d = f
    for part in path.split('/')[:-1]:
        sub = d.GetDirectory(part)
        if not sub:
            sub = d.mkdir(part)
        d = sub
    d.cd()
    h.SetName(path.split('/')[-1])
    h.Write(path.split('/')[-1], ROOT.TObject.kOverwrite)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--name', required=True, help='fit name, e.g. tt_hw_bnf3_wb')
    ap.add_argument('--with-r1c', action='store_true')
    args = ap.parse_args()
    out_root = OUT / args.name / 'trex'
    if out_root.exists():
        raise RuntimeError(f'refusing to overwrite {out_root}')
    base = BASE.read_text()
    sv_text = SV_CONFIG.read_text()
    sv_block = blocks(sv_text)[('Systematic', 'W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT')]
    samples = [s.strip() for s in field(sv_block, 'Samples').split(',')]
    regions = field(sv_block, 'Regions')
    base_blocks = blocks(base)
    up_dir = out_root / 'inputs' / SYST / 'up'
    up_dir.mkdir(parents=True)
    src_up = ROOT.TFile.Open(str(SV_UP))
    files = {}
    n_written = 0
    for s in samples:
        b = base_blocks.get(('Sample', s))
        if b is None:
            raise RuntimeError(f'sample {s} absent from BNF3 config')
        hfiles = [x.strip() for x in field(b, 'HistoFiles').split(',')]
        path = field(b, 'HistoNames')
        if hfiles[0] != TTBAR_FILE or len(hfiles) != 5:
            raise RuntimeError(f'unexpected HistoFiles for {s}: {hfiles}')
        for hf in hfiles:
            if hf not in files:
                files[hf] = ROOT.TFile.Open(str(up_dir / f'{hf}.root'), 'RECREATE')
            if hf == TTBAR_FILE:
                h = src_up.Get(path)
            else:
                nf = ROOT.TFile.Open(str(NOMINAL_PATH / f'{hf}.root'))
                h = nf.Get(path)
                if h:
                    h = h.Clone(); h.SetDirectory(0)
                nf.Close()
            if not h:
                raise RuntimeError(f'missing endpoint source histogram {hf}:{path}')
            h = h.Clone(); h.SetDirectory(0)
            write_hist(files[hf], path, h); n_written += 1
    for f in files.values():
        f.Close()
    src_up.Close()
    text = base
    text = re.sub(r'(?m)^Job: .*$', f'Job: SIM_CAL_GN2v01_PCBT_HyPER_{args.name}', text, count=1)
    text = re.sub(r'(?m)^  OutputDir: .*$', f'  OutputDir: {out_root}', text, count=1)
    text = re.sub(r'(?m)^  SystControlPlots: TRUE$', '  SystControlPlots: FALSE', text, count=1)
    text = text.rstrip() + '\n\n' + (
        f'Systematic: {SYST}\n'
        '  Type: HISTO\n'
        f'  Samples: {", ".join(samples)}\n'
        f'  Regions: {regions}\n'
        f'  NuisanceParameter: {NP}\n'
        '  IsCorrelated: TRUE\n'
        '  Category: Modelling\n'
        f'  HistoPathUp: {up_dir}\n'
        f'  HistoPathDown: {NOMINAL_PATH}\n')
    if args.with_r1c:
        r1c = R1C_CONFIG.read_text()
        rb = blocks(r1c)
        add = [f'NormFactor: Ratio_W_1c\n' + rb[('NormFactor', 'Ratio_W_1c')]]
        for (kind, name), b in rb.items():
            if kind == 'NormFactor' and name.startswith('R1cDenominator_'):
                add.append(f'NormFactor: {name}\n' + b)
        # R1c also scales one-charm samples by Ratio_W_1c through the same Ratio_W_1c block.
        text = text.rstrip() + '\n\n' + '\n'.join(x.rstrip() + '\n' for x in add)
    cfg = out_root / 'configs' / f'config_SIM_CAL_GN2v01_PCBT_HyPER_{args.name}.config'
    cfg.parent.mkdir(parents=True)
    cfg.write_text(text)
    print(f'wrote {cfg}; endpoint histograms written: {n_written} into {len(files)} files')


if __name__ == '__main__':
    main()
