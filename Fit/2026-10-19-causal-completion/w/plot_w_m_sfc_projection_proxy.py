#!/usr/bin/env python3
"""Plot baseline SFc, local M source-correction proxy, and conditional-SV reference."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def read(path: Path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=HERE / 'W_M_SFC_LINEARIZED_PROXY.csv')
    parser.add_argument('--output', type=Path, default=HERE / 'W_M_SFC_COORDINATE_PROXY')
    args = parser.parse_args()
    rows = read(args.input)
    expected = 20
    if len(rows) != expected or len({r['coordinate'] for r in rows}) != expected:
        raise RuntimeError(f'expected 20 unique SFc rows, got {len(rows)}')
    pts = [('20', 20, 40), ('40', 40, 60), ('60', 60, 140), ('140', 140, 400)]
    wps = [65, 70, 77, 85, 90]
    fig, axes = plt.subplots(1, 4, figsize=(15.2, 4.7), sharey=True, constrained_layout=True)
    for ax, (pt_label, lo, hi) in zip(axes, pts):
        selected = [r for r in rows if int(float(r['pt_low_GeV'])) == lo and int(float(r['pt_high_GeV'])) == hi]
        selected.sort(key=lambda r: int(r['working_point']))
        if [int(r['working_point']) for r in selected] != wps:
            raise RuntimeError(f'incomplete WP coordinates in {lo}-{hi} GeV: {[r["working_point"] for r in selected]}')
        x = np.arange(len(wps), dtype=float)
        base = np.array([float(r['baseline_SFc']) for r in selected])
        err = np.array([float(r['baseline_error']) for r in selected])
        m_proxy = base + np.array([float(r['inverse_template_correction_linearized_delta_SFc']) for r in selected])
        sv = base + np.array([float(r['conditional_SV_exact_delta_SFc']) for r in selected])
        ax.errorbar(x, base, yerr=err, color='#343a40', marker='o', capsize=2,
                    linewidth=1.1, label='Herwig baseline')
        ax.plot(x, m_proxy, color='#277da1', marker='s', linestyle='--',
                label='M source-correction proxy')
        ax.plot(x, sv, color='#f3722c', marker='^', linestyle='-',
                label='conditional-SV exact fit')
        for idx, r in enumerate(selected):
            if int(r['working_point']) in (85, 90) and lo == 20:
                ax.axvspan(idx-0.35, idx+0.35, color='#f9c74f', alpha=0.12, zorder=0)
        ax.axhline(1.0, color='black', linewidth=0.7, alpha=0.5)
        ax.set_title(f'{lo}–{hi} GeV')
        ax.set_xticks(x, [f'WP{w}' for w in wps], rotation=35, ha='right')
        ax.grid(axis='y', alpha=0.2)
        ax.set_xlabel('exclusive PCBT interval')
    axes[0].set_ylabel('SFc')
    axes[-1].legend(frameon=False, fontsize=8, loc='best')
    fig.suptitle('Herwig SFc: baseline, M source-correction proxy, and conditional-SV reference')
    fig.text(0.5, -0.02,
             'M point subtracts the source-estimated SF bias; local finite-response proxy, not an exact Fisher/Jacobian projection.',
             ha='center', fontsize=8)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ('png', 'pdf'):
        fig.savefig(args.output.with_suffix(f'.{suffix}'), dpi=180, bbox_inches='tight')
    plt.close(fig)


if __name__ == '__main__':
    main()
