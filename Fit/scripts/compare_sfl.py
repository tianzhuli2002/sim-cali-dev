#!/usr/bin/env python3
import re
import os
import csv
from math import sqrt

mapmg_path = os.path.join(os.path.dirname(__file__), '..', 'trex-output-sim', 'SIM_CAL_GN2v01_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG', 'Fits', 'SIM_CAL_GN2v01_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG.txt')
orig_path = os.path.join(os.path.dirname(__file__), '..', 'trex-output-sim', 'SIM_CAL_GN2v01_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared', 'Fits', 'SIM_CAL_GN2v01_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared.txt')
out_dir = os.path.join(os.path.dirname(__file__), '..', 'outputs')
os.makedirs(out_dir, exist_ok=True)
csv_path = os.path.join(out_dir, 'sfl_comparison.csv')
plot_path = os.path.join(out_dir, 'sfl_ratio.png')

pattern = re.compile(r'^\s*(SFl_[^\s]+)\s+([0-9.eE+\-]+)\s+\+([0-9.eE+\-]+)\s+-([0-9.eE+\-]+)')

def parse_file(path):
    vals = {}
    with open(path) as f:
        for line in f:
            m = pattern.match(line)
            if m:
                name = m.group(1).strip()
                nom = float(m.group(2))
                err_up = float(m.group(3))
                # use symmetric error average of up/down if both present; here down is same magnitude often
                err = err_up
                vals[name] = (nom, err)
    return vals

mapmg = parse_file(mapmg_path)
orig = parse_file(orig_path)

names = sorted(set(mapmg.keys()) | set(orig.keys()))

rows = []
for n in names:
    m_nom, m_err = mapmg.get(n, (None, None))
    o_nom, o_err = orig.get(n, (None, None))
    ratio = None
    ratio_err = None
    if m_nom is not None and o_nom is not None and o_nom != 0:
        ratio = m_nom / o_nom
        # propagate relative errors: sigma_r/r = sqrt((sigma_m/m)^2 + (sigma_o/o)^2)
        rel = 0.0
        if m_nom != 0 and m_err is not None:
            rel += (m_err / m_nom) ** 2
        if o_nom != 0 and o_err is not None:
            rel += (o_err / o_nom) ** 2
        ratio_err = abs(ratio) * sqrt(rel) if rel>0 else 0.0
    rows.append((n, m_nom, m_err, o_nom, o_err, ratio, ratio_err))

with open(csv_path, 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['name','mapmg_nom','mapmg_err','orig_nom','orig_err','ratio_mapmg_over_orig','ratio_err'])
    for r in rows:
        w.writerow(r)

# Try to plot if matplotlib available
try:
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    filt = [r for r in rows if r[5] is not None]
    if filt:
        labels = [r[0] for r in filt]
        ratios = np.array([r[5] for r in filt])
        errs = np.array([r[6] for r in filt])
        x = np.arange(len(labels))
        plt.figure(figsize=(max(6, len(labels)*0.2), 4))
        plt.errorbar(x, ratios, yerr=errs, fmt='o', ms=4)
        plt.axhline(1.0, color='gray', linestyle='--')
        plt.xticks(x, labels, rotation=90, fontsize=6)
        plt.ylabel('mapMG / original')
        plt.tight_layout()
        plt.savefig(plot_path, dpi=150)
        print('Wrote CSV to', csv_path)
        print('Wrote plot to', plot_path)
    else:
        print('No overlapping SFl entries to plot; wrote CSV to', csv_path)
except Exception as e:
    print('Matplotlib not available or plotting failed:', e)
    print('Wrote CSV to', csv_path)

print('Done')
