#!/usr/bin/env python3
"""Which pair flavours carry the data-visible (unabsorbed) part of the W-B SV-shape direction."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / 'tools'))
import w_likelihood_directions as wl  # noqa: E402


def main():
    sv = wl.read_sv_templates()
    L = wl.baseline('bnf3')
    groups = {}
    for (ch, s) in sv:
        m = wl.SAMPLE.match(s)
        groups.setdefault((m['pair'], m['c1'], m['c2']), []).append((ch, s))
    rows = []
    full = {}
    for subset_name, pairs in (('ll', {'ll'}), ('lc+cl', {'lc', 'cl'}), ('all', {'ll', 'lc', 'cl'})):
        rel = {}
        for key, members in groups.items():
            if key[0] not in pairs:
                continue
            up_tot = sum(sv[k][1].sum() for k in members); down_tot = sum(sv[k][2].sum() for k in members)
            ratio = up_tot / down_tot
            for k in members:
                nom, up, down = sv[k]
                safe = np.where(nom != 0, nom, np.inf)
                rel[k] = (up - down) / safe - (ratio - 1.0) * down / safe
        d = L.delta_mu(rel); p = L.likelihood_direction(d)
        full[subset_name] = p
        rows.append({'subset': subset_name, 'fisher_norm_raw': float(np.sqrt(L.w_inner(d, d))),
                     'fisher_norm_unabsorbed': float(np.sqrt(L.w_inner(p, p))),
                     'data_score_unabsorbed': float(np.sum(p / L.mu * (L.data - L.mu)))})
    out = pd.DataFrame(rows)
    out['share_of_unabsorbed_norm2'] = out.fisher_norm_unabsorbed ** 2 / float(out[out.subset == 'all'].fisher_norm_unabsorbed.iloc[0]) ** 2
    out.to_csv(HERE / 'results' / 'W_SHAPE_BY_PAIR.csv', index=False)
    print(out.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
