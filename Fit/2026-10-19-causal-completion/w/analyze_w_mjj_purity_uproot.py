#!/usr/bin/env python3
"""Corrected, narrow direct-M vs W-HyPER-mjj source pass.

The source branch W_HyPER_mjj_NOSYS is already in GeV. This pass intentionally
reads only the exact selected-parent, direct-M and mjj branches needed for the
purity table; it does not rebuild pair-flavour products.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

HERE = Path(__file__).resolve().parent
CAMPAIGN = Path('/home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next')
INPUT = Path('/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e')
SOURCES = ('PythiaSL', 'HerwigSL', 'SherpaSL')
EXPECTED = json.loads((CAMPAIGN / 'results/TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json').read_text())['samples']
EDGES = (0., 40., 60., 80., 100., 120., 150., 200., math.inf)
# The numeric state is the count of selected W legs matching the two hard-W
# daughters, so index 0,1,2 means 0W,1W,2W respectively.
STATES = ('0W', '1W', '2W', 'unknown')
BRANCHES = (
    'weight_total_NOSYS', 'weight_total_squared_NOSYS',
    'Muon_pass_basic_NOSYS', 'Muon_pass_transverseMass_NOSYS',
    'Muon_pass_pt_NOSYS', 'Common_pass_met_NOSYS', 'Common_pass_hyper_NOSYS',
    'bLep_indexHyPER_NOSYS', 'bHad_indexHyPER_NOSYS',
    'jet_GN2v01_Continuous_quantile_int_NOSYS',
    'parton_truth_match_counts_NOSYS', 'parton_truth_origin_indices_NOSYS',
    'W1_indexHyPER_NOSYS', 'W2_indexHyPER_NOSYS',
    'Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId',
    'Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId',
    'Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId',
    'Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId',
    'W_HyPER_mjj_NOSYS',
)


def gather(jagged, index, default=-999):
    n = np.asarray(ak.to_numpy(ak.num(jagged, axis=1)))
    valid = (index >= 0) & (index < n)
    safe = ak.Array(np.where(valid, index, 0))
    padded = ak.pad_none(jagged, 1, axis=1)
    event_index = ak.local_index(jagged, axis=0)
    values = padded[event_index, safe]
    return np.asarray(ak.to_numpy(ak.fill_none(ak.mask(values, valid), default)))


def classify_chunk(a):
    n = len(a)
    scalar = lambda name, dtype=float: np.asarray(ak.to_numpy(a[name]), dtype=dtype)
    w = scalar('weight_total_NOSYS')
    w2 = scalar('weight_total_squared_NOSYS')
    if not np.all(np.isfinite(w) & np.isfinite(w2) & (w2 >= 0)):
        raise RuntimeError('selected scan chunk has non-finite/negative weights')
    base = (a['Muon_pass_basic_NOSYS'] & a['Muon_pass_transverseMass_NOSYS'] &
            a['Muon_pass_pt_NOSYS'] & a['Common_pass_met_NOSYS'] & a['Common_pass_hyper_NOSYS'])
    ranks = a['jet_GN2v01_Continuous_quantile_int_NOSYS']
    nrank = ak.num(ranks, axis=1)
    bl = scalar('bLep_indexHyPER_NOSYS', np.int64)
    bh = scalar('bHad_indexHyPER_NOSYS', np.int64)
    njet = np.asarray(ak.to_numpy(nrank))
    bl_valid = (bl >= 0) & (bl < njet)
    bh_valid = (bh >= 0) & (bh < njet)
    event_index = ak.local_index(ranks, axis=0)
    padded_ranks = ak.pad_none(ranks, 1, axis=1)
    blrank = np.asarray(ak.to_numpy(ak.fill_none(ak.mask(padded_ranks[event_index, ak.Array(np.where(bl_valid, bl, 0))], bl_valid), -1)))
    bhrank = np.asarray(ak.to_numpy(ak.fill_none(ak.mask(padded_ranks[event_index, ak.Array(np.where(bh_valid, bh, 0))], bh_valid), -1)))
    parent = base & bl_valid & bh_valid & (blrank >= 3) & (bhrank >= 4)
    if not np.any(parent):
        return parent, np.full(n, 3, np.int8), np.full(n, -1, np.int8), w, w2

    pdg = [np.abs(scalar(k, np.int64)) for k in (
        'Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId',
        'Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId',
        'Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId',
        'Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId')]
    topq = (pdg[0] >= 1) & (pdg[0] <= 5) & (pdg[1] >= 1) & (pdg[1] <= 5)
    antq = (pdg[2] >= 1) & (pdg[2] <= 5) & (pdg[3] >= 1) & (pdg[3] <= 5)
    top_l = ((np.isin(pdg[0], [11, 13, 15]) & np.isin(pdg[1], [12, 14, 16])) |
             (np.isin(pdg[1], [11, 13, 15]) & np.isin(pdg[0], [12, 14, 16])))
    ant_l = ((np.isin(pdg[2], [11, 13, 15]) & np.isin(pdg[3], [12, 14, 16])) |
             (np.isin(pdg[3], [11, 13, 15]) & np.isin(pdg[2], [12, 14, 16])))
    top_had, ant_had = topq & ant_l, antq & top_l
    side_valid = top_had ^ ant_had
    role1 = np.where(top_had, 1, 4)
    role2 = role1 + 1
    counts = a['parton_truth_match_counts_NOSYS']
    indices = a['parton_truth_origin_indices_NOSYS']
    c1, c2 = gather(counts, role1), gather(counts, role2)
    i1, i2 = gather(indices, role1), gather(indices, role2)
    w1 = scalar('W1_indexHyPER_NOSYS', np.int64)
    w2i = scalar('W2_indexHyPER_NOSYS', np.int64)
    wvalid = (w1 >= 0) & (w2i >= 0) & (w1 < njet) & (w2i < njet) & (w1 != w2i)
    u1 = (c1 == 1) & (i1 >= 0) & (i1 < njet)
    u2 = (c2 == 1) & (i2 >= 0) & (i2 < njet)
    z1, z2 = (c1 == 0) & (i1 == -1), (c2 == 0) & (i2 == -1)
    duplicate_role_match = u1 & u2 & (i1 == i2)
    known = side_valid & wvalid & (u1 | z1) & (u2 | z2) & ~duplicate_role_match
    state = np.full(n, 3, np.int8)
    matches = (u1 & ((i1 == w1) | (i1 == w2i))).astype(np.int8) + (u2 & ((i2 == w1) | (i2 == w2i))).astype(np.int8)
    state[known] = matches[known]

    mjj = scalar('W_HyPER_mjj_NOSYS')  # GeV, as confirmed from branch values/title.
    mbin = np.full(n, -1, np.int8)
    for i, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        mbin[np.isfinite(mjj) & (mjj >= lo) & (mjj < hi)] = i
    return parent, state, mbin, w, w2


def run_source(source, max_events, step_size):
    files = sorted((INPUT / source / 'ntuples').glob('*.root'))
    if len(files) != 1:
        raise RuntimeError(f'{source}: expected one explicit ROOT input, found {files}')
    path = files[0]
    acc = defaultdict(lambda: [0, 0., 0.])
    selected = base_count = entries = 0
    t0 = time.time()
    with uproot.open(path) as root:
        tree = root['reco']
        if tree.classname != 'TTree':
            raise RuntimeError(f'{source}: reco class {tree.classname}, expected TTree')
        missing = set(BRANCHES) - set(tree.keys())
        if missing:
            raise RuntimeError(f'{source}: required branches absent: {sorted(missing)}')
        if tree.num_entries != EXPECTED[source]['entries']:
            raise RuntimeError(f'{source}: entry count differs from validated provenance')
        stop = min(tree.num_entries, max_events) if max_events is not None else tree.num_entries
        for arrays in tree.iterate(expressions=list(BRANCHES), entry_start=0, entry_stop=stop,
                                   step_size=step_size, library='ak'):
            entries += len(arrays)
            base = (arrays['Muon_pass_basic_NOSYS'] & arrays['Muon_pass_transverseMass_NOSYS'] &
                    arrays['Muon_pass_pt_NOSYS'] & arrays['Common_pass_met_NOSYS'] & arrays['Common_pass_hyper_NOSYS'])
            base_count += int(ak.sum(base))
            parent, state, mbin, w, w2 = classify_chunk(arrays)
            selected += int(np.sum(parent))
            codes = np.where(mbin >= 0, mbin, len(EDGES)-1)
            flat = state.astype(np.int64) * (len(EDGES)) + codes
            cnt = np.bincount(flat[parent], minlength=4*len(EDGES))
            sw = np.bincount(flat[parent], weights=w[parent], minlength=4*len(EDGES))
            sw2 = np.bincount(flat[parent], weights=w2[parent], minlength=4*len(EDGES))
            for k in np.flatnonzero((cnt != 0) | (sw != 0) | (sw2 != 0)):
                state_i, bin_i = divmod(int(k), len(EDGES))
                label = f'mjj_{EDGES[bin_i]:g}_{EDGES[bin_i+1]:g}' if bin_i < len(EDGES)-1 else 'mjj_unavailable'
                v = acc[label, STATES[state_i]]
                v[0] += int(cnt[k]); v[1] += float(sw[k]); v[2] += float(sw2[k])
            print(f'{source}: entries={entries}/{stop} selected={selected} elapsed={time.time()-t0:.1f}s', flush=True)
    total_n = sum(v[0] for v in acc.values())
    total_sw = sum(v[1] for v in acc.values())
    total_sw2 = sum(v[2] for v in acc.values())
    if total_n != selected:
        raise RuntimeError(f'{source}: M×mjj partition count {total_n} != selected {selected}')
    full = max_events is None
    expected = EXPECTED[source]
    if full:
        if selected != int(expected['selected_muon_parent_events']):
            raise RuntimeError(f'{source}: selected parent count {selected} != provenance')
        if not math.isclose(total_sw, float(expected['fit_parent_sumw']), rel_tol=1e-10, abs_tol=1e-7):
            raise RuntimeError(f'{source}: selected SumW differs from provenance')
        if not math.isclose(total_sw2, float(expected['fit_parent_sumw2']), rel_tol=1e-10, abs_tol=1e-7):
            raise RuntimeError(f'{source}: selected Sumw2 differs from provenance')
    return acc, {'source': source, 'file': str(path), 'entries_scanned': entries,
                 'base_muon_selection': base_count, 'selected_parent': selected,
                 'selected_sumw': total_sw, 'selected_sumw2': total_sw2,
                 'provenance_closure': 'PASS' if full else 'PREFIX_ONLY',
                 'elapsed_s': time.time()-t0}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--max-events', type=int)
    parser.add_argument('--step-size', default='100 MB')
    parser.add_argument('--output-stem', default='W_CORRECTED_MJJ_PURITY')
    args = parser.parse_args()
    rows, summaries = [], {}
    for source in SOURCES:
        acc, summaries[source] = run_source(source, args.max_events, args.step_size)
        for (bin_label, state), (events, sumw, sumw2) in sorted(acc.items()):
            rows.append({'generator': source, 'stage': '2W_purity_by_mjj_corrected_GeV',
                         'category': state, 'conditioning': bin_label, 'events': events,
                         'sumw': sumw, 'sumw2': sumw2,
                         'neff': sumw*sumw/sumw2 if sumw2 > 0 else ''})
    suffix = '_PREFIX' if args.max_events else ''
    csv_path = HERE / f'{args.output_stem}{suffix}.csv'
    with csv_path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    provenance = {
        'selection': 'Muon basic, transverse mass, pT, MET, HyPER; selected bLep rank >=3 and bHad rank >=4',
        'truth_state': 'Direct after-FSR hadronic-W daughter matching; 2/1/0 uniquely matched selected W legs; malformed, ambiguous, or unknown stays unknown',
        'observable': 'W_HyPER_mjj_NOSYS, stored in GeV (no conversion applied)',
        'bins': '[0,40),[40,60),[60,80),[80,100),[100,120),[120,150),[150,200),[200,infinity), plus unavailable',
        'p2w_denominator': 'all direct-M states including unknown; unknown contribution also reported separately',
        'score_convention': 'A separate max-HyPER-score result is in W_ALL_PAIR_M_AND_QUALITY_UPROOT.csv; its bins are [-inf,0),[0,.25),[.25,.5),[.5,.75),[.75,1.000001),[1.000001,inf)',
        'sources': summaries,
    }
    (HERE / f'{args.output_stem}{suffix}_PROVENANCE.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(f'WROTE {csv_path}', flush=True)


if __name__ == '__main__':
    main()
