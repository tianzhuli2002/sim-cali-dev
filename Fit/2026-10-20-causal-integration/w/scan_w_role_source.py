#!/usr/bin/env python3
"""Full MC23E W-probe source pass: direct M x leg truth role x pair flavour x PCBT x SV state.

Selection and direct-M state are identical to
2026-10-19-causal-completion/w/analyze_w_all_pair_uproot.py (including the
duplicate-role -> unknown rule). In addition each selected W leg is assigned a
truth role from the reco-jet indices of the hard partons:

  Wc/Ws/Wu/Wd/Wb : leg is the reco jet matched to a hadronic-W daughter, labelled
                   by the after-FSR daughter |pdgId|
  hadb / lepb    : leg is the reco jet matched to the hadronic / leptonic top b
  none           : leg matches none of the four hard partons (ISR/FSR/unmatched)

Output rows are weighted counts (events, SumW, Sumw2) for the joint key
(M, primary_origin, role1, role2, pair, W1 pT cell, W2 pT cell, W1 rank, W2 rank, SV state).
A second table keeps (M, pair, pT cells, max-HyPER-score bin, m_jj bin).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import time
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

HERE = Path(__file__).resolve().parent
INPUT = Path('/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e')
PROVENANCE = Path('/home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next/results/TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json')
SOURCES = ('PythiaSL', 'HerwigSL', 'SherpaSL')
PT_EDGES = (20, 40, 60, 140, 400)
PT_NAMES = ('20_40', '40_60', '60_140', '140_400', 'lt20', 'ge400', 'unavailable')
M_NAMES = ('0W', '1W', '2W', 'unknown')
PAIR_NAMES = ('ll', 'lc', 'lb', 'cl', 'cc', 'cb', 'bl', 'bc', 'bb', 'unknown_pair')
ROLE_NAMES = ('Wd', 'Wu', 'Ws', 'Wc', 'Wb', 'hadb', 'lepb', 'none', 'invalid')
# GN2ContinuousQuantile: 1=100-90, 2=90-85, 3=85-77, 4=77-70, 5=70-65, 6=65-0
RANK_NAMES = ('100_90', '90_85', '85_77', '77_70', '70_65', '65_0', 'invalid')
# lightJetsSVState: 0 both usable, 1 W1 only, 2 W2 only, 3 none
SV_NAMES = ('both', 'W1only', 'W2only', 'none')
SCORE_EDGES = (0.0, 0.25, 0.5, 0.75, 1.000001)
MJJ_EDGES = (0, 40, 60, 80, 100, 120, 150, 200, float('inf'))
BRANCHES = (
    'weight_total_NOSYS', 'weight_total_squared_NOSYS', 'Muon_pass_basic_NOSYS',
    'Muon_pass_transverseMass_NOSYS', 'Muon_pass_pt_NOSYS', 'Common_pass_met_NOSYS',
    'Common_pass_hyper_NOSYS', 'bLep_indexHyPER_NOSYS', 'bHad_indexHyPER_NOSYS',
    'jet_GN2v01_Continuous_quantile_int_NOSYS', 'jet_pt_NOSYS', 'jet_truth_flavour_NOSYS',
    'Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId', 'Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId',
    'Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId', 'Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId',
    'parton_truth_match_counts_NOSYS', 'parton_truth_origin_indices_NOSYS',
    'parton_truth_down_index_NOSYS', 'parton_truth_up_index_NOSYS',
    'parton_truth_had_b_index_NOSYS', 'parton_truth_lep_b_index_NOSYS',
    'W1_indexHyPER_NOSYS', 'W2_indexHyPER_NOSYS', 'W_HyPER_mjj_NOSYS',
    'probe_W_max_HyPER_score_NOSYS', 'W_HyPER_sv_state_NOSYS', 'wprobe_primary_origin_NOSYS')


def accumulate(acc, codes, w, w2):
    uniq, inv = np.unique(codes, return_inverse=True)
    cnt = np.bincount(inv)
    sw = np.bincount(inv, weights=w)
    sw2 = np.bincount(inv, weights=w2)
    for u, c, a, b in zip(uniq.tolist(), cnt.tolist(), sw.tolist(), sw2.tolist()):
        v = acc.get(u)
        if v is None:
            acc[u] = [c, a, b]
        else:
            v[0] += c; v[1] += a; v[2] += b


def aggregate_chunk(s, acc_main, acc_quality):
    n = len(s)
    def scalar(name, dtype=float):
        return np.asarray(ak.to_numpy(s[name]), dtype=dtype)
    w = scalar('weight_total_NOSYS'); w2 = scalar('weight_total_squared_NOSYS')
    if not np.all(np.isfinite(w) & np.isfinite(w2) & (w2 >= 0)) or not np.all(np.isclose(w * w, w2, rtol=2e-5, atol=1e-24)):
        raise RuntimeError('selected non-finite/negative/mismatched weights')
    pdg = [np.abs(scalar(k, np.int64)) for k in (
        'Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId', 'Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId',
        'Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId', 'Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId')]
    topq = (pdg[0] >= 1) & (pdg[0] <= 5) & (pdg[1] >= 1) & (pdg[1] <= 5)
    antq = (pdg[2] >= 1) & (pdg[2] <= 5) & (pdg[3] >= 1) & (pdg[3] <= 5)
    top_l = (np.isin(pdg[0], [11, 13, 15]) & np.isin(pdg[1], [12, 14, 16])) | (np.isin(pdg[1], [11, 13, 15]) & np.isin(pdg[0], [12, 14, 16]))
    ant_l = (np.isin(pdg[2], [11, 13, 15]) & np.isin(pdg[3], [12, 14, 16])) | (np.isin(pdg[3], [11, 13, 15]) & np.isin(pdg[2], [12, 14, 16]))
    top_had = topq & ant_l; ant_had = antq & top_l; side_valid = top_had ^ ant_had
    role1 = np.where(top_had, 1, 4); role2 = role1 + 1
    counts = s['parton_truth_match_counts_NOSYS']; indices = s['parton_truth_origin_indices_NOSYS']
    pts = s['jet_pt_NOSYS']; flavs = s['jet_truth_flavour_NOSYS']; ranks = s['jet_GN2v01_Continuous_quantile_int_NOSYS']
    ei = ak.local_index(pts, axis=0)

    def gather(jag, ix, default=-999):
        length = np.asarray(ak.to_numpy(ak.num(jag, axis=1)))
        valid = (ix >= 0) & (ix < length)
        safe = ak.Array(np.where(valid, ix, 0))
        v = ak.pad_none(jag, 1, axis=1)[ei, safe]
        return np.asarray(ak.to_numpy(ak.fill_none(ak.mask(v, valid), default)))

    # Direct M state: identical to the validated causal-completion definition.
    c1 = gather(counts, role1); c2 = gather(counts, role2); i1 = gather(indices, role1); i2 = gather(indices, role2)
    vector_n = np.asarray(ak.to_numpy(ak.num(pts, axis=1)))
    w1 = scalar('W1_indexHyPER_NOSYS', np.int64); w2i = scalar('W2_indexHyPER_NOSYS', np.int64)
    wvalid = (w1 >= 0) & (w2i >= 0) & (w1 < vector_n) & (w2i < vector_n) & (w1 != w2i)
    r1u = (c1 == 1) & (i1 >= 0) & (i1 < vector_n); r2u = (c2 == 1) & (i2 >= 0) & (i2 < vector_n)
    r1m = (c1 == 0) & (i1 == -1); r2m = (c2 == 0) & (i2 == -1)
    dup = r1u & r2u & (i1 == i2)
    known = side_valid & wvalid & (r1u | r1m) & (r2u | r2m) & ~dup
    state = np.full(n, 3, dtype=np.int64)
    m1 = r1u & ((i1 == w1) | (i1 == w2i)); m2 = r2u & ((i2 == w1) | (i2 == w2i))
    state[known] = (m1.astype(np.int64) + m2.astype(np.int64))[known]

    # Leg roles from hard-parton reco indices.
    down = scalar('parton_truth_down_index_NOSYS', np.int64); up = scalar('parton_truth_up_index_NOSYS', np.int64)
    hadb = scalar('parton_truth_had_b_index_NOSYS', np.int64); lepb = scalar('parton_truth_lep_b_index_NOSYS', np.int64)
    # after-FSR daughter flavours on the hadronic side: up-type = max(|pdg|) of an
    # (up, down) pair is not guaranteed, so classify each daughter separately.
    d1 = np.where(top_had, pdg[0], pdg[2]); d2 = np.where(top_had, pdg[1], pdg[3])
    up_pdg = np.where(np.isin(d1, [2, 4]), d1, d2); down_pdg = np.where(np.isin(d1, [2, 4]), d2, d1)

    def daughter_code(p):
        return np.select([p == 4, p == 3, p == 2, p == 1, p == 5], [3, 2, 1, 0, 4], 8)

    def leg_role(leg):
        role = np.full(n, 7, dtype=np.int64)
        role[(leg == lepb) & (lepb >= 0)] = 6
        role[(leg == hadb) & (hadb >= 0)] = 5
        role[(leg == down) & (down >= 0)] = daughter_code(down_pdg)[(leg == down) & (down >= 0)]
        role[(leg == up) & (up >= 0)] = daughter_code(up_pdg)[(leg == up) & (up >= 0)]
        role[~(side_valid & wvalid)] = 8
        return role

    ro1 = leg_role(w1); ro2 = leg_role(w2i)
    f1 = gather(flavs, w1); f2 = gather(flavs, w2i); pair_valid = wvalid & (f1 != -999) & (f2 != -999)
    cat = lambda f: np.where(np.abs(f) == 5, 2, np.where(np.abs(f) == 4, 1, 0))
    pair = np.full(n, 9, dtype=np.int64); pair[pair_valid] = (cat(f1) * 3 + cat(f2))[pair_valid]
    p1 = gather(pts, w1) / 1000.; p2 = gather(pts, w2i) / 1000.

    def ptbin(x, valid):
        z = np.full(n, 6, dtype=np.int64); z[valid & (x < 20)] = 4; z[valid & (x >= 400)] = 5
        for ib, (lo, hi) in enumerate(zip(PT_EDGES[:-1], PT_EDGES[1:])):
            z[valid & (x >= lo) & (x < hi)] = ib
        return z

    b1 = ptbin(p1, pair_valid); b2 = ptbin(p2, pair_valid)
    k1 = gather(ranks, w1); k2 = gather(ranks, w2i)
    k1 = np.where((k1 >= 1) & (k1 <= 6), k1 - 1, 6); k2 = np.where((k2 >= 1) & (k2 <= 6), k2 - 1, 6)
    sv = scalar('W_HyPER_sv_state_NOSYS', np.int64)
    if np.any((sv < 0) | (sv > 3)):
        raise RuntimeError('unexpected W_HyPER_sv_state value')
    origin = scalar('wprobe_primary_origin_NOSYS', np.int64)
    if np.any((origin < 0) | (origin > 7)):
        raise RuntimeError('unexpected wprobe_primary_origin value')

    # Event-level hadronic-W decay flavour: 1 if either after-FSR daughter is a charm quark.
    wc = ((d1 == 4) | (d2 == 4)).astype(np.int64)
    code = state
    for v, size in ((origin, 8), (ro1, 9), (ro2, 9), (pair, 10), (b1, 7), (b2, 7), (k1, 7), (k2, 7), (sv, 4), (wc, 2)):
        code = code * size + v
    accumulate(acc_main, code, w, w2)

    score = scalar('probe_W_max_HyPER_score_NOSYS'); mjj = scalar('W_HyPER_mjj_NOSYS')
    sb = np.full(n, 4, dtype=np.int64)
    for ib, (lo, hi) in enumerate(zip(SCORE_EDGES[:-1], SCORE_EDGES[1:])):
        sb[(score >= lo) & (score < hi)] = ib
    mb = np.full(n, 8, dtype=np.int64)
    for ib, (lo, hi) in enumerate(zip(MJJ_EDGES[:-1], MJJ_EDGES[1:])):
        mb[(mjj >= lo) & (mjj < hi)] = ib
    qcode = state
    for v, size in ((pair, 10), (b1, 7), (b2, 7), (sb, 5), (mb, 9)):
        qcode = qcode * size + v
    accumulate(acc_quality, qcode, w, w2)
    return n


def decode(code, sizes):
    out = []
    for size in reversed(sizes):
        out.append(code % size); code //= size
    out.append(code)
    return list(reversed(out))


def run_source(src, max_events, step_size):
    files = sorted((INPUT / src / 'ntuples').glob('*.root'))
    if len(files) != 1:
        raise RuntimeError(f'{src}: expected one explicit ROOT input, found {files}')
    expected = json.loads(PROVENANCE.read_text())['samples'][src]
    acc_main = {}; acc_quality = {}; selected = 0; entries = 0; t0 = time.time()
    with uproot.open(files[0]) as f:
        tree = f['reco']
        missing = set(BRANCHES) - set(tree.keys())
        if missing:
            raise RuntimeError(f'{src}: missing branches {sorted(missing)}')
        if tree.num_entries != expected['entries']:
            raise RuntimeError(f'{src}: entry count mismatch')
        stop = min(tree.num_entries, max_events) if max_events else tree.num_entries
        for arrays in tree.iterate(expressions=list(BRANCHES), entry_stop=stop, step_size=step_size, library='ak'):
            entries += len(arrays)
            base = (arrays['Muon_pass_basic_NOSYS'] & arrays['Muon_pass_transverseMass_NOSYS'] & arrays['Muon_pass_pt_NOSYS']
                    & arrays['Common_pass_met_NOSYS'] & arrays['Common_pass_hyper_NOSYS'])
            bl = arrays['bLep_indexHyPER_NOSYS']; bh = arrays['bHad_indexHyPER_NOSYS']
            ranks = arrays['jet_GN2v01_Continuous_quantile_int_NOSYS']; nr = ak.num(ranks, axis=1)
            mb = (bl >= 0) & (bl < nr); mh = (bh >= 0) & (bh < nr)
            padded = ak.pad_none(ranks, 1, axis=1); ei = ak.local_index(ranks, axis=0)
            rb = ak.fill_none(ak.mask(padded[ei, ak.where(mb, bl, 0)], mb), -1)
            rh = ak.fill_none(ak.mask(padded[ei, ak.where(mh, bh, 0)], mh), -1)
            parent = base & mb & mh & (rb >= 3) & (rh >= 4)
            nsel = int(ak.sum(parent))
            if nsel:
                selected += aggregate_chunk(arrays[parent], acc_main, acc_quality)
            print(f'{src}: entries={entries}/{stop} selected={selected} elapsed={time.time()-t0:.0f}s', flush=True)
    sumw = math.fsum(v[1] for v in acc_main.values()); sumw2 = math.fsum(v[2] for v in acc_main.values())
    closure = 'PREFIX_ONLY'
    if not max_events:
        if selected != int(expected['selected_muon_parent_events']):
            raise RuntimeError(f'{src}: selected {selected} != provenance {expected["selected_muon_parent_events"]}')
        if not math.isclose(sumw, float(expected['fit_parent_sumw']), rel_tol=1e-10, abs_tol=1e-7):
            raise RuntimeError(f'{src}: SumW {sumw} != provenance {expected["fit_parent_sumw"]}')
        if not math.isclose(sumw2, float(expected['fit_parent_sumw2']), rel_tol=1e-10, abs_tol=1e-7):
            raise RuntimeError(f'{src}: Sumw2 {sumw2} != provenance {expected["fit_parent_sumw2"]}')
        closure = 'PASS'
    return acc_main, acc_quality, {'file': str(files[0]), 'entries_scanned': entries, 'selected_parent': selected,
                                   'sumw': sumw, 'sumw2': sumw2, 'parent_closure': closure, 'elapsed_s': time.time() - t0}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source', choices=SOURCES, required=True)
    ap.add_argument('--max-events', type=int)
    ap.add_argument('--step-size', type=int, default=500000, help='entries per chunk')
    ap.add_argument('--output-dir', type=Path, default=HERE / 'source')
    args = ap.parse_args()
    suffix = '_PREFIX' if args.max_events else ''
    out_main = args.output_dir / f'W_ROLE_SOURCE_{args.source}{suffix}.csv'
    out_quality = args.output_dir / f'W_QUALITY_SOURCE_{args.source}{suffix}.csv'
    for p in (out_main, out_quality):
        if p.exists():
            raise RuntimeError(f'refusing to overwrite {p}')
    args.output_dir.mkdir(parents=True, exist_ok=True)
    acc_main, acc_quality, summary = run_source(args.source, args.max_events, args.step_size)
    sizes = (8, 9, 9, 10, 7, 7, 7, 7, 4, 2)
    with out_main.open('w', newline='') as f:
        wr = csv.writer(f)
        wr.writerow(['generator', 'M', 'primary_origin', 'role1', 'role2', 'pair', 'W1_pt', 'W2_pt', 'W1_pcbt', 'W2_pcbt', 'sv_state', 'had_W_has_charm', 'events', 'sumw', 'sumw2'])
        for code in sorted(acc_main):
            m, o, r1, r2, p, b1, b2, k1, k2, sv, wc = decode(code, sizes)
            ev, sw, sw2 = acc_main[code]
            wr.writerow([args.source, M_NAMES[m], o, ROLE_NAMES[r1], ROLE_NAMES[r2], PAIR_NAMES[p], PT_NAMES[b1], PT_NAMES[b2],
                         RANK_NAMES[k1], RANK_NAMES[k2], SV_NAMES[sv], wc, ev, repr(sw), repr(sw2)])
    qsizes = (10, 7, 7, 5, 9)
    score_names = ('0_0.25', '0.25_0.5', '0.5_0.75', '0.75_1', 'invalid')
    mjj_names = tuple(f'{lo:g}_{hi:g}' for lo, hi in zip(MJJ_EDGES[:-1], MJJ_EDGES[1:])) + ('invalid',)
    with out_quality.open('w', newline='') as f:
        wr = csv.writer(f)
        wr.writerow(['generator', 'M', 'pair', 'W1_pt', 'W2_pt', 'max_score', 'mjj', 'events', 'sumw', 'sumw2'])
        for code in sorted(acc_quality):
            m, p, b1, b2, sb, mb = decode(code, qsizes)
            ev, sw, sw2 = acc_quality[code]
            wr.writerow([args.source, M_NAMES[m], PAIR_NAMES[p], PT_NAMES[b1], PT_NAMES[b2], score_names[sb], mjj_names[mb], ev, repr(sw), repr(sw2)])
    summary.update({'source': args.source, 'selection': 'identical to causal-completion analyze_w_all_pair_uproot.py',
                    'm_state': 'validated direct-M with duplicate-role -> unknown',
                    'roles': 'reco index equality with parton_truth_{up,down,had_b,lep_b}_index; up/down labelled by after-FSR daughter |pdgId|'})
    (args.output_dir / f'W_ROLE_SOURCE_{args.source}{suffix}_PROVENANCE.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(f'COMPLETE {summary}', flush=True)


if __name__ == '__main__':
    main()
