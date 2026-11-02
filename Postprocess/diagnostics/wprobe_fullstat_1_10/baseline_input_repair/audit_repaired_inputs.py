#!/usr/bin/env python3
"""Inspect the six repaired files; check saved A90/X90 and CvsB partitions.

Run after make-inputs --validation full. All comparisons include SV flow bins
and preserve signed contents. This supplements the independent source checks.
"""
from pathlib import Path
import argparse
import csv
import math
import ROOT
from projection_core import _axis_edges
from selection_catalogue import (wmax_partition_categories,
    blep_score_category_tokens, blep_score_root_region, blep_score_histoname)
from ttbar_projection import PCBT_RANK, MLB_BINS, _electron_category_root_region

SAMPLES = ('ttbar_nonallhad_Sherpa_run3', 'ttbar_nonallhad_run3',
           'W_jets_Sherpa_run3', 'Z_jets_Sherpa_run3', 'single_top_run3', 'diboson_run3')
INPUT = Path('/data/leet/FFTutorial/sim_cali_postprocess_1_10/splitByPt')
OUTPUT = Path(__file__).resolve().parent
PT = (20, 40, 60, 140, 400)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=INPUT)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--files", nargs="+", default=SAMPLES,
                        help="exact ROOT file basenames without .root")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    objects, closures = [], []
    categories = wmax_partition_categories(('90',))
    scores = blep_score_category_tokens('cvsb', 'binary', (0.70,))
    for sample in args.files:
        path = args.input_dir / (sample + '.root')
        handle = ROOT.TFile.Open(str(path), 'READ')
        if not handle or handle.IsZombie():
            raise OSError(path)
        seen = set()

        def read(region, name):
            key = f'pTSplits/{region}/{name}'
            h = handle.Get(key)
            if not h or not h.InheritsFrom('TH1') or h.GetDimension() != 1:
                raise RuntimeError(f'{path}:{key}: required TH1 missing/wrong class')
            if h.GetSumw2N() != h.GetNcells():
                raise RuntimeError(f'{path}:{key}: missing SumW2')
            values = [float(h.GetBinContent(i)) for i in range(h.GetNcells())]
            errors2 = [float(h.GetSumw2()[i]) for i in range(h.GetNcells())]
            if not all(math.isfinite(v) for v in values + errors2) or min(errors2) < 0:
                raise RuntimeError(f'{path}:{key}: invalid content/SumW2')
            if key not in seen:
                objects.append(dict(file=str(path), object=key, root_class=h.ClassName(),
                    cells=h.GetNcells(), sumW=sum(values), sumW2=sum(errors2), status='PASS'))
                seen.add(key)
            return h

        def close(label, parent, children):
            if any(c.GetNcells() != parent.GetNcells() or _axis_edges(c.GetXaxis()) != _axis_edges(parent.GetXaxis()) for c in children):
                raise RuntimeError(f'{path}:{label}: incompatible shapes')
            maxw = maxv = 0.0
            for i in range(parent.GetNcells()):
                for quantity, expected, measured in (
                    ('content', parent.GetBinContent(i), sum(c.GetBinContent(i) for c in children)),
                    ('SumW2', parent.GetSumw2()[i], sum(c.GetSumw2()[i] for c in children))):
                    delta = abs(expected - measured)
                    if not math.isclose(expected, measured, rel_tol=1e-7, abs_tol=1e-7):
                        raise RuntimeError(f'{path}:{label}: bin={i} {quantity}: {expected} != {measured}')
                    if quantity == 'content': maxw = max(maxw, delta)
                    else: maxv = max(maxv, delta)
            closures.append(dict(file=str(path), partition=label, bins_with_flows=parent.GetNcells(),
                max_content_difference=maxw, max_sumw2_difference=maxv, status='PASS'))

        try:
            for low, high in zip(PT, PT[1:]):
                for flavour in (None, 'b', 'c', 'l'):
                    suffix = '' if flavour is None else '_' + flavour
                    for wp in PCBT_RANK:
                        region = f'Electron_basic_final_HyPER_B_passPCBTWP{wp}{suffix}'
                        for mlb in (tuple(b[2] for b in MLB_BINS) if wp == '100' else (None,)):
                            name = f'jet_bLep_SV_mass_pt{low}to{high}' + (f'_mLB_{mlb}' if mlb else '') + '_' + region
                            parent = read(region, name)
                            children = []
                            for category in categories:
                                child_region = _electron_category_root_region(region, category)
                                children.append(read(child_region, name.replace(region, child_region)))
                            close(f'A90+X90=Base:{name}', parent, children)
                            if wp == '90':
                                for category, ordinary in zip(categories, children):
                                    score_children = []
                                    for score in scores:
                                        base_region = blep_score_root_region('base', wp, score, flavour)
                                        score_region = _electron_category_root_region(base_region, category)
                                        score_name = blep_score_histoname('HyPER', 'base', wp, score, flavour, (low, high), None).rsplit('/', 1)[-1]
                                        score_children.append(read(score_region, score_name.replace(base_region, score_region)))
                                    close(f'CvsB-low+high+invalid={category.token}:{name}', ordinary, score_children)
        finally:
            handle.Close()
    for filename, rows in [('REQUIRED_OBJECTS.csv', objects), ('CLOSURE_CHECK.csv', closures)]:
        with (args.output_dir / filename).open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader(); writer.writerows(rows)
    print(f'PASS: {len(objects)} exact objects; {len(closures)} saved partitions including flows')


if __name__ == '__main__':
    main()
