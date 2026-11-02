#!/usr/bin/env python3
"""Copy complete candidate workspace files and patch only candidate rate morphs."""
from __future__ import annotations
import csv
import re
import shutil
from pathlib import Path
import ROOT

CAMPAIGN = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit')
HERE = Path(__file__).resolve().parent
JOB_PREFIX = 'SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_'
SUFFIX = '_cvslall_hier3_sf65_start_1p0'
ALPHA = 'alpha_Zll_CharmCV_PowhegLogit'


def inventory(f):
    return {str(k.GetName()): str(k.GetClassName()) for k in f.GetListOfKeys()}


def candidate_morphs(ws):
    functions = [obj for obj in ws.allFunctions()
                 if obj.InheritsFrom('RooAbsReal') and ALPHA in
                 [str(v.GetName()) for v in obj.getVariables()]]
    rates = [obj for obj in functions if obj.InheritsFrom('RooStats::HistFactory::FlexibleInterpVar')]
    shapes = [obj for obj in functions if obj.ClassName() == 'PiecewiseInterpolation']
    return rates, shapes


def main():
    ROOT.gROOT.SetBatch(True)
    report = []
    for gen in ('madgraph', 'powheg'):
        job = f'{JOB_PREFIX}{gen}{SUFFIX}'
        source_root = CAMPAIGN / f'exact_{gen}'
        target_root = CAMPAIGN / f'exact_{gen}_rate_linear_root637_copy2'
        if target_root.exists():
            raise FileExistsError(target_root)
        source = source_root / 'trex' / job / 'RooStats' / f'{job}_combined_{job}_model.root'
        source_file = ROOT.TFile.Open(str(source), 'READ')
        if not source_file or source_file.IsZombie():
            raise OSError(f'Cannot open source workspace: {source}')
        before = inventory(source_file)
        measurement_key = job
        source_measurement = source_file.Get(measurement_key)
        source_ws = source_file.Get('combined')
        if not source_measurement or not source_ws:
            raise RuntimeError(f'Source lacks measurement key {measurement_key}/combined: {source}; keys={before}')
        source_measurement_class = str(source_measurement.ClassName())
        rates0, shapes0 = candidate_morphs(source_ws)
        if len(rates0) != 40 or len(shapes0) != 40:
            raise RuntimeError(f'{gen}: source has {len(rates0)} rates, {len(shapes0)} shapes')
        source_file.Close()

        out_trex = target_root / 'trex'
        out_trex.mkdir(parents=True, exist_ok=False)
        target_job = out_trex / job
        (target_job / 'RooStats').mkdir(parents=True, exist_ok=False)
        (target_job / 'Histograms').symlink_to(source_root / 'trex' / job / 'Histograms', target_is_directory=True)
        target = target_job / 'RooStats' / source.name
        shutil.copy2(source, target)
        clone_file = ROOT.TFile.Open(str(target), 'UPDATE')
        if not clone_file or clone_file.IsZombie():
            raise OSError(f'Cannot update complete-file clone: {target}')
        ws = clone_file.Get('combined')
        measurement = clone_file.Get(measurement_key)
        if not ws or not measurement or str(measurement.ClassName()) != source_measurement_class:
            raise RuntimeError(f'{gen}: complete-file clone lost measurement/combined before patch')
        rates, shapes = candidate_morphs(ws)
        if len(rates) != 40 or len(shapes) != 40:
            raise RuntimeError(f'{gen}: clone has {len(rates)} rates, {len(shapes)} shapes')
        for rate in rates:
            rate.setAllInterpCodes(0)
        if any(list(obj.interpolationCodes()) != [0] for obj in rates):
            raise RuntimeError(f'{gen}: rate code0 failed before serialization')
        if any(list(obj.interpolationCodes()) != [4] for obj in shapes):
            raise RuntimeError(f'{gen}: shape code4 changed unexpectedly')
        if ws.Write('combined', ROOT.TObject.kOverwrite) <= 0:
            raise OSError(f'{gen}: failed writing combined workspace in clone')
        clone_file.Flush()
        clone_file.Close()

        check = ROOT.TFile.Open(str(target), 'READ')
        if not check or check.IsZombie():
            raise OSError(f'{gen}: cannot reopen complete-file clone')
        after = inventory(check)
        ws = check.Get('combined')
        measurement = check.Get(measurement_key)
        if not ws or not measurement:
            raise RuntimeError(f'{gen}: serialized clone missing measurement/combined; keys={after}')
        missing_or_changed = {k: before[k] for k in before if after.get(k) != before[k]}
        if missing_or_changed:
            raise RuntimeError(f'{gen}: original ROOT keys missing/changed: {missing_or_changed}; after={after}')
        if str(measurement.ClassName()) != source_measurement_class:
            raise RuntimeError(f'{gen}: measurement class changed {source_measurement_class}->{measurement.ClassName()}')
        rates, shapes = candidate_morphs(ws)
        if len(rates) != 40 or len(shapes) != 40:
            raise RuntimeError(f'{gen}: serialized clone has {len(rates)} rates, {len(shapes)} shapes')
        if any(list(obj.interpolationCodes()) != [0] for obj in rates):
            raise RuntimeError(f'{gen}: serialized rates did not retain code0')
        if any(list(obj.interpolationCodes()) != [4] for obj in shapes):
            raise RuntimeError(f'{gen}: serialized shapes did not retain code4')
        check.Close()

        source_config = next((source_root / 'trex' / 'configs').glob('*.config'))
        text = source_config.read_text()
        text, n = re.subn(r'(?m)^  OutputDir: .*$', f'  OutputDir: {out_trex}', text)
        if n != 1:
            raise RuntimeError(f'{gen}: expected one OutputDir in source config, got {n}')
        config_dir = out_trex / 'configs'
        config_dir.mkdir(exist_ok=False)
        config = config_dir / source_config.name
        config.write_text(text)
        for key, cls in before.items():
            report.append({'generator': gen, 'root_runtime': ROOT.gROOT.GetVersion(), 'state': 'source_and_clone',
                           'key': key, 'class': cls, 'measurement_class': source_measurement_class,
                           'candidate_rates': 40, 'rate_code': 0, 'candidate_shapes': 40, 'shape_code': 4,
                           'source': str(source), 'clone': str(target), 'config': str(config)})
        print(f'{gen}: ROOT {ROOT.gROOT.GetVersion()}; key inventory preserved ({len(before)} keys), '
              f'measurement={source_measurement_class}; rates=40 code0; shapes=40 code4; clone={target}')
    out_csv = HERE / 'results/ZLL_CHARM_POWHEG_LOGIT_ROOT637_COPY2_CLONE_KEYS.csv'
    if out_csv.exists():
        raise FileExistsError(out_csv)
    with out_csv.open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(report[0]))
        writer.writeheader()
        writer.writerows(report)
    print(f'wrote {out_csv}')


if __name__ == '__main__':
    main()
