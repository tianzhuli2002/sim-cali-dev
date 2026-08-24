#!/usr/bin/env python
from __future__ import annotations

import argparse
from array import array
import csv
from pathlib import Path
import uuid

import matplotlib.pyplot as plt
import numpy as np

DEFAULT_INPUT_DIR = Path('/data/leet/FFTutorial/sim_cali_postprocess_30_7/all')
DEFAULT_OUTPUT_DIR = Path('/data/leet/FFTutorial/sim_cali_postprocess_30_7/diagnostics/prefit_flavour')

COLOURS = {
    'ttbar_b': '#3569a8', 'ttbar_c': '#4b9b63', 'ttbar_l': '#d58b3a',
    'ttbar_other': '#8c8c8c', 'ttbar_ll': '#d58b3a', 'ttbar_lc': '#78aa66',
    'ttbar_cl': '#5d9658', 'ttbar_cc': '#387f54', 'ttbar_lb': '#8eb3d8',
    'ttbar_bl': '#759dcc', 'ttbar_cb': '#5c86bb', 'ttbar_bc': '#426da7',
    'ttbar_bb': '#27588f', 'W_jets_Sherpa': '#b7d9a8',
    'Z_jets_Sherpa': '#eadc96', 'single_top': '#a9d9d9', 'diboson': '#e5b276',
}

LABELS = {
    'ttbar_b': r'$t\bar{t}$, probe $b$', 'ttbar_c': r'$t\bar{t}$, probe $c$',
    'ttbar_l': r'$t\bar{t}$, probe light', 'ttbar_other': r'$t\bar{t}$, other',
    'ttbar_ll': r'$t\bar{t}$, $ll$', 'ttbar_lc': r'$t\bar{t}$, $lc$',
    'ttbar_cl': r'$t\bar{t}$, $cl$', 'ttbar_cc': r'$t\bar{t}$, $cc$',
    'ttbar_lb': r'$t\bar{t}$, $lb$', 'ttbar_bl': r'$t\bar{t}$, $bl$',
    'ttbar_cb': r'$t\bar{t}$, $cb$', 'ttbar_bc': r'$t\bar{t}$, $bc$',
    'ttbar_bb': r'$t\bar{t}$, $bb$', 'W_jets_Sherpa': r'$W$+jets',
    'Z_jets_Sherpa': r'$Z$+jets', 'single_top': 'Single top', 'diboson': 'Diboson',
}


def _hist(ROOT, filename: Path, histname: str, token: str):
    handle = ROOT.TFile.Open(str(filename), 'READ')
    if not handle or handle.IsZombie():
        raise RuntimeError(f'Cannot open {filename}')
    try:
        obj = handle.Get(histname)
        if not obj or not obj.InheritsFrom('TH1'):
            raise RuntimeError(f'Missing TH1 {histname!r} in {filename}')
        clone = obj.Clone(f'{obj.GetName()}_{token}_{uuid.uuid4().hex}')
        clone.SetDirectory(0)
        clone.Sumw2()
        return clone
    finally:
        handle.Close()


def _rebin(hist, variable):
    edges = list(getattr(variable, 'm_rebinning', []) or [])
    factor = int(getattr(variable, 'm_rebin', 1) or 1)
    if edges:
        hist = hist.Rebin(len(edges) - 1, f'{hist.GetName()}_{uuid.uuid4().hex}', array('d', edges))
        hist.SetDirectory(0)
        reference = float(getattr(variable, 'm_perBinNorm', -1))
        if reference > 0:
            for i in range(1, hist.GetNbinsX() + 1):
                width = hist.GetXaxis().GetBinWidth(i)
                if width > 0:
                    scale = reference / width
                    hist.SetBinContent(i, hist.GetBinContent(i) * scale)
                    hist.SetBinError(i, hist.GetBinError(i) * scale)
    elif factor > 1:
        hist.Rebin(factor)
    return hist


def _arrays(hist):
    n = hist.GetNbinsX()
    edges = np.array([hist.GetXaxis().GetBinLowEdge(i) for i in range(1, n + 1)] + [hist.GetXaxis().GetBinUpEdge(n)])
    values = np.array([hist.GetBinContent(i) for i in range(1, n + 1)], dtype=float)
    errors = np.array([hist.GetBinError(i) for i in range(1, n + 1)], dtype=float)
    return edges, values, errors


def _lines(axis, variable):
    for value, label in getattr(variable, 'm_referenceLines', ()):
        axis.axvline(value, color='black', linestyle='--', linewidth=1)
        axis.text(value, 0.98, label, rotation=90, va='top', ha='right', fontsize=8,
                  transform=axis.get_xaxis_transform())


def _truth_names(group):
    if group in {'electron_flavour', 'electron_wp100_flavour'}:
        return ('ttbar_b', 'ttbar_c', 'ttbar_l', 'ttbar_other')
    return ('ttbar_ll', 'ttbar_lc', 'ttbar_cl', 'ttbar_cc', 'ttbar_lb', 'ttbar_bl',
            'ttbar_cb', 'ttbar_bc', 'ttbar_bb', 'ttbar_other')


def _write_csv(path, payload):
    edges = next(iter(payload.values()))[0]
    fields = ['bin_low', 'bin_high']
    for name in payload:
        fields += [name, f'{name}_error']
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for i in range(len(edges) - 1):
            row = {'bin_low': edges[i], 'bin_high': edges[i + 1]}
            for name, (_, values, errors) in payload.items():
                row[name] = values[i]
                row[f'{name}_error'] = errors[i]
            writer.writerow(row)


def _save(fig, base: Path, formats):
    for ext in formats:
        fig.savefig(base.with_suffix(f'.{ext}'), bbox_inches='tight')
    plt.close(fig)


def _yield_plot(variable, payload, output_dir, formats):
    data = payload.get('data')
    mc = [(name, item) for name, item in payload.items() if name != 'data']
    edges = mc[0][1][0]
    widths = np.diff(edges)
    centres = edges[:-1] + widths / 2
    total = np.zeros_like(centres)
    variance = np.zeros_like(centres)
    fig, (axis, ratio) = plt.subplots(2, 1, figsize=(8.3, 7.0), sharex=True,
                                     gridspec_kw={'height_ratios': [3.2, 1], 'hspace': 0.04})
    for name, (_, values, errors) in mc:
        axis.bar(centres, values, width=widths, bottom=total, align='center',
                 color=COLOURS.get(name), edgecolor='black', linewidth=0.3,
                 label=LABELS.get(name, name))
        total += values
        variance += errors ** 2
    total_error = np.sqrt(np.maximum(variance, 0))
    axis.fill_between(edges, np.r_[total-total_error, (total-total_error)[-1]],
                      np.r_[total+total_error, (total+total_error)[-1]], step='post',
                      facecolor='none', edgecolor='black', hatch='////', linewidth=0,
                      label='MC stat. uncertainty')
    if data:
        _, values, errors = data
        axis.errorbar(centres, values, yerr=errors, fmt='o', color='black', markersize=3.5,
                      label='Data', zorder=20)
        r = np.divide(values, total, out=np.full_like(values, np.nan), where=total != 0)
        re = np.divide(errors, np.abs(total), out=np.full_like(errors, np.nan), where=total != 0)
        ratio.errorbar(centres, r, yerr=re, fmt='o', color='black', markersize=3)
    band = np.divide(total_error, np.abs(total), out=np.zeros_like(total_error), where=total != 0)
    ratio.fill_between(edges, np.r_[1-band, 1], np.r_[1+band, 1], step='post', color='grey', alpha=0.25)
    ratio.axhline(1, color='black', linewidth=1)
    ratio.set_ylim(0.5, 1.5)
    ratio.set_ylabel('Data / MC')
    ratio.set_xlabel(variable.m_xLabel)
    axis.set_ylabel('Weighted yield')
    axis.set_title(variable.m_plotLabel)
    if getattr(variable, 'm_logPlot', False):
        axis.set_yscale('log')
    axis.legend(frameon=False, ncol=2, fontsize=8)
    axis.grid(axis='y', alpha=0.2)
    ratio.grid(axis='y', alpha=0.2)
    _lines(axis, variable)
    _save(fig, output_dir / f'{variable.m_name}_yield', formats)


def _shape_plot(variable, payload, output_dir, formats):
    names = [x for x in _truth_names(variable.m_sampleGroup) if x in payload]
    fig, axis = plt.subplots(figsize=(8.3, 5.8))
    for name in names:
        edges, values, _ = payload[name]
        integral = values.sum()
        if integral == 0 or not np.isfinite(integral):
            continue
        shape = values / integral
        axis.step(edges, np.r_[shape, shape[-1]], where='post', linewidth=1.6,
                  color=COLOURS.get(name), label=LABELS.get(name, name))
    axis.set_xlabel(variable.m_xLabel)
    axis.set_ylabel('Normalised shape')
    axis.set_title(f'{variable.m_plotLabel}: truth-component shapes')
    axis.legend(frameon=False, ncol=2, fontsize=8)
    axis.grid(alpha=0.2)
    _lines(axis, variable)
    _save(fig, output_dir / f'{variable.m_name}_truth_shapes', formats)


def _fraction_plot(variable, payload, output_dir, formats):
    names = [x for x in _truth_names(variable.m_sampleGroup) if x in payload]
    edges = payload[names[0]][0]
    total = np.sum(np.stack([payload[name][1] for name in names]), axis=0)
    fig, axis = plt.subplots(figsize=(8.3, 5.8))
    for name in names:
        values = payload[name][1]
        fraction = np.divide(values, total, out=np.full_like(total, np.nan), where=total != 0)
        axis.step(edges, np.r_[fraction, fraction[-1]], where='post', linewidth=1.6,
                  color=COLOURS.get(name), label=LABELS.get(name, name))
    axis.set_ylim(0, 1)
    axis.set_xlabel(variable.m_xLabel)
    axis.set_ylabel(r'Fraction of nominal $t\bar{t}$')
    axis.set_title(f'{variable.m_plotLabel}: truth composition')
    axis.legend(frameon=False, ncol=2, fontsize=8)
    axis.grid(alpha=0.2)
    _lines(axis, variable)
    _save(fig, output_dir / f'{variable.m_name}_truth_fractions', formats)


def render(input_dir, output_dir, groups, formats, skip_missing):
    import ROOT  # type: ignore
    from configInputs import flavourDiagnosticVariables, flavourSampleGroups

    rendered = 0
    for variable in flavourDiagnosticVariables:
        if variable.m_sampleGroup not in groups:
            continue
        payload = {}
        errors = []
        for sample in flavourSampleGroups[variable.m_sampleGroup]:
            try:
                payload[sample.m_name] = _arrays(_rebin(_hist(ROOT, input_dir / sample.m_rootFile,
                                                                  variable.m_histoName, sample.m_name), variable))
            except RuntimeError as error:
                errors.append(str(error))
        if errors:
            message = f'{variable.m_name}:\n  ' + '\n  '.join(errors)
            if skip_missing:
                print(f'SKIP {message}')
                continue
            raise RuntimeError(message)
        target = output_dir / variable.m_sampleGroup
        target.mkdir(parents=True, exist_ok=True)
        _write_csv(target / f'{variable.m_name}.csv', payload)
        _yield_plot(variable, payload, target, formats)
        _shape_plot(variable, payload, target, formats)
        _fraction_plot(variable, payload, target, formats)
        rendered += 1
        print(f'Rendered {variable.m_name}')
    print(f'FLAVOUR PREFIT DIAGNOSTICS: PASS ({rendered} variable(s))')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input-dir', type=Path, default=DEFAULT_INPUT_DIR)
    parser.add_argument('--output-dir', type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument('--groups', default='electron_flavour,electron_wp100_flavour,muon_flavour')
    parser.add_argument('--formats', default='png,pdf')
    parser.add_argument('--skip-missing', action='store_true')
    args = parser.parse_args()
    render(args.input_dir.resolve(), args.output_dir.resolve(),
           {x.strip() for x in args.groups.split(',') if x.strip()},
           tuple(x.strip() for x in args.formats.split(',') if x.strip()),
           args.skip_missing)


if __name__ == '__main__':
    main()
