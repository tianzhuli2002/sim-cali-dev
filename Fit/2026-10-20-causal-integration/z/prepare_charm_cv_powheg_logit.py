#!/usr/bin/env python3
"""Prepare the single source-tied, parent-preserving Powheg charm C×V mode.

Creates an isolated seven-HistoFile overlay and two standalone closure configs.
It does not execute TREx. Existing products are never overwritten.
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import ROOT

HERE = Path(__file__).resolve().parent
FIT = HERE.parents[1]
TOOLS = FIT / '2026-10-18-causal-physics-next/tools'
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(TOOLS))
import zll_cv_analysis as analysis  # noqa: E402
import analyze_zll_causal_oracles as oracle  # noqa: E402
import run_zll_v_oracle_exact_fits as exact  # noqa: E402

CAMPAIGN = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit')
OVERLAY = CAMPAIGN / 'model_overlay'
CONFIGS = HERE / 'exact_configs/charm_cv_powheg_logit'
MODE = 'Zll_CharmCV_PowhegLogit'
UP_SUFFIX = f'__{MODE}Up'
DOWN_SUFFIX = f'__{MODE}Down'
PT_BINS = oracle.PT_BINS
NORMAL_REGIONS = tuple(r for r in oracle.REGIONS if r.kind == 'normal')
REGION_NAMES = tuple(
    f'Zll_SCORE_{r.interval.replace("-", "_")}_{r.child}_{lo}_{hi}'
    for r in NORMAL_REGIONS for lo, hi in PT_BINS
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def c_parent_endpoints(T):
    """Return absolute SumW endpoints over normal C×V cells, keyed by region."""
    endpoints = {}
    audits = []
    for (flav, low, high, kind, wp), regions in analysis.parents().items():
        if flav != 'c' or kind != 'normal':
            continue
        vs, _ = analysis.cat_vector(T, 'Sherpa', 'c', low, high, regions)
        vp, _ = analysis.cat_vector(T, 'Powheg', 'c', low, high, regions)
        Ns, Np = float(vs.sum()), float(vp.sum())
        if Ns <= 0 or Np <= 0 or np.any(vs <= 0) or np.any(vp <= 0):
            raise RuntimeError(f'Non-positive logit support for c/{wp}/{low}-{high}')
        ps, pp = vs / Ns, vp / Np
        log_ratio = np.log(pp / ps)
        # Exact source endpoint and symmetric inverse-logit endpoint. Both are
        # positive and sum to the Sherpa nominal parent yield Ns.
        p_up = pp
        logits_down = np.log(ps) - log_ratio
        logits_down -= np.max(logits_down)
        p_down = np.exp(logits_down)
        p_down /= p_down.sum()
        y_up, y_down = Ns * p_up, Ns * p_down
        if np.any(y_up <= 0) or np.any(y_down <= 0):
            raise RuntimeError(f'Non-positive endpoint cells for c/{wp}/{low}-{high}')
        for i, region in enumerate(regions):
            endpoints[(low, high, region)] = (
                y_down[i * 3:(i + 1) * 3].copy(),
                y_up[i * 3:(i + 1) * 3].copy(),
            )
        audits.append({
            'flavour': 'c', 'wp': wp, 'pt_low': low, 'pt_high': high,
            'sherpa_parent_sumw': Ns, 'powheg_source_sumw': Np,
            'down_endpoint_parent_sumw': float(y_down.sum()),
            'up_endpoint_parent_sumw': float(y_up.sum()),
            'down_min_cell_sumw': float(y_down.min()), 'up_min_cell_sumw': float(y_up.min()),
            'down_parent_residual': float(y_down.sum() - Ns),
            'up_parent_residual': float(y_up.sum() - Ns),
        })
    if len(audits) != 20 or len(endpoints) != 40:
        raise RuntimeError(f'Expected 20 c×pT×PCBT parents and 40 child histograms, got {len(audits)}, {len(endpoints)}')
    return endpoints, audits


def root_mass_ranges(hist):
    if hist.GetNbinsX() == 25:
        return ((1, 1), (2, 13), (14, 25))
    if hist.GetNbinsX() == 3:
        return ((1, 1), (2, 2), (3, 3))
    raise RuntimeError(f'Unexpected mass histogram size {hist.GetNbinsX()}')


def write_endpoint(root_file, path, suffix, target, nominal):
    target_hist = root_file.Get(path)
    if not target_hist or not target_hist.InheritsFrom('TH1') or target_hist.GetDimension() != 1:
        raise RuntimeError(f'Missing/incompatible candidate endpoint source {root_file.GetName()}:{path}')
    if target_hist.GetNbinsX() != 25 or target_hist.GetSumw2N() <= 0:
        raise RuntimeError(f'Unexpected candidate histogram axes/Sumw2: {path}')
    endpoint_path = path + suffix
    if root_file.Get(endpoint_path):
        raise FileExistsError(f'Endpoint already exists: {root_file.GetName()}:{endpoint_path}')
    varied = target_hist.Clone()
    varied.SetDirectory(0)
    # Identity endpoints must preserve signed-weight bins bit-for-bit; a
    # negative background SumW is valid and must not be multiplied or clipped.
    if np.array_equal(np.asarray(target, dtype=float), np.asarray(nominal, dtype=float)):
        folder, name = path.rsplit('/', 1)
        directory = root_file.GetDirectory(folder)
        if not directory:
            raise RuntimeError(f'Missing ROOT directory {folder} in {root_file.GetName()}')
        directory.cd()
        varied.SetName(name + suffix)
        varied.SetTitle(target_hist.GetTitle())
        varied.SetDirectory(directory)
        if varied.Write('', ROOT.TObject.kOverwrite) <= 0:
            raise OSError(f'Failed writing identity endpoint {root_file.GetName()}:{endpoint_path}')
        root_file.cd()
        return varied
    ranges = root_mass_ranges(target_hist)
    for k, (first, last) in enumerate(ranges):
        source_yield = float(nominal[k])
        desired = float(target[k])
        current = math.fsum(float(target_hist.GetBinContent(i)) for i in range(first, last + 1))
        if not math.isclose(current, source_yield, rel_tol=2e-10, abs_tol=1e-8):
            raise RuntimeError(f'Input SumW differs from audited projector for {path}, SV={k}: {current} vs {source_yield}')
        if current <= 0 or desired <= 0:
            raise RuntimeError(f'Cannot scale non-positive input/endpoint for {path}, SV={k}: {current}/{desired}')
        factor = desired / current
        for i in range(first, last + 1):
            varied.SetBinContent(i, target_hist.GetBinContent(i) * factor)
            varied.SetBinError(i, target_hist.GetBinError(i) * factor)
    folder, name = path.rsplit('/', 1)
    directory = root_file.GetDirectory(folder)
    if not directory:
        raise RuntimeError(f'Missing directory {folder} in {root_file.GetName()}')
    directory.cd()
    varied.SetName(name + suffix)
    varied.SetTitle(target_hist.GetTitle())
    varied.SetDirectory(directory)
    if varied.Write('', ROOT.TObject.kOverwrite) <= 0:
        raise OSError(f'Failed writing endpoint {root_file.GetName()}:{endpoint_path}')
    root_file.cd()
    return varied


def add_file_endpoints(path: Path, is_sherpa: bool, endpoints, T):
    f = ROOT.TFile.Open(str(path), 'UPDATE')
    if not f or f.IsZombie():
        raise OSError(f'Cannot open HistoFile for endpoint writing: {path}')
    rows = []
    try:
        for region in NORMAL_REGIONS:
            for low, high in PT_BINS:
                key = ('c', low, high, region)
                hist_path = oracle.hist_path(region, 'c', low, high)
                nominal = T[('Sherpa', 'c', low, high, region)][0]
                if not is_sherpa:
                    # Common samples are identity endpoints. Their yields are
                    # independent of the Sherpa Z+jets charm template.
                    source_hist = f.Get(hist_path)
                    if not source_hist or not source_hist.InheritsFrom('TH1'):
                        raise RuntimeError(f'Missing common-background nominal: {path}:{hist_path}')
                    nominal = np.asarray([
                        math.fsum(float(source_hist.GetBinContent(i)) for i in range(first, last + 1))
                        for first, last in root_mass_ranges(source_hist)
                    ], dtype=float)
                if is_sherpa:
                    down, up = endpoints[(low, high, region)]
                else:
                    down = up = nominal.copy()
                hd = write_endpoint(f, hist_path, DOWN_SUFFIX, down, nominal)
                hu = write_endpoint(f, hist_path, UP_SUFFIX, up, nominal)
                def grouped(h):
                    out = []
                    for first, last in root_mass_ranges(h):
                        out.append(math.fsum(float(h.GetBinContent(i)) for i in range(first, last + 1)))
                    return out
                nom_hist = f.Get(hist_path)
                for tag, h, expected in (('Down', hd, down), ('Up', hu, up)):
                    observed = grouped(h)
                    if not np.allclose(observed, expected, rtol=1e-10, atol=1e-8):
                        raise RuntimeError(f'Endpoint SumW mismatch {path}:{hist_path}:{tag}')
                rows.append({'hist_path': hist_path, 'file': str(path), 'is_sherpa_zjets': is_sherpa,
                             'down_sumw': json.dumps(grouped(hd)), 'up_sumw': json.dumps(grouped(hu)),
                             'nominal_sumw': json.dumps(grouped(nom_hist))})
        f.Write()
    finally:
        f.Close()
    return rows


def main():
    config_roots = [CAMPAIGN / f'exact_{gen.lower()}' for gen in ('MadGraph', 'Powheg')]
    if OVERLAY.exists() or any(p.exists() for p in config_roots):
        raise FileExistsError(f'Refusing to overwrite existing selected candidate products: {OVERLAY} or {config_roots}')
    T, B = analysis.load_templates()
    endpoints, parents = c_parent_endpoints(T)
    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        expected_hashes = {sample: sha256(oracle.INPUTS / f'{sample}_run3.root')
                           for sample in (*oracle.PRIMARY.values(), *oracle.COMMON)}
    finally:
        for f in files.values():
            f.Close()
    OVERLAY.mkdir(parents=True, exist_ok=False)
    all_rows = []
    file_audits = {}
    model_samples = (oracle.PRIMARY['Sherpa'], *oracle.COMMON)
    for sample in model_samples:
        source = oracle.INPUTS / f'{sample}_run3.root'
        dest = OVERLAY / source.name
        shutil.copy2(source, dest)
        rows = add_file_endpoints(dest, sample == oracle.PRIMARY['Sherpa'], endpoints, T)
        all_rows.extend(rows)
        file_audits[sample] = {'input': str(source), 'overlay': str(dest),
                               'source_sha256': expected_hashes[sample], 'overlay_sha256': sha256(dest),
                               'n_endpoint_pairs': len(rows)}
    for sample in (oracle.PRIMARY['MadGraph'], oracle.PRIMARY['Powheg']):
        source = oracle.INPUTS / f'{sample}_run3.root'
        (OVERLAY / source.name).symlink_to(source.resolve())
        file_audits[sample] = {'input': str(source), 'symlink_target': str(source.resolve()),
                               'source_sha256': expected_hashes[sample]}
    endpoint_csv = HERE / 'results/ZLL_CHARM_POWHEG_LOGIT_ENDPOINT_AUDIT.csv'
    if endpoint_csv.exists():
        raise FileExistsError(endpoint_csv)
    import pandas as pd
    pd.DataFrame(all_rows).to_csv(endpoint_csv, index=False)
    parent_csv = HERE / 'results/ZLL_CHARM_POWHEG_LOGIT_PARENT_AUDIT.csv'
    if parent_csv.exists():
        raise FileExistsError(parent_csv)
    pd.DataFrame(parents).to_csv(parent_csv, index=False)
    config_hashes = {}
    for gen in ('MadGraph', 'Powheg'):
        source_config = oracle.config_path(gen)
        fit_id = f'zll_causal_sherpa_{gen.lower()}_cvslall_hier3_sf65_start_1p0'
        local_trex = CAMPAIGN / f'exact_{gen.lower()}' / 'trex'
        config = local_trex / 'configs' / source_config.name
        sha = exact.rewrite_config(source_config, local_trex, OVERLAY, config)
        block = (f'\nSystematic: {MODE}\n'
                 '  Title: Powheg-derived parent-normalized charm CvsLight × SV response\n'
                 '  Type: HISTO\n'
                 f'  HistoNameSufUp: {UP_SUFFIX}\n'
                 f'  HistoNameSufDown: {DOWN_SUFFIX}\n'
                 '  Samples: Zll_c_jets_pass_*\n'
                 f'  Regions: {",".join(REGION_NAMES)}\n')
        config.write_text(config.read_text(encoding='utf-8') + block, encoding='utf-8')
        text = config.read_text(encoding='utf-8')
        for setting in ('SystPruningNorm', 'SystPruningShape'):
            import re
            pattern = re.compile(rf'(?m)^(\s*{setting}:\s*)[^\r\n]+$')
            text, replacements = pattern.subn(r'\g<1>0', text)
            if replacements != 1:
                raise RuntimeError(f'Expected one {setting} in source config {source_config}, got {replacements}')
        config.write_text(text, encoding='utf-8')
        text = config.read_text(encoding='utf-8')
        if text.count(f'Systematic: {MODE}') != 1 or text.count(f'HistoNameSufUp: {UP_SUFFIX}') != 1:
            raise RuntimeError(f'Candidate config systematic malformed: {config}')
        config_hashes[gen] = {'config': str(config), 'sha256': sha, 'appended_config_sha256': sha256(config),
                              'source_config': str(source_config), 'fit_id': fit_id,
                              'expected_normal_regions': len(REGION_NAMES), 'model_histo_files': len(model_samples)}
    provenance = {
        'candidate': MODE,
        'classification': 'ENDPOINTS_PREPARED_NOT_EXACT_FIT',
        'physical_scope': 'truth-charm Z+jets sample; 20 normal truth-charm×pT×PCBT parent distributions; HIER3 and common background templates identity',
        'endpoint_definition': 'Up = Powheg normalized C×V shape relative to Sherpa; Down = inverse-logit reflection around Sherpa; each parent total fixed to Sherpa nominal',
        'endpoint_histogram_pairs_per_model_histo_file': len(REGION_NAMES),
        'parent_audit_rows': len(parents), 'model_histo_files': file_audits,
        'configs': config_hashes,
        'endpoint_audit_csv': str(endpoint_csv), 'parent_audit_csv': str(parent_csv),
        'source_partition_provenance': str(oracle.RESULTS / 'ZLL_JOINT_RESPONSE_PROVENANCE.json'),
    }
    prov = CAMPAIGN / 'PREPARATION_PROVENANCE.json'
    prov.write_text(json.dumps(provenance, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(provenance, indent=2))


if __name__ == '__main__':
    main()
