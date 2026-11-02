#!/usr/bin/env python3
"""Clone the candidate workspaces and use piecewise-linear rate interpolation.

The source workspaces are kept read-only. Only the 40 candidate
Zll_CharmCV_PowhegLogit FlexibleInterpVar rate terms are changed; all shape
terms retain their original interpolation code.
"""
from __future__ import annotations

import shutil
from pathlib import Path
import ROOT

CAMPAIGN = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit')
JOB_PREFIX = 'SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_'
SUFFIX = '_cvslall_hier3_sf65_start_1p0'


def workspace_path(root: Path, gen: str) -> tuple[Path, str]:
    job = f'{JOB_PREFIX}{gen}{SUFFIX}'
    return root / 'trex' / job / 'RooStats' / f'{job}_combined_{job}_model.root', job


def main() -> None:
    ROOT.gROOT.SetBatch(True)
    for gen in ('madgraph', 'powheg'):
        source_root = CAMPAIGN / f'exact_{gen}'
        target_root = CAMPAIGN / f'exact_{gen}_rate_linear'
        if target_root.exists():
            raise FileExistsError(target_root)
        source, job = workspace_path(source_root, gen)
        target, _ = workspace_path(target_root, gen)
        if not source.is_file():
            raise FileNotFoundError(source)
        target.parent.mkdir(parents=True, exist_ok=False)
        src_file = ROOT.TFile.Open(str(source), 'READ')
        if not src_file or src_file.IsZombie():
            raise OSError(f'Cannot open source workspace: {source}')
        try:
            src_ws = src_file.Get('combined')
            if not src_ws:
                raise RuntimeError(f'Missing combined workspace in {source}')
            ws = src_ws.Clone('combined')
            if not ws:
                raise RuntimeError(f'Failed cloning workspace {source}')
            alpha_name = 'alpha_Zll_CharmCV_PowhegLogit'
            functions = [obj for obj in ws.allFunctions()
                         if obj.InheritsFrom('RooAbsReal') and alpha_name in
                         [str(v.GetName()) for v in obj.getVariables()]]
            rates = [obj for obj in functions
                     if obj.InheritsFrom('RooStats::HistFactory::FlexibleInterpVar')]
            shapes = [obj for obj in functions if obj.ClassName() == 'PiecewiseInterpolation']
            if len(rates) != 40 or len(shapes) != 40:
                raise RuntimeError(f'{gen}: expected 40 rate and shape terms, got {len(rates)} and {len(shapes)}')
            for obj in rates:
                obj.setAllInterpCodes(0)
            if any(list(obj.interpolationCodes()) != [0] for obj in rates):
                raise RuntimeError(f'{gen}: not all candidate rates changed to code 0')
            # Preserve original shape interpolation code and fail if it differed
            # unexpectedly from the default code 4.
            if any(list(obj.interpolationCodes()) != [4] for obj in shapes):
                raise RuntimeError(f'{gen}: shape interpolation did not retain code 4')
        finally:
            src_file.Close()
        target_file = ROOT.TFile.Open(str(target), 'RECREATE')
        if not target_file or target_file.IsZombie():
            raise OSError(f'Cannot create cloned workspace: {target}')
        try:
            target_file.cd()
            if ws.Write('combined', ROOT.TObject.kOverwrite) <= 0:
                raise OSError(f'Failed writing cloned workspace to {target}')
            target_file.Write()
        finally:
            target_file.Close()
        # Reopen and validate the serialized object, not the in-memory clone.
        check = ROOT.TFile.Open(str(target), 'READ')
        if not check or check.IsZombie():
            raise OSError(f'Cannot reopen serialized workspace: {target}')
        try:
            reopened = check.Get('combined')
            funcs = [obj for obj in reopened.allFunctions()
                     if obj.InheritsFrom('RooAbsReal') and alpha_name in
                     [str(v.GetName()) for v in obj.getVariables()]]
            reread_rates = [obj for obj in funcs if obj.InheritsFrom('RooStats::HistFactory::FlexibleInterpVar')]
            reread_shapes = [obj for obj in funcs if obj.ClassName() == 'PiecewiseInterpolation']
            if len(reread_rates) != 40 or len(reread_shapes) != 40:
                raise RuntimeError(f'{gen}: serialized candidate has {len(reread_rates)} rates and {len(reread_shapes)} shapes')
            if any(list(obj.interpolationCodes()) != [0] for obj in reread_rates):
                raise RuntimeError(f'{gen}: serialized candidate rate codes are not all 0')
            if any(list(obj.interpolationCodes()) != [4] for obj in reread_shapes):
                raise RuntimeError(f'{gen}: serialized candidate shape codes are not all 4')
        finally:
            check.Close()
        src_config = next((source_root / 'trex' / 'configs').glob('*.config'))
        target_config_dir = target_root / 'trex' / 'configs'
        target_config_dir.mkdir(parents=True, exist_ok=False)
        text = src_config.read_text()
        import re
        text, n = re.subn(r'(?m)^  OutputDir: .*$', f'  OutputDir: {target_root / "trex"}', text)
        if n != 1:
            raise RuntimeError(f'{gen}: expected one OutputDir, found {n}')
        target_config = target_config_dir / src_config.name
        target_config.write_text(text)
        source_hist = source_root / 'trex' / job / 'Histograms'
        target_hist = target_root / 'trex' / job / 'Histograms'
        target_hist.parent.mkdir(parents=True, exist_ok=True)
        target_hist.symlink_to(source_hist, target_is_directory=True)
        print(f'{gen}: source={source}; cloned_workspace={target}; config={target_config}; rates=40 code0; shapes=40 code4')


if __name__ == '__main__':
    main()
