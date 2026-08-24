#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path
import uuid

DEFAULT_INPUT = Path('/data/leet/FFTutorial/sim_cali_postprocess_30_7/all/ttbar_nonallhad_run3.root')

EXTRACTIONS = {
    'electron_b': ('Electron_basic_final_HyPER_B_b', 'Electron_basic_final_HyPER_B', 'ttbar_nonallhad_electron_b_run3.root'),
    'electron_c': ('Electron_basic_final_HyPER_B_c', 'Electron_basic_final_HyPER_B', 'ttbar_nonallhad_electron_c_run3.root'),
    'electron_l': ('Electron_basic_final_HyPER_B_l', 'Electron_basic_final_HyPER_B', 'ttbar_nonallhad_electron_l_run3.root'),
    'electron_wp100_b': ('Electron_basic_final_HyPER_B_passPCBTWP100_b', 'Electron_basic_final_HyPER_B_passPCBTWP100', 'ttbar_nonallhad_electron_wp100_b_run3.root'),
    'electron_wp100_c': ('Electron_basic_final_HyPER_B_passPCBTWP100_c', 'Electron_basic_final_HyPER_B_passPCBTWP100', 'ttbar_nonallhad_electron_wp100_c_run3.root'),
    'electron_wp100_l': ('Electron_basic_final_HyPER_B_passPCBTWP100_l', 'Electron_basic_final_HyPER_B_passPCBTWP100', 'ttbar_nonallhad_electron_wp100_l_run3.root'),
    'muon_ll': ('Muon_basic_final_HyPER_B_ll', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_ll_run3.root'),
    'muon_lc': ('Muon_basic_final_HyPER_B_lc', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_lc_run3.root'),
    'muon_cl': ('Muon_basic_final_HyPER_B_cl', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_cl_run3.root'),
    'muon_cc': ('Muon_basic_final_HyPER_B_cc', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_cc_run3.root'),
    'muon_bb': ('Muon_basic_final_HyPER_B_bb', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_bb_run3.root'),
    'muon_bc': ('Muon_basic_final_HyPER_B_bc', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_bc_run3.root'),
    'muon_cb': ('Muon_basic_final_HyPER_B_cb', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_cb_run3.root'),
    'muon_bl': ('Muon_basic_final_HyPER_B_bl', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_bl_run3.root'),
    'muon_lb': ('Muon_basic_final_HyPER_B_lb', 'Muon_basic_final_HyPER_B', 'ttbar_nonallhad_muon_lb_run3.root'),
}

RESIDUALS = {
    'electron_other': ('Electron_basic_final_HyPER_B', ('electron_b', 'electron_c', 'electron_l'), 'ttbar_nonallhad_electron_other_run3.root'),
    'electron_wp100_other': ('Electron_basic_final_HyPER_B_passPCBTWP100', ('electron_wp100_b', 'electron_wp100_c', 'electron_wp100_l'), 'ttbar_nonallhad_electron_wp100_other_run3.root'),
    'muon_other': ('Muon_basic_final_HyPER_B', ('muon_ll', 'muon_lc', 'muon_cl', 'muon_cc', 'muon_bb', 'muon_bc', 'muon_cb', 'muon_bl', 'muon_lb'), 'ttbar_nonallhad_muon_other_run3.root'),
}


def _walk(directory, prefix=''):
    for key in directory.GetListOfKeys():
        obj = key.ReadObj()
        name = key.GetName()
        relative = f'{prefix}/{name}' if prefix else name
        if obj.InheritsFrom('TDirectory'):
            yield from _walk(obj, relative)
        else:
            yield relative, obj


def _mkdirs(root, relative):
    current = root
    for token in [x for x in relative.split('/') if x]:
        child = current.GetDirectory(token)
        if not child:
            child = current.mkdir(token)
        if not child:
            raise RuntimeError(f'Cannot create ROOT directory {relative!r}')
        current = child
    return current


def _write_object(root, relative, obj):
    directory_name, _, name = relative.rpartition('/')
    destination = _mkdirs(root, directory_name)
    destination.cd()
    clone = obj.Clone(name)
    if not clone:
        raise RuntimeError(f'Cannot clone {relative!r}')
    if clone.InheritsFrom('TH1'):
        clone.SetDirectory(destination)
    if clone.Write(name) <= 0:
        raise RuntimeError(f'Cannot write {relative!r}')


def _canonical_map(source_dir, source_region, target_region):
    output = {}
    for relative, obj in _walk(source_dir):
        canonical = relative.replace(source_region, target_region)
        output[canonical] = obj
    return output


def _validate(ROOT, path, region):
    handle = ROOT.TFile.Open(str(path), 'READ')
    if not handle or handle.IsZombie():
        raise RuntimeError(f'Cannot open output {path}')
    try:
        directory = handle.Get(f'NOSYS/{region}')
        if not directory or not directory.InheritsFrom('TDirectory'):
            raise RuntimeError(f'Missing NOSYS/{region} in {path}')
        if sum(1 for _ in _walk(directory)) == 0:
            raise RuntimeError(f'No ROOT objects under NOSYS/{region} in {path}')
    finally:
        handle.Close()


def _publish_component(ROOT, source_dir, source_region, target_region, target):
    temporary = target.with_name(f'.{target.name}.tmp-{uuid.uuid4().hex}')
    output = ROOT.TFile.Open(str(temporary), 'RECREATE')
    if not output or output.IsZombie():
        raise RuntimeError(f'Cannot create {temporary}')
    try:
        nosys = output.mkdir('NOSYS')
        destination = nosys.mkdir(target_region) if nosys else None
        if not destination:
            raise RuntimeError(f'Cannot create NOSYS/{target_region}')
        for relative, obj in _walk(source_dir):
            _write_object(destination, relative.replace(source_region, target_region), obj)
    finally:
        output.Close()
    try:
        _validate(ROOT, temporary, target_region)
        temporary.replace(target)
    finally:
        if temporary.exists():
            temporary.unlink()


def _publish_residual(ROOT, source, component_maps, region, component_keys, target):
    inclusive = source.Get(f'NOSYS/{region}')
    if not inclusive or not inclusive.InheritsFrom('TDirectory'):
        raise RuntimeError(f'Missing NOSYS/{region}')
    temporary = target.with_name(f'.{target.name}.tmp-{uuid.uuid4().hex}')
    output = ROOT.TFile.Open(str(temporary), 'RECREATE')
    if not output or output.IsZombie():
        raise RuntimeError(f'Cannot create {temporary}')
    written = 0
    skipped = 0
    try:
        nosys = output.mkdir('NOSYS')
        destination = nosys.mkdir(region) if nosys else None
        if not destination:
            raise RuntimeError(f'Cannot create NOSYS/{region}')
        maps = [component_maps[key] for key in component_keys]
        for relative, obj in _walk(inclusive):
            if not obj.InheritsFrom('TH1') or not all(relative in mapping for mapping in maps):
                skipped += 1
                continue
            residual = obj.Clone(f'residual_{uuid.uuid4().hex}')
            residual.SetDirectory(0)
            residual.Sumw2()
            for mapping in maps:
                residual.Add(mapping[relative], -1.0)
            _write_object(destination, relative, residual)
            written += 1
    finally:
        output.Close()
    try:
        _validate(ROOT, temporary, region)
        temporary.replace(target)
    finally:
        if temporary.exists():
            temporary.unlink()
    return written, skipped


def extract(input_file: Path, output_dir: Path):
    import ROOT  # type: ignore

    input_file = input_file.resolve()
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    source = ROOT.TFile.Open(str(input_file), 'READ')
    if not source or source.IsZombie():
        raise RuntimeError(f'Cannot open {input_file}')
    component_maps = {}
    try:
        for key, (source_region, target_region, filename) in EXTRACTIONS.items():
            source_dir = source.Get(f'NOSYS/{source_region}')
            if not source_dir or not source_dir.InheritsFrom('TDirectory'):
                raise RuntimeError(f'Missing NOSYS/{source_region} in {input_file}')
            target = output_dir / filename
            _publish_component(ROOT, source_dir, source_region, target_region, target)
            component_maps[key] = _canonical_map(source_dir, source_region, target_region)
            print(f'Extracted {key}: {target}')
        for key, (region, component_keys, filename) in RESIDUALS.items():
            target = output_dir / filename
            written, skipped = _publish_residual(ROOT, source, component_maps, region, component_keys, target)
            print(f'Constructed {key}: written={written}, skipped={skipped}: {target}')
    finally:
        source.Close()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input-file', type=Path, default=DEFAULT_INPUT)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--list', action='store_true')
    args = parser.parse_args()
    if args.list:
        for key, (source, target, filename) in EXTRACTIONS.items():
            print(f'{key:22s} NOSYS/{source} -> NOSYS/{target} -> {filename}')
        for key, (region, _, filename) in RESIDUALS.items():
            print(f'{key:22s} residual under NOSYS/{region} -> {filename}')
        return
    extract(args.input_file, args.output_dir or args.input_file.parent)


if __name__ == '__main__':
    main()
