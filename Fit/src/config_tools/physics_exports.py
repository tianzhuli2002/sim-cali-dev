"""Inspectable INI and tables from the same resolved model used by TREx."""

import csv
import fnmatch
import json
from pathlib import Path


def _table(path, rows, fields):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(row.get(key), sort_keys=True) if isinstance(row.get(key), (dict, list, tuple)) else row.get(key, '') for key in fields})


def parameter_inventory(norm_factors, samples=()):
    sample_regions = {sample['Sample']: sample['Regions'] for sample in samples}
    pattern_regions = {}

    def affected_regions(block):
        if block.get('Regions'):
            return block['Regions']
        regions = set()
        for pattern in (value.strip() for value in block.get('Samples', '').split(',')):
            if not pattern:
                continue
            if pattern not in pattern_regions:
                matches = [pattern] if pattern in sample_regions else fnmatch.filter(sample_regions, pattern)
                pattern_regions[pattern] = {region.strip() for name in matches
                                            for region in sample_regions[name].split(',') if region.strip()}
            regions.update(pattern_regions[pattern])
        return ', '.join(sorted(regions))

    rows = []
    for block in norm_factors:
        derived = 'Expression' in block or 'Formula' in block
        fixed = str(block.get('Constant', '')).lower() in ('true', '1')
        kind = 'derived' if derived else 'fixed' if fixed else 'Gaussian-constrained' if 'Tau' in block else 'floating'
        rows.append({'name': block['NormFactor'], 'kind': kind,
                     'initial': block.get('Nominal', ''), 'minimum': block.get('Min', ''),
                     'maximum': block.get('Max', ''), 'tau': block.get('Tau', ''),
                     'expression': block.get('Expression', block.get('Formula', '')),
                     'samples': block.get('Samples', ''), 'regions': affected_regions(block)})
    return rows


def write_physics_exports(settings, model, config_path, folder):
    from .arguments_utils import Reader
    from .explain import explain_text
    reader = Reader(settings.settings_file)
    config = reader.config
    # Expand preset/common selections so the saved file cannot change with them.
    for key in ('model', 'common'):
        config.remove_option('fit', key)
    for (section, key), value in getattr(settings, 'effective_ini_values', {}).items():
        if section == 'fit' and key in ('model', 'common'):
            continue
        if not value and not config.has_option(section, key):
            continue
        if not config.has_section(section):
            config.add_section(section)
        config.set(section, key, str(value))
    config.set('paths', 'postprocess_root', str(settings.postprocess_root))
    config.set('paths', 'output_root', str(settings.output_root))
    configs = Path(settings.config_dir)
    configs.mkdir(parents=True, exist_ok=True)
    import io
    text = io.StringIO()
    config.write(text)
    with (configs / 'effective_settings.ini').open('w') as stream:
        stream.write(f"; Fixed MC-statistics settings: {model.job.get('MCstatConstraint')}, threshold {model.job.get('MCstatThreshold')}\n")
        stream.write(text.getvalue().rstrip('\n') + '\n')
    rows = parameter_inventory(model.norm_factors, model.samples)
    _table(folder / 'PARAMETERS.csv', rows, ['name', 'kind', 'initial', 'minimum', 'maximum', 'tau', 'expression', 'samples', 'regions'])
    fields = list(dict.fromkeys(key for region in model.regions for key in region))
    _table(folder / 'REGIONS.csv', model.regions, fields)
    counts = {kind: sum(row['kind'] == kind for row in rows) for kind in ('floating', 'Gaussian-constrained', 'fixed', 'derived')}
    summary = '# Resolved calibration model\n\n' + '```text\n' + explain_text(settings) + '\n```\n\n'
    summary += f'Regions: {len(model.regions)}. NormFactor declarations: {counts}.\n\n'
    summary += 'Derived AntiSF and squared/correction expressions are not independent fitted parameters. '
    summary += 'PARAMETERS.csv records actual TREx declarations and attachments. Gaussian Tau is the inverse relative width.\n\n'
    summary += f"MC statistics: constraint={model.job.get('MCstatConstraint')}, threshold={model.job.get('MCstatThreshold')}. "
    summary += 'Individual MC-statistical nuisances are instantiated during TREx histogram/workspace processing; their count is not inferred from configuration declarations.\n\n'
    summary += 'SF policies are shared between included topologies. AntiSF uses the separately configured bLep, W1, W2 and Z response populations. '
    summary += 'The 100–90 interval remains derived by unitarity.\n'
    (folder / 'MODEL_SUMMARY.md').write_text(summary)
    readme = folder / 'README.md'
    if not readme.exists():
        readme.write_text(
            f"# {settings.fit_name}\n\n"
            "`../../configs/settings.ini` is the editable input as used; `../../configs/effective_settings.ini` "
            "expands its choices and presets; the generated config in `../../configs/` is the exact TREx input. "
            "`MODEL_SUMMARY.md` describes the physics. "
            "`REGIONS.csv` and `PARAMETERS.csv` inventory the generated likelihood.\n\n"
            f"Input products: `{settings.postprocess_root}`.\n\n"
            "From Fit/ after `source setup.sh`, use "
            "`genconfig --settings /absolute/path/settings.ini --explain` to inspect "
            "a configuration. Use a new name and output_root for a variation.\n"
        )
