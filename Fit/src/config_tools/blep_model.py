"""Direct bLep flavour normalisations and their exact pT attachments."""

from __future__ import annotations

from dataclasses import dataclass
import math
import fnmatch

from .fit_settings import BlepNormSettings, ParameterSetting

BACKGROUND_PREFIX = 'blepBackground_'


def process_owned_samples(args, samples):
    """Resolve partitioned bLep ttbar and backgrounds into separate processes.

    Both no-transfer and transfer controls have identical sample inventories.
    Data observations and the unpartitioned workflow retain their definitions.
    """
    from . import normfactor_policy, region_splits
    if not region_splits.active_ttbar_b_enh_partition(args):
        return samples
    primary, = normfactor_policy.ttbar_source_samples_for_norm(args, 'nominal')
    resolved = []
    for sample in samples:
        if sample['Type'].upper() == 'DATA' or 'WMax2_' not in sample['Sample']:
            resolved.append(sample)
            continue
        sources = [s.strip() for s in sample['HistoFiles'].split(',')]
        if sources.count(primary) != 1 or len(set(sources)) != len(sources):
            raise ValueError(f"Invalid bLep process ownership: {sample['Sample']}, sources={sources}, primary={primary}")
        resolved.append({**sample, 'HistoFiles': primary})
        backgrounds = [s for s in sources if s != primary]
        if backgrounds:
            resolved.append({**sample, 'Sample': BACKGROUND_PREFIX + sample['Sample'],
                             'HistoFiles': ', '.join(backgrounds), 'Type': 'BACKGROUND',
                             'Title': 'background ' + sample['Title']})
    return resolved


def attach_shared_background_factors(factors, samples):
    """Backgrounds share tagging and parent rates, but never ttbar migration."""
    names = {s['Sample'] for s in samples}
    for block in factors:
        name = block['NormFactor']
        if not name.startswith(('SF', 'AntiSF', 'Norm_bLep_')):
            continue
        patterns = [p.strip() for p in block.get('Samples', '').split(',') if p.strip()]
        additions = sorted(background for background in names if background.startswith(BACKGROUND_PREFIX)
                           and any(fnmatch.fnmatchcase(background.removeprefix(BACKGROUND_PREFIX), p)
                                   for p in patterns)
                           and not any(fnmatch.fnmatchcase(background, p) for p in patterns))
        if additions:
            block['Samples'] = ', '.join(patterns + additions)
    return factors


@dataclass(frozen=True)
class BlepFactorSpec:
    name: str
    flavour: str
    interval: tuple[int, int]
    children: tuple[tuple[int, int], ...]
    setting: ParameterSetting


def _intervals(edges):
    return tuple((int(low), int(high)) for low, high in zip(edges[:-1], edges[1:]))


def factor_specs(settings: BlepNormSettings, native_edges) -> tuple[BlepFactorSpec, ...]:
    native = _intervals(native_edges)
    specs = []
    for flavour in ("b", "c", "l"):
        for interval in _intervals(settings.pt_bins(flavour)):
            children = tuple(
                child for child in native
                if interval[0] <= child[0] and child[1] <= interval[1]
            )
            if not children or children[0][0] != interval[0] or children[-1][1] != interval[1]:
                raise ValueError(f"Incomplete bLep pT coverage for {flavour} {interval}")
            specs.append(BlepFactorSpec(
                f"Norm_bLep_{flavour}_{interval[0]}_{interval[1]}",
                flavour, interval, children, settings.setting(flavour),
            ))
    return tuple(specs)
