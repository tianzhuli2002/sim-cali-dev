"""Direct bLep flavour normalisations and their exact pT attachments."""

from __future__ import annotations

from dataclasses import dataclass
import math
import fnmatch

from .fit_settings import BlepNormSettings, BlepWMaxTransferSettings, ParameterSetting

TRANSFER_BOUNDS = (0.3, 3.0)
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


def transfer_specs(settings: BlepWMaxTransferSettings, native_edges) -> tuple[BlepFactorSpec, ...]:
    """Resolve the explicitly requested odds-transfer scope, never per-PCBT rates."""
    specs = []
    for flavour in ("b", "c", "l"):
        intervals = _intervals(settings.pt_bins[flavour])
        groups = (intervals,) if flavour in settings.shared_flavours else tuple((pt,) for pt in intervals)
        for children in groups:
            if any(pt not in _intervals(native_edges) for pt in children):
                raise ValueError(f"WMax transfer requires native pT intervals: {flavour}, {children}")
            interval = (children[0][0], children[-1][1])
            suffix = "" if flavour in settings.shared_flavours else f"_{interval[0]}_{interval[1]}"
            specs.append(BlepFactorSpec(
                f"WAntiMigration_{flavour}{suffix}", flavour, interval, children,
                settings.policies[flavour],
            ))
    return tuple(specs)


def odds_weights(probability: float, odds_ratio: float) -> tuple[float, float]:
    """Pre-tag parent preserving weights; common SFs act subsequently on both sides."""
    if not (math.isfinite(probability) and 0 < probability < 1):
        raise ValueError(f"Invalid nominal WMax probability: {probability}")
    if not (math.isfinite(odds_ratio) and odds_ratio > 0):
        raise ValueError(f"Invalid WMax odds multiplier: {odds_ratio}")
    denominator = 1 - probability + odds_ratio * probability
    return odds_ratio / denominator, 1 / denominator


def odds_correction_expression(probability: float, parameter: str) -> str:
    """Both sides receive this denominator; the independent multiplier attaches to A."""
    odds_weights(probability, 1.0)
    return f"1/(1-({probability:.17g})+{parameter}*({probability:.17g})):{parameter}"


def transfer_sample_groups(args, spec, pt, sample_blocks=None):
    """Exact generated components including every PCBT, mLB and score child."""
    from . import fit_yield_contract, region_splits

    categories = region_splits.active_ttbar_b_enh_partition(args)
    if len(categories) != 2:
        raise ValueError("WMax odds migration requires an exhaustive binary partition")
    blocks = sample_blocks if sample_blocks is not None else fit_yield_contract.generated_sample_blocks(args)
    by_name = {block["Sample"]: block for block in blocks}
    if len(by_name) != len(blocks):
        raise ValueError("Duplicate generated Sample blocks in WMax migration model")
    records = [
        record for wp in ("100", *args.working_points)
        for record in fit_yield_contract.electron_pcbt_histogram_records(
            args, spec.flavour, str(wp), *pt, sample_blocks=blocks
        )
    ]
    records = [{**record, "regions": by_name[record["sample_block"]]["Regions"]} for record in records]
    groups = tuple(tuple(record for record in records
                         if record["sample_block"].endswith("_" + category.token))
                   for category in categories)
    if any(not group for group in groups) or sum(map(len, groups)) != len(records):
        raise ValueError(f"Incomplete WMax migration ownership: {spec.name}, pT={pt}")
    paths = [record["histogram_path"] for record in records]
    if len(paths) != len(set(paths)):
        raise ValueError(f"Duplicate WMax parent components: {spec.name}, pT={pt}")
    return groups


def transfer_source_points(args, spec, pt, sample_blocks=None, *, alternative=False):
    from . import fit_yield_contract, normfactor_policy

    groups = transfer_sample_groups(args, spec, pt, sample_blocks)
    kinds = ("nominal", "alt") if alternative else ("nominal",)
    result = {}
    for kind in kinds:
        source = normfactor_policy.ttbar_source_samples_for_norm(args, kind)
        values = []
        for group in groups:
            points = [fit_yield_contract.sum_histogram_records(args, sample, group) for sample in source]
            values.append(tuple(sum(point[index] for point in points) for index in (0, 1)))
        values = tuple(values)
        if any(not math.isfinite(y) or y <= 0 or not math.isfinite(v) or v < 0 for y, v in values):
            raise ValueError(f"Invalid WMax source populations: {spec.name}, pT={pt}, source={source}, values={values}")
        result[kind] = values
    return result


def transfer_truth_point(args, spec, sample_blocks=None):
    """Alt/nominal odds; a shared scope uses T3's inverse-variance log-odds mean."""
    if args.fit_target != "alt_mc":
        raise ValueError("WMax migration truth requires target=alt_mc")
    points = []
    for pt in spec.children:
        source = transfer_source_points(args, spec, pt, sample_blocks, alternative=True)
        (a, va), (x, vx) = source["nominal"]
        (aa, vaa), (xx, vxx) = source["alt"]
        delta = math.log(aa / xx) - math.log(a / x)
        variance = vaa / aa**2 + vxx / xx**2 + va / a**2 + vx / x**2
        if not math.isfinite(variance) or variance <= 0:
            raise ValueError(f"Invalid WMax log-odds uncertainty: {spec.name}, pT={pt}, variance={variance}")
        points.append((delta, variance))
    weight = sum(1 / variance for _, variance in points)
    delta = sum(delta / variance for delta, variance in points) / weight
    ratio = math.exp(delta)
    return {"ratio": ratio, "ratio_error": ratio / math.sqrt(weight),
            "truth_definition": "alt/nominal A/X odds; inverse-variance mean in log odds for shared pT scope",
            "pt_bins": spec.children, "log_odds_points": points}
