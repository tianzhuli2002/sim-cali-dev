"""Yield-preserving migration of valid D1c low/high fitted flavour cells."""

from __future__ import annotations

import math

from . import region_splits, wprobe_model
from .region_renderer import cl_enhanced_sv_mass_binning
from .yield_io import FittedSampleYieldReader


def migration_weights(f, mu):
    if not math.isfinite(f) or not 0 < f < 1 or not math.isfinite(mu) or mu <= 0:
        raise ValueError(f"D1c migration requires 0<f<1, mu>0; f={f}, mu={mu}")
    denominator = 1 - f + mu * f
    return 1 / denominator, mu / denominator


def exclusion_reason(points, min_neff):
    for category, (value, variance) in points.items():
        if not math.isfinite(value) or not math.isfinite(variance):
            return f"{category}: non-finite Sumw/Sumw2"
        if value <= 0 or variance <= 0:
            return f"{category}: non-positive Sumw/Sumw2"
        if value * value / variance < min_neff:
            return f"{category}: Neff below {min_neff:g}"
    return ""


def fitted_cells(args, sample_blocks=None):
    """Pair only exact generated D1c samples; names come from the renderer."""
    if sample_blocks is None:
        raise RuntimeError("D1c migration requires explicit generated sample blocks")
    blocks = {block["Sample"]: block for block in sample_blocks}
    if len(blocks) != len(sample_blocks):
        raise ValueError("Duplicate generated Sample names")
    categories = region_splits.wprobe_score_categories(args)
    low, high, invalid = categories
    native = tuple(tuple(pt) for pt in args.jet_pt.values())
    for w1, w2 in region_splits.wprobe_score_pairs(args):
        edges = tuple(float(x) for x in cl_enhanced_sv_mass_binning(w1, w2).split(","))
        for pt1, pt2 in wprobe_model.native_pair_cells(native):
            for flavour in region_splits.W_PROBE_PAIR_FLAVOURS:
                pair = []
                for category in (low, high):
                    name = region_splits.compact_wprobe_score_sample_name(w1, w2, category, flavour, pt1, pt2)
                    if name not in blocks or blocks[name]["Type"] == "DATA":
                        raise ValueError(f"Missing exact D1c fitted flavour sample {name}")
                    pair.append(blocks[name])
                if pair[0]["HistoFiles"] != pair[1]["HistoFiles"]:
                    raise ValueError(f"D1c low/high source composition differs: {pair}")
                yield {
                    "parent": f"{w1}x{w2}", "w1_pt": pt1, "w2_pt": pt2,
                    "flavour": flavour, "low": pair[0], "high": pair[1], "edges": edges,
                }


def build_factors(args, reader=None, sample_blocks=None):
    settings = getattr(args, "d1c_migration", None)
    if settings is None:
        return []
    if reader is None:
        with FittedSampleYieldReader(args.split_dir) as source:
            return build_factors(args, source, sample_blocks=sample_blocks)
    factors, bases, audit = [], {}, []
    for cell in fitted_cells(args, sample_blocks=sample_blocks):
        points = {cat: reader(cell[cat], cell["edges"]) for cat in ("low", "high")}
        reason = exclusion_reason(points, settings.min_neff)
        record = {key: cell[key] for key in ("parent", "w1_pt", "w2_pt", "flavour")}
        record.update({"low_sample": cell["low"]["Sample"], "high_sample": cell["high"]["Sample"],
                       "histofiles": cell["low"]["HistoFiles"], "exclusion": reason})
        for category, (value, variance) in points.items():
            record.update({f"{category}_sumw": value, f"{category}_sumw2": variance,
                           f"{category}_neff": value * value / variance if variance > 0 else None})
        audit.append(record)
        if reason:
            continue
        low, high = points["low"][0], points["high"][0]
        f = high / (high + low)
        if not 0 < f < 1:
            raise ValueError(f"Unrepresentable D1c fraction: {record}")
        mu = "D1cMig" if settings.model == "global" else "D1cMig_PCBT" + cell["parent"].replace("x", "_PCBT")
        record.update({"fraction_high": f, "parameter": mu})
        bases.setdefault(mu, []).extend(cell[cat]["Sample"] for cat in ("low", "high"))
        # The independent mu multiplies BOTH children. These deterministic
        # corrections give total weights wL=1/d and wH=mu/d, d=1-f+mu*f.
        denominator = f"(1-({f:.17g})+{mu}*({f:.17g}))"
        for category in ("low", "high"):
            expression = f"1/({mu}*{denominator})" if category == "low" else f"1/{denominator}"
            factors.append({"NormFactor": "D1cCorr_" + cell[category]["Sample"],
                            "Nominal": 1, "Min": 0, "Max": 1000,
                            "Samples": cell[category]["Sample"], "Expression": f"{expression}:{mu}"})
    setting = settings.parameter
    independent = []
    for name, samples in bases.items():
        value = setting.fixed_value if setting.mode == "fixed" else 1.0
        block = {"NormFactor": name, "Nominal": value, "Min": min(0.05, value),
                 "Max": max(5.0, value), "Samples": ", ".join(samples)}
        if setting.mode == "fixed":
            block["Constant"] = "TRUE"
        if setting.mode == "gaussian":
            block["Tau"] = setting.tau
        independent.append(block)
    args.d1c_migration_audit[:] = audit
    print(f"D1c migration: {len(bases)} base parameters, {len(audit) - sum(bool(x['exclusion']) for x in audit)}/{len(audit)} active cells")
    return independent + factors
