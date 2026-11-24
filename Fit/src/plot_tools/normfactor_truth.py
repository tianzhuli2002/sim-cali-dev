"""Plot fitted normalisation factors and conditional responses with MC references."""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from fnmatch import fnmatchcase
import math

from config_tools import fit_paths, settings as settings_module
from config_tools.efficiency import Efficiencies, check_mapping_provenance, source_files, weighted_efficiency
from config_tools.model import BLEP_DB_CHILDREN, ZLL_DB_CHILDREN, build_model, zll_parent_histogram
from config_tools.normfactor_semantics import describe_normfactor
from config_tools.parameters import blep_norm_blocks, bottom_response_blocks, mlb_tilt_blocks, wprobe_norm_blocks, zll_norm_blocks
from config_tools.trex_config import parse_config
from plot_tools.sf_plot_style import save_figure_formats
from plot_tools.sf_result_lookup import _read_constant_normfactor, read_fit_result_parameter


def _sum(points):
    value = variance = 0.0
    for y, v in points:
        value += y
        variance += v
    return value, variance


def _ratio(numerator, denominator):
    n, nv = numerator
    d, dv = denominator
    if n < 0 or d <= 0:
        return None
    value = n / d
    return value, (nv + value * value * dv) / (d * d)


def _product(left, right):
    a, av = left
    b, bv = right
    return a * b, a * a * bv + b * b * av


def _files(settings, sample, source, fitted):
    files = source_files(settings, sample, source)
    if fitted:
        return files
    if sample.region.family == "zll":
        # The Zll flavour NF scales the whole fitted flavour template. A mapped
        # template has the parent rates of its yield owner by construction.
        if source == "nominal" and settings.zll.yields:
            return (settings.stem(settings.zll.yields), *files[1:])
        return files
    # Keep the ttbar primary-process truth convention.
    return files[:1]


def _yield(settings, histograms, samples, source, *, fitted=False):
    def integrals():
        seen_parents = set()
        for sample in samples:
            paths = sample.histograms
            if sample.region.family == "zll" and not fitted:
                probe, = sample.probes
                if probe in seen_parents:
                    continue
                seen_parents.add(probe)
                paths = (zll_parent_histogram(settings.tagger, probe.pcbt, probe.pt, f"_{probe.flavour}"),)
            for stem in _files(settings, sample, source, fitted):
                for path in paths:
                    yield (histograms.fitted_integral(stem, path, sample.region.binning) if fitted
                           else histograms.integral(stem, path))
    return _sum(integrals())


def _same_source(settings, samples, *, fitted=False):
    return all(_files(settings, sample, "nominal", fitted) == _files(settings, sample, "alt", fitted)
               for sample in samples)


def _rate(settings, histograms, samples):
    nom = _yield(settings, histograms, samples, "nominal")
    if nom[0] > 0 and _same_source(settings, samples):
        return 1.0, 0.0
    alt = _yield(settings, histograms, samples, "alt")
    return _ratio(alt, nom)


def _conditional(settings, histograms, low, high):
    if not low or not high:
        return None
    fractions = []
    for source in ("nominal", "alt"):
        passed = _yield(settings, histograms, low, source, fitted=True)
        failed = _yield(settings, histograms, high, source, fitted=True)
        if min(passed[0], failed[0]) < 0 or passed[0] + failed[0] <= 0:
            return None
        value, error = weighted_efficiency(passed[0], failed[0], passed[1], failed[1])
        fractions.append((value, error ** 2))
    if fractions[0][0] > 0 and _same_source(settings, low + high, fitted=True):
        return 1.0, 0.0
    return _ratio(fractions[1], fractions[0])


def _yield_references(settings, histograms, attachments):
    points, common_rates = {}, {}
    for name, samples in attachments.items():
        if name.startswith("Ratio_"):
            continue
        if name.startswith("Norm_W_recoPair_"):
            base = [s for s in samples if s.flavours == "ll"]
            definition = "ll rate"
        elif name.startswith("Norm_Zll_rate_"):
            base = [s for s in samples if s.flavours == "l"]
            definition = "light rate"
        else:
            base = samples
            if name.startswith(("Norm_W_lcl_", "Norm_W_cb")):
                definition = "pooled yield ratio"
            elif name.startswith("Norm_Zll_"):
                definition = "full fitted flavour yield ratio"
            else:
                definition = "primary yield ratio"
        point = _rate(settings, histograms, base)
        points[name] = point, definition
        if base is not samples:
            for sample in samples:
                common_rates[sample.name] = name, point

    for name, samples in attachments.items():
        if not name.startswith("Ratio_"):
            continue
        # Sum the attached populations after the corresponding ll or light
        # correction. A rate uncertainty is shared within each rate block.
        groups = defaultdict(list)
        for sample in samples:
            rate_name, _ = common_rates[sample.name]
            groups[rate_name].append(sample)
        terms = []
        for group in groups.values():
            _, rate = common_rates[group[0].name]
            if rate is None:
                break
            terms.append(_product(rate, _yield(settings, histograms, group, "nominal")))
        else:
            denominator = _sum(terms)
            point = ((1.0, 0.0) if denominator[0] > 0 and _same_source(settings, samples)
                     else _ratio(_yield(settings, histograms, samples, "alt"), denominator))
            points[name] = point, "composition ratio after common-rate correction"
            continue
        points[name] = None, "common-rate reference unavailable"
    return points


def _response_references(settings, model, histograms, attachments):
    points = {}
    bottom = [s for s in model.mc("blep") if s.flavours == "b"]
    z_high = [s for s in model.mc("zll") if s.flavours == "b" and s.region.child == ZLL_DB_CHILDREN[0]]
    w_high = {(s.region.pt, s.region.pcbt, s.flavours): s for s in model.mc("wprobe")
              if s.region.child == "GN2ge6"}
    for name, samples in attachments.items():
        description = describe_normfactor(name)
        family = description.family
        if family.startswith("Tmlb"):
            points[name] = None, "tilt has no direct generator reference"
            continue
        transfer = family.startswith("d")
        receiving = family[-1]
        pt = (description.pt_low, description.pt_high)
        children = {s.region.child: s for s in bottom if s.region.pt == pt}
        first, middle, last = (children[f"Db{child}"] for child in BLEP_DB_CHILDREN)
        low, high = [first], [last]
        (high if receiving == "Z" else low).append(middle)
        point = _conditional(settings, histograms, low, high)
        definition = f"bLep D_b < {'3.5' if receiving == 'Z' else '6'} fraction ratio"
        if transfer:
            if receiving == "Z":
                high = [s for s in z_high if s.region.pt == pt]
            else:
                high = [w_high[s.region.pt, s.region.pcbt, s.flavours] for s in samples]
            receiving_point = _conditional(settings, histograms, samples, high)
            point = _ratio(receiving_point, point) if point is not None and receiving_point is not None else None
            definition = f"{receiving} conditional fraction ratio divided by bLep ratio"
        points[name] = point, definition
    return points


def _rows(settings, config, result):
    model = build_model(settings)
    eff = Efficiencies(settings, model)
    try:
        histograms = eff.histograms
        check_mapping_provenance(settings, histograms)
        rate_blocks = []
        if settings.has_ttbar:
            rate_blocks.extend(wprobe_norm_blocks(settings, model) + blep_norm_blocks(settings, model))
        if settings.has_zll:
            rate_blocks.extend(zll_norm_blocks(settings, model))
        response_blocks = []
        if settings.bottom_response:
            response_blocks.extend(bottom_response_blocks(settings, model, histograms))
        if settings.mlb_tilt:
            response_blocks.extend(mlb_tilt_blocks(settings, model, histograms))
        samples = {s.name: s for s in model.mc()}

        def attached(blocks):
            return {b["NormFactor"]: [samples[n.strip()] for n in b["Samples"].split(",")]
                    for b in blocks if "Expression" not in b}

        rates, responses = attached(rate_blocks), attached(response_blocks)
        saved = {b["NormFactor"]: b for b in parse_config(config.read_text()) if b["_kind"] == "NormFactor"}
        missing = (rates.keys() | responses.keys()) - saved.keys()
        if missing:
            raise RuntimeError(f"{config} is missing NFs or responses from the requested settings: {sorted(missing)}")
        for name, population in (rates | responses).items():
            tokens = [part.strip() for part in saved[name]["Samples"].split(",")]
            actual = {token for token in tokens if token in samples}
            for pattern in set(tokens) - actual:
                matches = {key for key in samples if fnmatchcase(key, pattern)}
                if not matches:
                    raise RuntimeError(f"{config}: {name} references an unknown sample or pattern {pattern}")
                actual.update(matches)
            if actual != {sample.name for sample in population}:
                raise RuntimeError(f"{config}: {name} has different sample attachments from the requested settings")
        references = {}
        if settings.fit_target == "alt_mc":
            references.update(_yield_references(settings, histograms, rates))
            references.update(_response_references(settings, model, histograms, responses))
        rows = []
        for name in (*rates, *responses):
            fixed = _read_constant_normfactor(config, name)
            fitted = fixed or read_fit_result_parameter(result, name)
            if fitted is None:
                raise RuntimeError(f"missing fitted or fixed parameter {name} in {result} and {config}")
            status = "fixed" if fixed else "Gaussian" if "Tau" in saved[name] else "floating"
            point, definition = references.get(name, (None, "nominal model"))
            reference, error = point if point is not None else (None, None)
            reference_kind = "generator" if point is not None else "unavailable"
            if settings.fit_target != "alt_mc":
                reference, error, reference_kind = float(saved[name]["Nominal"]), 0.0, "nominal"
            meaning = describe_normfactor(name)
            rows.append(dict(name=name, topology=meaning.topology, family=meaning.family, status=status,
                             fit=fitted[0], fit_error=fitted[1], reference=reference,
                             reference_error=None if error is None else math.sqrt(error),
                             reference_kind=reference_kind, definition=definition))
        return rows
    finally:
        eff.close()


def _label(name):
    meaning = describe_normfactor(name)
    family = meaning.family.removeprefix("Norm_").removeprefix("Ratio_").replace("_", " ")
    if meaning.pt_low == meaning.pt_high:
        return f"{family}  (all pT)"
    pt = f"{meaning.pt_low}-{meaning.pt_high}"
    if meaning.second_pt_low is not None:
        pt += f" x {meaning.second_pt_low}-{meaning.second_pt_high}"
    return f"{family}  ({pt} GeV)"


def _plot(rows, output, formats):
    import matplotlib.pyplot as plt

    groups = defaultdict(list)
    for row in rows:
        groups[row["topology"]].append(row)
    for topology, group in groups.items():
        for first in range(0, len(group), 24):
            points = group[first:first + 24]
            fig, ax = plt.subplots(figsize=(8, 1.6 + 0.27 * len(points)), layout="constrained")
            shown = set()
            for y, row in enumerate(points):
                status = row["status"]
                marker = {"fixed": "s", "Gaussian": "^", "floating": "o"}[status]
                ax.errorbar(row["fit"], y - 0.13, xerr=row["fit_error"], fmt=marker,
                            color="black", markersize=4, label=status if status not in shown else None)
                shown.add(status)
                kind = row["reference_kind"]
                if kind != "unavailable":
                    label = f"{kind} reference"
                    ax.errorbar(row["reference"], y + 0.13, xerr=row["reference_error"], fmt="D",
                                color="tab:blue", markersize=4, label=label if label not in shown else None)
                    shown.add(label)
            ax.set_yticks(range(len(points)), [_label(r["name"]) + (" *" if r["reference"] is None else "")
                                                for r in points])
            ax.axvline(1, color="0.75", linewidth=0.8)
            ax.invert_yaxis()
            xlabel = "NF or conditional-response factor" if topology == "electron_blep" else "NF"
            if any(r["reference"] is None for r in points):
                xlabel += "   (* reference unavailable)"
            ax.set_xlabel(xlabel)
            fig.suptitle({"electron_blep": "bLep", "muon_wprobe": "W probes", "zll": "Zll"}[topology])
            ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncols=2, fontsize="small")
            save_figure_formats(fig, output / f"{topology}_{first // 24 + 1}", formats)


def main(argv=None):
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__))
    parser.add_argument("--formats", help="override [plotting] formats")
    args = parser.parse_args(argv)
    settings = settings_module.from_arguments(args)
    result = fit_paths.resolve_fit_result_file(settings, must_exist=True)
    config = fit_paths.resolve_generated_config(settings)
    rows = _rows(settings, config, result)
    output = fit_paths.resolve_trex_output_dir(settings) / "NormFactorTruth"
    output.mkdir(exist_ok=True)
    formats = [item.strip() for item in args.formats.split(",")] if args.formats else settings.plotting.formats
    with (output / "normfactor_truth.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    _plot(rows, output, formats)
    print(f"Wrote {len(rows)} NF and response points to {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
