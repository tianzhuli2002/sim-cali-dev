"""Generator comparison of the fit-input templates of the main process (Postprocess/runDiagnostics.py, kind templates).

For every selected region the summed main-process routes of each truth class (b, c, light; ordered W pairs) are read
from the reference and the alternative split input file, on the region's categories (No SV is the first SV-mass
category). Backgrounds are not included: this is a signal-only comparison, and every ratio is to the reference.
Per region (<output>/<region>/):

    <class>_yield    absolute yields of both generators, ratio to the reference, the reference MC stat. band
    <class>_shape    the same, each normalised to unit area over the complete axis (No SV included, normalised once)
    flavour_responses / pair_responses
                     unit-area response of every truth class (b-enhanced, Z+jets: b/c/light per generator; W probes:
                     the nine ordered (W1, W2) pairs on a 3x3 grid, both generators per panel); numbers in responses.csv

and, per PCBT parent with conditional children, <family>_PCBT<parent>_children/: the children as categories (m_lb,
D_b, CvsLight, H1-H3). Every figure has its numbers (.csv) and redraw metadata (.json) beside it.
"""
from __future__ import annotations

from collections import defaultdict
from contextlib import ExitStack
from dataclasses import replace
from pathlib import Path

import numpy as np

from config_tools.efficiency import check_mapped_product
from sample_naming import is_mapped_primary_stem
from template_mapping import MappedTemplate
from . import scientific_style as ss
from .distribution_render import Distribution, save_comparison, save_responses, write_numbers
from .distributions import axis, child_label, component, entries, fraction, open_root, selection_note, template

PAIR_GRID = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")   # rows W1 = l, c, b; columns W2 = l, c, b
VIEWS = ("yield", "shape", "response")
FLAVOUR_TEXT = {"light": "light jets", "c": "c-jets", "b": "b-jets"}


def template_predictions(nominal_name, handles, region, samples):
    """{class: [[values, variances] per file]} of the routes of `samples` that read `nominal_name`."""
    edges = list(map(float, entries(region, "Binning")))
    predictions = {}
    for sample in samples.values():
        if nominal_name not in sample.files:
            continue
        key = component(sample)
        if key not in predictions:
            predictions[key] = np.zeros((len(handles), 2, len(edges) - 1))
        for accumulated, handle in zip(predictions[key], handles):
            for path in sample.histograms:
                accumulated += template(handle, path, edges)
    if not predictions:
        raise ValueError(f"{nominal_name} supplies no samples in {region['Region']}")
    return predictions


def render_templates(labels, predictions, axis_args, xlabel, note, folder, *, views=VIEWS, log=False,
                     formats=("pdf", "png")):
    """Yield and unit-area shape comparison of every class of `predictions` (labels: reference, alternative)."""
    nominal_label, alternative_label = labels
    for key, ((nom, nv), (alt, av)) in predictions.items():
        for shape in (False, True):
            mode = "shape" if shape else "yield"
            if mode not in views or (shape and len(nom) == 1):
                continue  # a one-bin shape is identically 1
            if shape and (nom.sum() <= 0 or alt.sum() <= 0):
                print(f"{folder.name} {key}: shape omitted because the integral is non-positive")
                continue
            x, xv = fraction(nom, nv) if shape else (nom, nv)
            y, yv = fraction(alt, av) if shape else (alt, av)
            d = Distribution(x, {}, data=y, band=np.sqrt(xv), data_err=np.sqrt(yv),
                             data_label=alternative_label, nominal_label=nominal_label,
                             band_label=f"{nominal_label} MC stat.", comparison_curve=True,
                             unit="fraction" if shape else "pairs" if len(key) == 2 else "events", **axis_args)
            title = f"{note}\n{FLAVOUR_TEXT.get(key, key + ' pairs')}" + (" · unit area" if shape else "")
            ratio = f"Ratio to\n{nominal_label}"
            write_numbers(folder / f"{key}_{mode}.csv", {mode: d},
                          dict(kind="comparison", note=title, xlabel=xlabel, ratio_label=ratio, unit=d.unit,
                               data_label=alternative_label, nominal_label=nominal_label, band_label=d.band_label,
                               comparison_curve=True, log=log and not shape))
            save_comparison(d, title, xlabel, folder / f"{key}_{mode}", ratio, formats, log=log and not shape)


def render_responses(labels, predictions, axis_args, xlabel, note, folder, formats=("pdf", "png"), selected=False):
    """Unit-area response of every truth class over the complete axis (No SV included, normalised once).

    b-enhanced and Z+jets: b/c/light of each generator side by side. W probes: the nine ordered (W1, W2) truth pairs
    on a 3x3 grid, both generators in each panel. Numbers: <folder>/responses.csv."""
    nbins = len(next(iter(predictions.values()))[0][0])
    if nbins < 2:
        return
    shapes = {}
    for key, sources in predictions.items():
        for index, (values, variances) in enumerate(sources):
            if values.sum() > 0:
                shapes[key, index] = fraction(values, variances)
    rows = [(key, labels[index], i, p[i], np.sqrt(v[i])) for (key, index), (p, v) in shapes.items()
            for i in range(nbins)]
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "responses.csv").open("w") as stream:
        stream.write("class,source,bin,label,probability,error\n")
        names = axis_args.get("labels") or [f"{a:g}-{b:g}" for a, b in zip(axis_args["edges"][:-1],
                                                                         axis_args["edges"][1:])]
        stream.writelines(f"{key},{name},{i},{names[i]},{p!r},{e!r}\n" for key, name, i, p, e in rows)
    if any(key in PAIR_GRID for key in predictions):
        colours = [ss.generator_colour(name) for name in labels]
        if colours[0] == colours[1]:
            colours[0] = "#2E3338"
        panels = []
        for key in PAIR_GRID:
            curves = [{"values": shapes[key, index][0], "err": np.sqrt(shapes[key, index][1]), "label": labels[index],
                       "color": colours[index]} for index in (1, 0) if (key, index) in shapes]
            missing = "not selected" if selected else "no entries"
            panels.append((f"W1 {key[0]}, W2 {key[1]}" if key in predictions else f"{key}: {missing}", curves))
        save_responses(panels, xlabel, "Fraction of W pairs", folder / "pair_responses", columns=3, note=note,
                       formats=formats, **axis_args)
        return
    panels = []
    for index, name in enumerate(labels):
        curves = [{"values": shapes[key, index][0], "err": np.sqrt(shapes[key, index][1]),
                   "label": key, "color": ss.FLAVOUR_COLOUR[key]}
                  for key in ("b", "c", "light") if (key, index) in shapes]
        panels.append((name, curves))
    save_responses(panels, xlabel, "Fraction of jets", folder / "flavour_responses", note=note, formats=formats,
                   **axis_args)


def compare_templates(layout, regions, samples, members, labels, output, *, views=VIEWS, classes=None, log=False,
                      formats=("pdf", "png")):
    """Reference (layout nominal) vs alternative templates of the selected regions of one topology.

    regions: {name: Region block}; samples: {name: {sample: Sample}} (the layout's MC routes); members: {name:
    model Region}; labels: (reference, alternative) display names; classes: truth classes to draw (default all)."""
    topologies = {"zll" if region.family == "zll" else "ttbar" for region in members.values()}
    if len(topologies) != 1:
        raise ValueError("Compare ttbar and Zll templates in separate calls")
    topology, = topologies
    sources = layout.zll if topology == "zll" else layout.ttbar
    files = [Path(layout.split_dir) / f"{layout.stem(stem)}.root" for stem in (sources.nominal, sources.alternative)]
    partitions = defaultdict(list)
    with ExitStack() as ownership:
        handles = [open_root(ownership, path) for path in files]
        for path, handle in zip(files, handles):
            owner_stem = path.stem.removesuffix(f"_{layout.run_period}")
            mapping = MappedTemplate.from_stem(owner_stem, topology)
            if mapping:
                check_mapped_product(layout, mapping, handle, path.parent)
            elif is_mapped_primary_stem(owner_stem, "zll") or is_mapped_primary_stem(owner_stem, "ttbar"):
                raise ValueError(f"Unknown mapped template for the {topology} {layout.run_period} comparison: {path}")
        for name, member in members.items():
            region = regions[name]
            predictions = template_predictions(files[0].stem, handles, region, samples[name])
            if classes:
                predictions = {k: v for k, v in predictions.items() if k in classes}
            axis_args, xlabel = axis(region)
            note = selection_note(member)
            render_templates(labels, predictions, axis_args, xlabel, note, output / name, views=views, log=log,
                             formats=formats)
            if "response" in views:
                render_responses(labels, predictions, axis_args, xlabel, note.replace("\n", " · "), output / name,
                                 formats, selected=bool(classes))
            if member.child and member.child != "INCL":
                partitions[(member.family, member.pt, member.pcbt)].append((member, predictions))
    for (family, pt, pcbt), children in partitions.items():
        if len(children) < 2:
            continue
        names = [child_label(member.child) for member, _ in children]
        predictions = {key: np.stack([p[key].sum(axis=2) for _, p in children], axis=2)
                       for key in children[0][1]}
        group = output / f"{family}_PCBT{'_'.join(pcbt)}_children"
        title = selection_note(replace(children[0][0], child=None))
        render_templates(labels, predictions, {"labels": names}, "Conditional category", title, group,
                         views=views, log=log, formats=formats)
