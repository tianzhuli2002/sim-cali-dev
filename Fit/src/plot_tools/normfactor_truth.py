"""Plot fitted normalisation factors and conditional responses with MC references."""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
from fnmatch import fnmatchcase
import math
from pathlib import Path

from config_tools import fit_paths, settings as settings_module
from config_tools.efficiency import Efficiencies, source_files, weighted_efficiency
from config_tools.model import BLEP_DB_CHILDREN, ZLL_DB_CHILDREN, build_model, mc_parent_histogram
from config_tools.normfactor_semantics import describe_normfactor
from config_tools.parameters import blep_norm_blocks, bottom_response_blocks, mlb_tilt_blocks, wc_norm_blocks, wprobe_norm_blocks, zll_norm_blocks
from config_tools.trex_config import parse_config
from plot_tools import scientific_style as ss
from plot_tools.sf_plot_style import save_figure_formats
from plot_tools.sf_result_lookup import _read_constant_normfactor, read_fit_result_parameter, selected_error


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
    files = source_files(settings, sample, source, physical=not fitted)
    if fitted or sample.region.family in ("zll", "wc"):
        return files
    # The ttbar NF reference has always used the primary process alone.
    return files[:1]


def _yield(settings, histograms, samples, source, *, fitted=False):
    def integrals():
        seen_parents = set()
        for sample in samples:
            paths = sample.histograms
            if not fitted:
                parent = mc_parent_histogram(settings, sample)
                if parent in seen_parents:
                    continue
                seen_parents.add(parent)
                paths = (parent,)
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
    """Generator-truth reference of every yield NF: the alternative / nominal yield ratio of its attached samples."""
    points = {}
    free_charm = any(name.startswith("Norm_W_charm_") for name in attachments)
    light_pairs = [s for name, samples in attachments.items() if name.startswith(("Norm_W_lcl_", "Norm_We_lcl_"))
                   for s in samples if s.flavours == "ll"]
    for name, samples in attachments.items():
        if name.startswith(("R_Wc_", "A_Wc_", "T_Wc_", "TC_Wc_")):
            points[name] = None, "no direct generator reference"
            continue
        if name.startswith("Norm_W_charm_"):
            # Abundance relative to ll in the same W1 pT bin (all W2 pT bins).
            lead = samples[0].region.pt[0]
            reference = [s for s in light_pairs if s.region.pt[0] == lead]
            points[name] = _ratio(_rate(settings, histograms, samples), _rate(settings, histograms, reference)), \
                "yield ratio relative to ll"
            continue
        if name.startswith(("Norm_W_lcl_", "Norm_We_lcl_")) and free_charm:
            samples = [s for s in samples if s.flavours == "ll"]     # the cl and lc rates have their own factors
            definition = "ll yield ratio"
        elif name.startswith(("Norm_W_lcl_", "Norm_We_lcl_", "Norm_W_cb", "Norm_We_cb")):
            definition = "pooled yield ratio"
        elif name.startswith(("Norm_Zll_", "Norm_Wc_")):
            definition = "full fitted flavour yield ratio"
        else:
            definition = "primary yield ratio"
        points[name] = _rate(settings, histograms, samples), definition
    return points


def _response_references(settings, model, histograms, attachments):
    points = {}
    bottom = [s for s in model.mc("blep") if s.flavours == "b"]
    z_high = [s for s in model.mc("zll") if s.flavours == "b" and s.region.child == ZLL_DB_CHILDREN[0]]
    w_high = defaultdict(list)           # one W-pair template: several samples with tau or pair matching
    for s in model.mc("wprobe"):
        if s.region.child == "GN2ge6":
            w_high[s.region.pt, s.region.pcbt, s.flavours, s.region.lepton].append(s)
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
                keys = dict.fromkeys((s.region.pt, s.region.pcbt, s.flavours, s.region.lepton) for s in samples)
                high = [s for key in keys for s in w_high[key]]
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
        rate_blocks = []
        if settings.has_ttbar:
            rate_blocks.extend(wprobe_norm_blocks(settings, model) + blep_norm_blocks(settings, model))
        if settings.has_zll:
            rate_blocks.extend(zll_norm_blocks(settings, model))
        if settings.has_wc:
            rate_blocks.extend(wc_norm_blocks(settings, model, histograms))
        response_blocks = []
        if settings.bottom_response:
            response_blocks.extend(bottom_response_blocks(settings, model, histograms))
        if settings.mlb_tilt:
            response_blocks.extend(mlb_tilt_blocks(settings, model, histograms))
        samples = {s.name: s for s in model.mc()}
        fitted = {b["Sample"] for b in parse_config(config.read_text()) if b["_kind"] == "Sample"}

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
            # an empty tau part is not a sample of the fit; the references keep every part
            expected = {s.name for s in population if s.name in fitted or not any(p.tau for p in s.probes)}
            if actual != expected:
                raise RuntimeError(f"{config}: {name} has different sample attachments from the requested settings")
        references = {}
        if settings.fit_target == "alt_mc":
            references.update(_yield_references(settings, histograms, rates))
            references.update(_response_references(settings, model, histograms, responses))
        rows = []
        for name in (*rates, *responses):
            fixed = _read_constant_normfactor(config, name)
            fitted = fixed or read_fit_result_parameter(result, name)
            if fitted and not fixed:
                fitted = selected_error(settings, name, fitted)
            if fitted is None:
                raise RuntimeError(f"missing fitted or fixed parameter {name} in {result} and {config}")
            status = "fixed" if fixed else "Gaussian" if "Tau" in saved[name] else "floating"
            point, definition = references.get(name, (None, "nominal model"))
            reference, error = point if point is not None else (None, None)
            reference_kind = "generator" if point is not None else "unavailable"
            if settings.fit_target != "alt_mc":
                reference, error, reference_kind = float(saved[name]["Nominal"]), 0.0, "nominal"
            meaning = describe_normfactor(name)
            prior = 1.0 / float(saved[name]["Tau"]) if status == "Gaussian" else None   # TREx Tau = 1 / sigma
            rows.append(dict(name=name, topology=meaning.topology, family=meaning.family, status=status,
                             prior_width=prior, fit=fitted[0], fit_error=fitted[1], reference=reference,
                             reference_error=None if error is None else math.sqrt(error),
                             reference_kind=reference_kind, definition=definition))
        return rows
    finally:
        eff.close()


# One figure per physical parameter group: (file stem, title, row axis label, [(family, panel heading, colour)]).
# Titles name the population (or the parameter group when it acts across populations); a panel heading names the
# parameter (flavour NF, W truth-pair NF, response); rows are its pT cells. W-pair NFs keep the W truth-pair palette
# of scientific_style (ll+lc+cl: the ll green; lb / bl: the light / deeper blue of the lb+bl group; cb+bc lavender;
# bb blue), flavour NFs the truth-flavour palette.
PT = r"$p_{\mathrm{T}}$"
GROUPS = (
    ("blep_flavour_nfs", "b-enhanced", f"Jet {PT} [GeV]",
     [("Norm_bLep_b", "b NF", ss.FLAVOUR_COLOUR["b"]), ("Norm_bLep_c", "c NF", ss.FLAVOUR_COLOUR["c"]),
      ("Norm_bLep_l", "l NF", ss.FLAVOUR_COLOUR["l"])]),
    ("zll_flavour_nfs", "Z+jets", f"Jet {PT} [GeV]",
     [("Norm_Zll_b", "b NF", ss.FLAVOUR_COLOUR["b"]), ("Norm_Zll_c", "c NF", ss.FLAVOUR_COLOUR["c"]),
      ("Norm_Zll_l", "l NF", ss.FLAVOUR_COLOUR["l"])]),
    ("wpair_nfs", "W probes", f"W1 × W2 {PT} [GeV]",
     [("Norm_W_lcl", "ll + lc + cl NF", ss.PAIR_COLOUR["ll"]), ("Norm_W_lb", "lb NF", ss.PAIR_COLOUR["lb"]),
      ("Norm_W_bl", "bl NF", ss.PAIR_COLOUR["bl"])]),
    ("wpair_global_nfs", "W probes · all W1 × W2 cells", "",
     [("Norm_W_cb", "cb + bc NF", ss.PAIR_COLOUR["cb"]), ("Norm_W_bb", "bb NF", ss.PAIR_COLOUR["bb"])]),
    ("bottom_response", "b-response", f"Jet {PT} [GeV]",
     [("RbZ", "Z b-response ($D_b$ < 3.5)", ss.FLAVOUR_COLOUR["b"]),
      ("RbW", "W b-response ($D_b$ < 6)", ss.FLAVOUR_COLOUR["b"])]),
    ("bottom_transfer", "b-response transfer", f"Jet {PT} [GeV]",
     [("dZ", "Z transfer", ss.FLAVOUR_COLOUR["b"]), ("dW", "W transfer", ss.FLAVOUR_COLOUR["b"])]),
    ("mlb_tilt", "b-enhanced", f"Jet {PT} [GeV]",
     [("Tmlb_lt", r"l $m_{\ell b}$ tilt", ss.FLAVOUR_COLOUR["l"]),
      ("Tmlb_ge", r"l $m_{\ell b}$ tilt (high)", ss.FLAVOUR_COLOUR["l"])]),
)
# Free, Gaussian-constrained (a multiplicative NF with a prior around its nominal 1; drawn as the fitted value and
# its uncertainty, never as a pull) and fixed parameters (open marker, no uncertainty).
STATUS = {"floating": ("o", "Free"), "Gaussian": ("^", "Constrained"), "fixed": ("s", "Fixed")}
# What the multiplicative parameters of a figure are: rate NFs scale a nominal yield; the others are not yields.
XLABEL = {"bottom_response": "Response factor", "bottom_transfer": "Transfer factor", "mlb_tilt": "Tilt factor"}
PRIOR = "#E9ECEF"
MARKER_SIZE = 5.0          # points; caps (3.5 pt each side) protrude beyond the marker, so a tiny error stays visible
CAP_SIZE = 3.5
REFERENCE_DODGE = 0.2      # rows; a generator reference sits just below its fitted value, never on top of it


def _marker_colour(colour: str) -> str:
    """Marker / bar shade of a W-pair palette colour: pastel shades (lb, cb, ll) get a deeper same-hue weight so the
    point and its bar stay legible on white; darker colours are used as they are (flavour colours are never
    changed)."""
    import colorsys
    from matplotlib.colors import to_hex, to_rgb

    r, g, b = to_rgb(colour)
    luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
    if luminance <= 0.52:
        return colour
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    return to_hex(colorsys.hls_to_rgb(h, max(0.0, l - 0.16 * (luminance - 0.52) / 0.3 - 0.08), min(1.0, s + 0.05)))


def _drawn_reference(row) -> bool:
    """A generator reference is drawn only when it is independently calculated: an alternative / nominal ratio that
    is 1 with zero uncertainty by construction (same sample for both) is not a reference, the unity line covers it."""
    if row["reference_kind"] != "generator" or row["reference"] is None:
        return False
    return not (float(row["reference"]) == 1.0 and float(row["reference_error"] or 0.0) == 0.0)


def _row_key(name):
    meaning = describe_normfactor(name)
    return (meaning.pt_low, meaning.pt_high, meaning.second_pt_low or 0, meaning.second_pt_high or 0)


def _row_label(key):
    low, high, second_low, second_high = key
    if low == high:
        return f"all {PT}"
    return f"{low}–{high} × {second_low}–{second_high}" if second_high else f"{low}–{high}"


def _visible_errors(rows, span, width_points):
    """Number of fitted uncertainties whose half-bar extends beyond the marker radius at this x span."""
    radius = MARKER_SIZE / 2 + 0.4
    return sum(1 for row in rows if row["status"] != "fixed" and row["fit_error"]
               and float(row["fit_error"]) / span * width_points > radius)


def _place_header(fig, axes, title, handles):
    """Title (left, above the first panel) and status legend (right, above the last panel) on one line above the
    panel headings; the title moves onto its own line above the legend when the two would meet."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    height = fig.bbox.height
    head = max(max(ax.title.get_window_extent(renderer).y1 for ax in axes if ax.get_title(loc="center")),
               max(ax.get_window_extent(renderer).y1 for ax in axes))
    left, right = axes[0].get_position().x0, axes[-1].get_position().x1
    text = fig.text(left, (head + 7) / height, title, ha="left", va="bottom", fontsize=13, color=ss.INK)
    if not handles:
        return
    legend = fig.legend(handles=handles, loc="lower right", ncols=len(handles), fontsize=10.5, borderaxespad=0,
                        borderpad=0, handlelength=1.3, columnspacing=1.0, handletextpad=0.45,
                        bbox_to_anchor=(right, (head + 5) / height), bbox_transform=fig.transFigure)
    fig.canvas.draw()
    box, title_box = legend.get_window_extent(renderer), text.get_window_extent(renderer)
    if title_box.x1 + 14 > box.x0:
        text.set_y((box.y1 + 5) / height)


def _plot(rows, output, formats):
    """Grouped NF and response figures: one row per pT cell, one panel per parameter family.

    Every parameter here is multiplicative with nominal value 1 (no correction of the represented nominal yield or
    response): the dashed unity line marks it. A generator reference (MC-to-MC: the alternative / nominal ratio of the
    exact yield group or response) is a hollow grey diamond, drawn only when it is independently calculated; data
    fits have none. A constrained parameter's Gaussian prior (+-1/Tau around its nominal) is a light band behind the
    fitted value, whose bar is the fitted uncertainty; fixed parameters are open markers without a bar. Panels share
    one x range unless that would hide fitted uncertainties that independent ranges show. Returns the per-figure
    metadata (what was drawn), written to nf_figures.json by main()."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator

    by_family = defaultdict(dict)
    for row in rows:
        by_family[row["family"]][_row_key(row["name"])] = row
    known = {family for _, _, _, columns in GROUPS for family, _, _ in columns}
    groups = list(GROUPS) + [(f"other_{family}", family, f"Jet {PT} [GeV]", [(family, family, ss.INK)])
                             for family in sorted(set(by_family) - known)]
    metadata = []
    for stem, title, row_axis, columns in groups:
        columns = [c for c in columns if c[0] in by_family]
        if not columns:
            continue
        keys = sorted({key for family, _, _ in columns for key in by_family[family]})
        panel_width = 2.55 if len(columns) > 1 else 3.1
        fig, axes = plt.subplots(1, len(columns), sharey=True, squeeze=False,
                                 figsize=(1.6 + panel_width * len(columns), 1.25 + 0.34 * max(len(keys), 1.3)),
                                 gridspec_kw={"wspace": 0.10})
        statuses, references, priors, drawn = set(), False, False, []
        for ax, (family, heading, colour) in zip(axes[0], columns):
            ink = _marker_colour(colour) if family.startswith("Norm_W_") else colour
            ss.open_axes(ax, grid="x")
            ss.unity(ax, axis="x")
            for y, key in enumerate(keys):
                row = by_family[family].get(key)
                if row is not None and row.get("prior_width"):
                    priors = True
                    width = row["prior_width"]
                    ax.fill_betweenx([y - 0.40, y + 0.40], 1 - width, 1 + width, color=PRIOR, linewidth=0, zorder=1)
            for y, key in enumerate(keys):
                row = by_family[family].get(key)
                if row is None:
                    continue
                marker = STATUS[row["status"]][0]
                statuses.add(row["status"])
                reference = _drawn_reference(row)
                if reference:
                    references = True
                    ax.errorbar(row["reference"], y + REFERENCE_DODGE, xerr=row["reference_error"], fmt="D",
                                color="#6B7078",
                                markerfacecolor="white", markeredgewidth=0.95, markersize=5.0, elinewidth=0.95,
                                capsize=1.8, alpha=0.75, zorder=3)
                if row["status"] == "fixed":
                    ax.plot(row["fit"], y, marker=marker, color=ink, markerfacecolor="white", markeredgewidth=1.2,
                            markersize=MARKER_SIZE, linestyle="None", zorder=5)
                else:
                    # (an explicit markeredgewidth would also apply to the caps and hide them)
                    points = ax.errorbar(row["fit"], y, xerr=row["fit_error"], fmt=marker, color=ink,
                                         markersize=MARKER_SIZE, elinewidth=1.5, capsize=CAP_SIZE, capthick=1.1,
                                         zorder=5)
                    points.lines[0].set_markeredgewidth(0.0)
                drawn.append(dict(name=row["name"], panel=heading, row=_row_label(key).replace(PT, "pT"),
                                  status=row["status"], fit=row["fit"],
                                  fit_error=None if row["status"] == "fixed" else row["fit_error"],
                                  prior_width=row.get("prior_width"),
                                  reference=row["reference"] if reference else None,
                                  reference_error=row["reference_error"] if reference else None))
            ax.set_title(heading, loc="center", fontsize=12.5, color=ss.INK, pad=5)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
            ax.tick_params(axis="y", length=0)
        # x ranges: a common range when it keeps every fitted uncertainty that independent ranges would show
        fig.canvas.draw()
        spans = [ax.get_xlim() for ax in axes[0]]
        width_points = axes[0, 0].get_window_extent().width * 72.0 / fig.dpi
        shared = (min(low for low, _ in spans), max(high for _, high in spans))
        panel_rows = [[r for r in by_family[family].values()] for family, _, _ in columns]
        visible_shared = sum(_visible_errors(r, shared[1] - shared[0], width_points) for r in panel_rows)
        visible_own = sum(_visible_errors(r, high - low, width_points) for r, (low, high) in zip(panel_rows, spans))
        share = len(spans) > 1 and visible_shared >= visible_own
        if share:
            margin = 0.03 * (shared[1] - shared[0])
            for ax in axes[0]:
                ax.set_xlim(shared[0] - margin, shared[1] + margin)
        hidden = sum(len(r) for r in panel_rows) - sum(
            _visible_errors(r, (ax.get_xlim()[1] - ax.get_xlim()[0]), width_points) for r, ax in zip(panel_rows, axes[0]))
        axes[0, 0].set_yticks(range(len(keys)), [_row_label(key) for key in keys], fontsize=11)
        axes[0, 0].set_ylim(len(keys) - 0.5, -0.5)
        if row_axis:
            axes[0, 0].set_ylabel(row_axis, fontsize=12)
        # one shared x label centred under the panels, just below their tick labels
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        bottom = min(label.get_window_extent(renderer).y0 for ax in axes[0] for label in ax.get_xticklabels()
                     if label.get_text())
        left, right = axes[0, 0].get_position().x0, axes[0, -1].get_position().x1
        fig.text(0.5 * (left + right), (bottom - 4) / fig.bbox.height, XLABEL.get(stem, "Normalisation factor"),
                 ha="center", va="top", fontsize=12.5, transform=fig.transFigure)
        handles = []
        if statuses - {"floating"}:
            handles += [Line2D([], [], marker=STATUS[s][0], color=ss.INK, linestyle="None", markersize=5.5,
                               markerfacecolor="white" if s == "fixed" else ss.INK, label=STATUS[s][1])
                        for s in STATUS if s in statuses]
        if priors:
            handles.append(Patch(color=PRIOR, label="Prior ±1σ"))
        if references:
            handles.append(Line2D([], [], marker="D", color="#6B7078", markerfacecolor="white", alpha=0.75,
                                  linestyle="None", markersize=5.5, label="Generator reference"))
        _place_header(fig, axes[0], title, handles)
        save_figure_formats(fig, output / stem, formats)
        metadata.append(dict(figure=stem, title=title, panels=[heading for _, heading, _ in columns],
                             shared_x=share, uncertainties_within_marker=hidden, points=drawn))
    return metadata


def read_rows(path):
    """Rows of a normfactor_truth.csv companion with their numeric fields restored."""
    def number(value):
        return None if value in ("", "None") else float(value)
    rows = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            for key in ("prior_width", "fit", "fit_error", "reference", "reference_error"):
                row[key] = number(row[key])
            rows.append(row)
    return rows


def _fit_parameters(settings):
    """NF and response rows of one fit (_rows), by parameter name."""
    rows = _rows(settings, fit_paths.resolve_generated_config(settings),
                 fit_paths.resolve_fit_result_file(settings, must_exist=True))
    return {row["name"]: row for row in rows}


def compare(settings_list, labels, output, formats, top=25):
    """NFs and responses of several fits of the same model family: nf_comparison.csv with every fit's value, error
    and status, and the shift of each fit from the first in units of the first fit's uncertainty; the figure ranks the
    `top` largest shifts. A parameter missing in a fit (another prescription) is left blank, not compared."""
    import matplotlib.pyplot as plt

    fits = [_fit_parameters(settings) for settings in settings_list]
    names = list(dict.fromkeys(name for fit in fits for name in fit))
    output.mkdir(parents=True, exist_ok=True)
    rows, ranked = [], []
    for name in names:
        row = dict(name=name, family=next(fit[name]["family"] for fit in fits if name in fit))
        reference = fits[0].get(name)
        for label, fit in zip(labels, fits):
            point = fit.get(name)
            row[f"{label} value"] = "" if point is None else point["fit"]
            row[f"{label} error"] = "" if point is None else point["fit_error"]
            row[f"{label} status"] = "" if point is None else point["status"]
        for label, fit in zip(labels[1:], fits[1:]):
            point = fit.get(name)
            shift = ("" if point is None or reference is None or not reference["fit_error"]
                     else (point["fit"] - reference["fit"]) / reference["fit_error"])
            row[f"{label} shift / {labels[0]} error"] = shift
            if shift != "":
                ranked.append((abs(shift), shift, name, label))
        rows.append(row)
    with (output / "nf_comparison.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    ranked = sorted(ranked, reverse=True)[:top]
    if not ranked:
        print("no parameter shared by the compared fits")
        return
    fig, ax = plt.subplots(figsize=(7.2, 0.9 + 0.27 * len(ranked)))
    ss.open_axes(ax)
    colours = {label: ss.SCENARIO_COLOUR[(k + 1) % len(ss.SCENARIO_COLOUR)] for k, label in enumerate(labels[1:])}
    y = list(range(len(ranked)))[::-1]
    ax.barh(y, [r[1] for r in ranked], color=[colours[r[3]] for r in ranked], height=0.6)
    ax.set_yticks(y, [r[2] if len(labels) == 2 else f"{r[2]} ({r[3]})" for r in ranked], fontsize=8.5)
    ax.axvline(0, color=ss.SPINE, lw=0.8)
    ax.set_xlabel(f"(fit − {labels[0]}) / σ({labels[0]})")
    ax.set_title(f"NFs and responses: largest shifts from {labels[0]}", loc="left", fontsize=11)
    save_figure_formats(fig, output / "nf_shifts", formats)
    print(f"Compared {len(names)} NFs and responses of {len(labels)} fits -> {output}")


def main(argv=None):
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__))
    parser.add_argument("--formats", help="override [plotting] formats")
    parser.add_argument("--from-csv", help="replot from an existing normfactor_truth.csv (no model or histogram "
                                           "access; the companion is copied unchanged)")
    parser.add_argument("--compare", help="comma-separated further settings: compare their NFs and responses with "
                                           "those of --settings (nf_comparison.csv, nf_shifts) in --output-dir")
    parser.add_argument("--labels", help="comma-separated labels of --settings and the --compare fits")
    parser.add_argument("--compare-output-roots", help="comma-separated fit directories of the --compare settings "
                                                        "(default: their [paths] output_root)")
    parser.add_argument("--output-dir", type=Path, help="output of --compare")
    args = parser.parse_args(argv)
    settings = settings_module.from_arguments(args)
    formats = settings_module.parse_formats(args.formats) if args.formats else settings.plotting.formats
    if args.compare:
        paths = [path.strip() for path in args.compare.split(",")]
        roots = args.compare_output_roots.split(",") if args.compare_output_roots else [None] * len(paths)
        if len(roots) != len(paths):
            parser.error("--compare-output-roots needs one directory per --compare settings file")
        others = [settings_module.read_settings(path, postprocess_root=args.postprocess_root, output_root=root)
                  for path, root in zip(paths, roots)]
        labels = [label.strip() for label in args.labels.split(",")] if args.labels else \
            [s.fit_name for s in [settings, *others]]
        if len(labels) != 1 + len(others) or not args.output_dir:
            parser.error("--compare needs --output-dir and one label per fit")
        compare([settings, *others], labels, args.output_dir, formats)
        return 0
    output = fit_paths.resolve_trex_output_dir(settings) / "NormFactorTruth"
    if args.from_csv:
        rows = read_rows(args.from_csv)
        output.mkdir(parents=True, exist_ok=True)
        text = open(args.from_csv).read()
        if (output / "normfactor_truth.csv").resolve() != Path(args.from_csv).resolve():
            (output / "normfactor_truth.csv").write_text(text)
    else:
        result = fit_paths.resolve_fit_result_file(settings, must_exist=True)
        config = fit_paths.resolve_generated_config(settings)
        rows = _rows(settings, config, result)
        output.mkdir(exist_ok=True)
        with (output / "normfactor_truth.csv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    metadata = _plot(rows, output, formats)
    (output / "nf_figures.json").write_text(json.dumps(dict(
        notes=(
            "Multiplicative parameters with nominal 1 (dashed unity line). Constrained = Gaussian prior of width "
            "prior_width around 1 (light band), drawn as fitted value and uncertainty, not as a pull. Fixed = open "
            "marker without uncertainty. A generator reference (hollow grey diamond, MC-to-MC only) is drawn only "
            "when independently calculated (not 1 +- 0 by construction). uncertainties_within_marker counts fitted "
            "uncertainties whose half-width is smaller than the marker radius at the drawn x scale (caps still "
            "protrude above and below the marker)."),
        figures=metadata), indent=1, default=float))
    print(f"[plotnftruth] Completed: {len(rows)} parameters, {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
