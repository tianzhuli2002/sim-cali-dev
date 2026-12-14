"""Common visual style of every calibration figure (Fit and Postprocess diagnostics).

Global rules: minimal on-figure text (qualifiers in legend entries), display binning, Helvetica-class sans-serif text and
mathematics (Helvetica Neue, Helvetica, Nimbus Sans = URW's metric-compatible Helvetica shipped with ghostscript,
Arial, Liberation Sans, DejaVu Sans), thin open axes, a subtle solid major grid, frameless legends, solid lines (dashes
only for neutral guides), embedded-font vector PDFs and >= 300 dpi PNGs, crisp unshifted histogram steps with an
optional halo. This module adds the calibration conventions: the semantic palettes (truth flavour, generator, fit
scenario, W truth pair, SV topology, prefit state), the concise population / PCBT / generator labels and the export.
Importing it applies the style; the physics (selections, normalisation, uncertainties, references) stays with the
callers, and detailed construction notes belong in the numerical companions, not on the figures.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
from matplotlib.lines import Line2D
import numpy as np

STYLE = "sim-cali calibration figures"

INK, CAPTION, SPINE, GUIDE = "#303640", "#4A505A", "#505862", "#777777"
GRID = "#E3E7EB"
BAND = "#C9CED4"           # uncertainty of a prediction (neutral, beneath the curves)
REFERENCE_FILL, REFERENCE_LINE = "#DFE3E7", "#89919A"

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Nimbus Sans", "Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 12, "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold", "mathtext.sf": "sans", "mathtext.cal": "sans:italic", "mathtext.fallback": "stixsans",
    "text.usetex": False, "axes.unicode_minus": True,
    "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False, "ps.useafm": False,
    "figure.dpi": 120, "figure.facecolor": "white", "axes.facecolor": "white",
    "savefig.facecolor": "white", "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.1,
    "text.color": INK, "axes.labelcolor": INK, "axes.labelsize": 15, "axes.titlesize": 13,
    "axes.titleweight": "normal", "axes.titlecolor": INK, "axes.titlelocation": "left",
    "axes.edgecolor": SPINE, "axes.linewidth": 0.85,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "axes.grid": False, "axes.grid.axis": "y", "axes.grid.which": "major",
    "grid.color": GRID, "grid.linewidth": 0.65, "grid.alpha": 1.0, "grid.linestyle": "-",
    "xtick.color": SPINE, "ytick.color": SPINE, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "xtick.labelsize": 12, "ytick.labelsize": 12, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 3.2, "ytick.major.size": 3.2, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.minor.size": 1.8, "ytick.minor.size": 1.8, "xtick.minor.width": 0.6, "ytick.minor.width": 0.6,
    "xtick.major.pad": 3.5, "ytick.major.pad": 3.5, "xtick.top": False, "ytick.right": False,
    "xtick.minor.visible": False, "ytick.minor.visible": False,
    "legend.fontsize": 11, "legend.frameon": False, "legend.labelspacing": 0.32,
    "legend.handlelength": 1.8, "legend.columnspacing": 1.1,
    "lines.linewidth": 1.85, "lines.markersize": 4.2, "errorbar.capsize": 0,
    "axes.prop_cycle": mpl.cycler(color=["#547FAE", "#389D84", "#A15C78", "#9580B5", "#DD9A5B",
                                         "#6FA56A", "#D4777B", "#187E83", "#858B91"]),
    "hatch.color": SPINE, "hatch.linewidth": 0.6,
    "image.cmap": "GnBu", "figure.constrained_layout.use": False, "figure.autolayout": False,
}

# ------------------------------------------------------------------------------------------------ semantic palettes
# One palette per scientific purpose; a colour keeps its meaning within a figure family.
# Truth flavour of a single jet (stacks, templates, fractions, SFs, HIER3): sky blue / amber / green. Stacks draw the
# fills at COMPONENT_ALPHA (distribution_style); FLAVOUR_FILL gives the same lighter shade as an opaque colour.
FLAVOUR_COLOUR = {"b": "#56B4E9", "c": "#E69F00", "light": "#009E73", "l": "#009E73"}
FLAVOUR_FILL = {"b": "#6FBFEC", "c": "#EAAD2E", "light": "#26AC88", "l": "#26AC88"}
FLAVOUR_ORDER = ("l", "c", "b")          # stack order bottom -> top, legend order top -> bottom reversed by callers
# A generator keeps its colour whatever role (nominal, alternative, pseudo-data source) it plays in a figure;
# bright, clean, separable as overlapping steps on white; kept in main and ratio panels.
GENERATOR_COLOUR = {"Powheg+Pythia8": "#578CD1", "Sherpa": "#34A99A", "MadGraph+Pythia8": "#AD83D6",
                    "Powheg+Herwig7": "#E9A05F"}
OBSERVED = "black"
SF_ONLY_COLOUR = "#C2185B"         # prediction with only the fitted SFs applied (plotdistributions fit --overlay sf_only)
COMPARISON_COLOUR = "#6A4C93"     # a second fit drawn beside prefit and postfit (plotdistributions fit --compare)
# Compared fits (template scenarios: nominal, ttbar templates, Z+jets templates, both): bright sky blue, coral, mint
# teal and gold, each with its own filled marker so that no identity relies on colour alone. Distinct from the
# flavour, generator and topology identities; the hollow grey diamond stays reserved for CDI/truth references.
SCENARIO_COLOUR = ("#3F8FD2", "#F08A72", "#27A99A", "#D8A52F", "#8FBF4D", "#E57FA0", "#2E3238", "#8E6BBF",
                   "#A57A4F")
SCENARIO_MARKER = ("o", "s", "^", "P", "v", "X", "h", "p", "*")
# Signed shifts (heatmaps of a change from a baseline): clean blue through near-white to coral.
SHIFT_CMAP_COLOURS = ("#2F78C4", "#8DBCE6", "#F7F8FA", "#F4A48E", "#D9503A")
# W truth pairs (W1 flavour first). Six unordered groups (ll / lc+cl / cc / lb+bl / cb+bc / bb: pastel green, pastel
# yellow, warm orange, light blue, pastel lavender, medium blue); the ordered counterpart of a mixed pair is a
# related deeper shade of the same hue (no hatching). The nine ordered pairs always stay separate in the numbers.
PAIR_ORDER = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
PAIR_COLOUR = {"ll": "#6CC08B", "lc": "#F3D35B", "cl": "#D9B532", "cc": "#F09A3E", "lb": "#9ED3F0",
               "bl": "#62AEDC", "cb": "#B79BE0", "bc": "#9277CC", "bb": "#2F7DC2"}
PAIR_GROUPS = {"ll": ("ll",), "lc+cl": ("lc", "cl"), "cc": ("cc",), "lb+bl": ("lb", "bl"), "cb+bc": ("cb", "bc"),
               "bb": ("bb",)}
# a group reads the same as its first ordered pair in grouped and nine-pair figures
PAIR_GROUP_COLOUR = {group: PAIR_COLOUR[members[0]] for group, members in PAIR_GROUPS.items()}
PAIR_AXIS_LABEL = "W1–W2 truth flavour"
# SV topology (W-pair SV state): a neutral-to-blue ramp that implies no truth flavour.
TOPOLOGY_COLOUR = {"No SV": "#D8DDE3", "One SV": "#91B8E0", "Both SVs": "#476B9C",
                   "W1 only": "#91B8E0", "W2 only": "#6A94CC"}
TOPOLOGY_ORDER = ("No SV", "One SV", "Both SVs")
# Prefit state in prefit/postfit overlays: a solid crimson total and open crimson ratio markers (postfit: neutral ink
# outline, filled black ratio markers). Used by no flavour, pair, generator or scenario identity.
PREFIT_COLOUR = "#D1495B"
# Threshold / category boundary guides (cut values on a continuous axis).
THRESHOLD = dict(color="#8A9099", lw=0.8, ls=(0, (3.5, 2.5)), zorder=1.7)

# ------------------------------------------------------------------------------------------------ concise labels
POPULATION = {"blep": "b-enhanced", "wprobe": "W probes", "zll": "Z+jets"}
PCBT_TEXT = {"100": "100–90", "90": "90–85", "85": "85–77", "77": "77–70", "70": "70–65", "65": "65–0"}


def pcbt_label(code) -> str:
    """'PCBT 85–77' for a PCBT interval code (upper edge, e.g. 85) or an explicit 'hi–lo' string."""
    text = PCBT_TEXT.get(str(code), str(code))
    return f"PCBT {text}"


def pt_label(low, high) -> str:
    """'20–40 GeV' (plain numbers, en dash)."""
    def number(value):
        value = float(value)
        return f"{value:g}"
    return f"{number(low)}–{number(high)} GeV"


def title(ax, *parts, **kw):
    """Short left-aligned title joined with ' · ' (population, selection); nothing else belongs in it."""
    text = " · ".join(str(p) for p in parts if p)
    kw = {"loc": "left", "fontsize": 13, "color": INK, "pad": 6, **kw}
    return ax.set_title(text, **kw)


def threshold(ax, value, *, axis: str = "x"):
    """Restrained grey guide at a configured cut value or category boundary."""
    line = ax.axvline if axis == "x" else ax.axhline
    return line(value, **THRESHOLD)


def apply() -> None:
    mpl.rcParams.update(RC)


apply()


def open_axes(ax, *, grid: str | None = "y") -> None:
    """Open axes with a restrained major grid on `grid` ("y", "x", "both" or None)."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set(visible=True, linewidth=0.85, color=SPINE)
    ax.set_axisbelow(True)
    ax.grid(False, which="both")
    if grid:
        ax.grid(True, axis=grid, which="major", color=GRID, linewidth=0.65)


def generator_colour(label: str) -> str:
    """Colour of the generator that owns a display label ('Sherpa (SL)' and 'Sherpa templates' are Sherpa)."""
    owners = sorted(GENERATOR_COLOUR, key=len, reverse=True)
    aliases = {"PP8": "Powheg+Pythia8", "Powheg": "Powheg+Pythia8", "MadGraph": "MadGraph+Pythia8",
               "MG": "MadGraph+Pythia8", "Herwig": "Powheg+Herwig7", "PH7": "Powheg+Herwig7"}
    for name in owners:
        if label.startswith(name):
            return GENERATOR_COLOUR[name]
    for alias, name in aliases.items():
        if label.startswith(alias):
            return GENERATOR_COLOUR[name]
    raise ValueError(f"No generator colour for {label!r}")


def core_widths(n: int) -> np.ndarray:
    return np.round(np.linspace(1.8, 1.4, n), 2)


def histogram_overlays(ax, edges, curves, *, scale: float = 1.0, halo: bool = False):
    """Crisp solid steps of dicts with values, label, color (optional linewidth/linestyle); NaN leaves a gap.

    Thin cores are drawn broadest first, so exactly coincident steps keep a visible shoulder without shifting x or y;
    an optional same-hue halo pass (halo=True) goes beneath them. Returns legend handles in input order."""
    edges = np.asarray(edges, float)
    styles = []
    for curve, default in zip(curves, core_widths(len(curves))):
        values = np.asarray(curve["values"], float)
        if values.shape != (len(edges) - 1,):
            raise ValueError(f"{curve['label']}: {values.shape} values for {len(edges) - 1} bins")
        styles.append((values, curve["color"], curve.get("linewidth", default), curve.get("linestyle", "-"),
                       curve["label"]))
    if halo:
        for values, color, width, line, _ in styles:
            ax.stairs(values, edges, baseline=None, color=color, linewidth=scale * (width + 1.8), linestyle=line,
                      alpha=0.13, zorder=2.5, joinstyle="miter", capstyle="butt")
    for rank, (values, color, width, line, _) in enumerate(sorted(styles, key=lambda item: -item[2])):
        ax.stairs(values, edges, baseline=None, color=color, linewidth=scale * width, linestyle=line,
                  zorder=4 + 0.1 * rank, joinstyle="miter", capstyle="butt")
    return [Line2D([], [], color=color, linewidth=scale * width, linestyle=line, label=label)
            for _, color, width, line, label in styles]


def unity(ax, value: float = 1.0, *, axis: str = "y") -> None:
    """Neutral dashed reference (unity ratio, SF = 1, NF = 1)."""
    line = ax.axhline if axis == "y" else ax.axvline
    line(value, color=GUIDE, linewidth=0.8, linestyle="--", zorder=1.8)


def legend_above(ax, handles=None, labels=None, *, columns: int = 4, title: str | None = None, **kw):
    """Frameless legend centred above the axes; `title` (optional) is set left-aligned ABOVE the legend.

    Handles without labels take the labels of the handles. With `title`, the legend is measured at the final axes
    geometry and the title is lifted clear of it (no title/legend collision for any number of legend rows)."""
    if handles is None:
        handles, labels = ax.get_legend_handles_labels()
    if not handles:
        if title:
            ax.set_title(title, loc="left")
        return None
    if labels is None:
        labels = [h.get_label() for h in handles]
    legend = ax.legend(handles=list(handles), labels=list(labels), ncols=min(columns, len(handles)),
                       loc="lower center", bbox_to_anchor=(0.5, 1.01), borderaxespad=0.3, frameon=False, **kw)
    if title:
        fig = ax.figure
        renderer = fig.canvas.get_renderer()
        top = legend.get_window_extent(renderer).y1 - ax.get_window_extent(renderer).y1
        ax.set_title(title, loc="left", pad=max(6.0, top * 72.0 / fig.dpi + 4.0))
    return legend


def percent_text(fraction: float) -> str:
    """Displayed share with one decimal; a share that is neither 0 nor 1 never reads '0.0%' or '100.0%'."""
    if 0.9995 <= fraction < 1:
        return ">99.9%"
    if 0 < fraction < 0.0005:
        return "<0.1%"
    return f"{100 * fraction:.1f}%"


def segment_labels(ax, segments, *, horizontal: bool, thickness: float, fontsize: float = 9.0, alpha: float = 1.0):
    """Percentages inside stacked-fraction bars where they fit; returns how many were placed.

    segments: (position, start, share, colour[, name]) with `position` the bar centre on the category axis and the
    segment spanning [start, start + share] on the fraction axis; `thickness` is the bar width in category-axis data
    units. A label is kept only if its rendered box fits inside the segment (measured at the final axes geometry, no
    fixed minimum share). Its colour contrasts with the fill as drawn (colour blended with white at `alpha`). Returns
    the positive segments that did not fit, for an optional restrained label outside the bar; the exact shares
    belong in the numerical companion."""
    from matplotlib.colors import to_rgb

    renderer = ax.figure.canvas.get_renderer()

    def pixels(a, b):
        p, q = ax.transData.transform([a, b])
        return abs(q - p)

    unplaced = []
    for segment in segments:
        position, start, share, colour = segment[:4]
        if not np.isfinite(share) or share <= 0:
            continue
        x, y = (start + share / 2, position) if horizontal else (position, start + share / 2)
        rgb = np.array(to_rgb(colour)) * alpha + (1 - alpha)
        luminance = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]
        text = ax.text(x, y, percent_text(share), ha="center", va="center", fontsize=fontsize, zorder=6,
                       color=INK if luminance > 0.45 else "white")
        box = text.get_window_extent(renderer)
        if horizontal:
            along = pixels((start, position), (start + share, position))[0]
            across = pixels((0, position - thickness / 2), (0, position + thickness / 2))[1]
            fits = along >= box.width + 5 and across >= box.height + 1
        else:
            along = pixels((position, start), (position, start + share))[1]
            across = pixels((position - thickness / 2, 0), (position + thickness / 2, 0))[0]
            fits = along >= box.height + 2 and across >= box.width + 3
        if not fits:
            text.remove()
            unplaced.append(segment)
    return unplaced


def note(ax, text: str, *, x: float = 0.03, y: float = 0.96, **kw):
    """Short selection line inside the axes, upper left."""
    kw = {"fontsize": 11.5, "color": CAPTION, "va": "top", "ha": "left", "linespacing": 1.3, **kw}
    return ax.text(x, y, text, transform=ax.transAxes, zorder=9, **kw)


def parse_formats(raw) -> list[str]:
    """Output formats from a comma-separated string or a sequence: pdf and/or png."""
    items = raw.split(",") if isinstance(raw, str) else list(raw)
    formats = [str(item).strip().lstrip(".").lower() for item in items if str(item).strip()]
    if not formats or not set(formats) <= {"pdf", "png"} or len(set(formats)) != len(formats):
        raise ValueError("formats: distinct values from pdf, png")
    return formats


def save(fig, stem, formats=("pdf", "png"), *, dpi: int = 300, close: bool = True, tight: bool = False) -> list[Path]:
    """Vector PDF with embedded fonts and lossless 300 dpi PNG from one drawn figure (tight: crop to the content)."""
    import matplotlib.pyplot as plt

    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    outputs = []
    for fmt in formats:
        fmt = str(fmt).strip().lstrip(".").lower()
        if fmt not in {"pdf", "png", "svg"}:
            raise ValueError(f"Unsupported plot format {fmt!r}")
        path = stem.with_name(f"{stem.name}.{fmt}")
        fig.savefig(path, dpi=dpi, metadata={"Creator": STYLE} if fmt in ("pdf", "svg") else None,
                    **({"bbox_inches": "tight", "pad_inches": 0.05} if tight else {}))
        outputs.append(path)
    if close:
        plt.close(fig)
    return outputs
