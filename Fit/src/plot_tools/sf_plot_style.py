# src/plot_tools/sf_plot_style.py

from __future__ import annotations

# Import applies the established SF plotting style.
import smplotlib  # noqa: F401

import os
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from matplotlib.ticker import FormatStrFormatter, LogLocator, NullFormatter

from selection_catalogue import (
    PCBT_INTERVAL_DISPLAY_LABELS,
    PCBT_THRESHOLD_TO_INTERVAL,
    pt_interval_display_label,
)



FLAV_AXIS = {"l": 0, "c": 1, "b": 2}

FLAV_COLOUR = {
    "l": "plum",
    "c": "blueviolet",
    "b": "cornflowerblue",
}

PCBT_WP_LABELS = {
    int(threshold): PCBT_INTERVAL_DISPLAY_LABELS[interval]
    for threshold, interval in PCBT_THRESHOLD_TO_INTERVAL.items()
}


# Shared typography for all Fit plots.  Keep diagnostic plots aligned with
# the established plotsf appearance.
PLOT_TITLE_SIZE = 12
PLOT_AXIS_LABEL_SIZE = 12
PLOT_TICK_SIZE = 11
PLOT_LEGEND_SIZE = 10
PLOT_ANNOTATION_SIZE = 7

FLAVOUR_ORDER = ("l", "c", "b")
FLAVOUR_LABEL = {"l": "light", "c": "charm", "b": "bottom"}
FLAVOUR_DISPLAY = {
    "l": "Light-jet",
    "c": "Charm-jet",
    "b": "Bottom-jet",
}
REGION_LABEL = {
    "ttbar_b_enhanced": r"$t\bar{t}$ b-enhanced",
    "ttbar_lc_enhanced": r"$t\bar{t}$ l/c-enhanced",
    "zll": r"$Z\rightarrow\ell\ell$",
}


def format_pt_range(
    low: int | float,
    high: int | float,
    *,
    unit: bool = False,
    math_text: bool = False,
) -> str:
    """Return an ASCII-source pT interval with deterministic rendering."""
    interval = pt_interval_display_label(low, high)
    if math_text:
        interval = interval.replace("–", "-")
        return (
            rf"${interval}\,\mathrm{{GeV}}$"
            if unit
            else rf"${interval}$"
        )
    return f"{interval} GeV" if unit else interval


def format_region_label(region: str) -> str:
    try:
        return REGION_LABEL[region]
    except KeyError as error:
        raise ValueError(f"Unknown plotting region: {region!r}") from error


def format_flavour_label(flavour: str, *, jet: bool = False) -> str:
    try:
        return FLAVOUR_DISPLAY[flavour] if jet else FLAVOUR_LABEL[flavour]
    except KeyError as error:
        raise ValueError(f"Unknown plotting flavour: {flavour!r}") from error


def format_public_axis(ax) -> None:
    """Apply the standard plotsf-sized labels and ticks to one axis."""
    ax.tick_params(
        axis="both",
        which="major",
        labelsize=PLOT_TICK_SIZE,
        length=4.0,
        width=0.8,
    )


# -------------------------------------------------------------------------
# Output helpers
# -------------------------------------------------------------------------


def resolve_output_extension(args) -> str:
    """
    Resolve output format from args.

    Defaults to png. Only png/pdf/svg are accepted.
    """
    fmt = str(getattr(args, "output_format", "png") or "png").strip()
    fmt = fmt.lstrip(".").lower()
    return fmt if fmt in {"png", "pdf", "svg"} else "png"


def save_figure(fig, path: str | os.PathLike, *, dpi: int = 300) -> None:
    """
    Save and close a matplotlib figure.

    Uses bbox_inches='tight' to avoid clipped labels/legends.
    """
    import matplotlib.pyplot as plt

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def save_figure_formats(fig, stem: str | os.PathLike, formats) -> list[Path]:
    """Save one figure in each configured format and close it once.

    ``save_figure`` remains the single-format primitive used by older callers;
    this small companion makes the settings-level ``formats`` option work for
    the established SF plotters without reopening or redrawing a figure.
    """
    # Import locally so this helper remains safe for callers that only need
    # the style constants and do not otherwise import pyplot.
    import matplotlib.pyplot as plt

    stem = Path(stem)
    formats = tuple(str(value).strip().lstrip(".").lower() for value in formats if str(value).strip())
    if not formats or any(value not in {"png", "pdf", "svg"} for value in formats):
        raise ValueError(f"Unsupported plot formats: {formats}")
    outputs = []
    stem.parent.mkdir(parents=True, exist_ok=True)
    for value in formats:
        path = stem.with_suffix(f".{value}")
        fig.savefig(path, dpi=300, bbox_inches="tight")
        outputs.append(path)
    plt.close(fig)
    return outputs


# -------------------------------------------------------------------------
# Axis / canvas styling
# -------------------------------------------------------------------------


def add_sf_unity_line(ax) -> None:
    """
    Add the standard SF=1 reference line.
    """
    ax.axhline(
        y=1.0,
        color="salmon",
        linestyle="--",
        linewidth=1.25,
        alpha=0.80,
        zorder=0,
    )


def format_sf_axis(ax, flav: str, *, anti_sf: bool = False) -> None:
    """
    Apply standard y-axis formatting for an SF panel.
    """
    add_sf_unity_line(ax)

    ax.yaxis.set_major_formatter(
        FormatStrFormatter("%.4f" if anti_sf else "%.2f")
    )

    ax.grid(True, which="major", axis="both", alpha=0.28, linewidth=0.8)
    ax.grid(True, which="minor", axis="x", alpha=0.14, linewidth=0.5)

    ax.set_ylabel(f"{flav}-jets SF")

    ax.tick_params(axis="both", which="major", labelsize=PLOT_TICK_SIZE)
    ax.tick_params(axis="both", which="minor", labelsize=PLOT_LEGEND_SIZE)


def _format_logx(ax, *, xmin: float = 15.0, xmax: float = 1500.0) -> None:
    """
    Apply the standard log-pT axis formatting.
    """
    ax.set_xscale("log")
    ax.set_xlim(xmin, xmax)

    ax.xaxis.set_major_locator(LogLocator(base=10.0, numticks=5))
    ax.xaxis.set_minor_locator(
        LogLocator(base=10.0, subs=tuple(range(2, 10)), numticks=50)
    )
    ax.xaxis.set_minor_formatter(NullFormatter())


def build_sf_canvas(
    flavours,
    *,
    xlabel: str = "Jet $p_T$ [GeV]",
    logx: bool = True,
    title: str | None = None,
):
    """
    Build the standard SF plotting canvas.

    The returned axs object always preserves the [l,c,b] indexed layout:
        axs[FLAV_AXIS["l"]], axs[FLAV_AXIS["c"]], axs[FLAV_AXIS["b"]]

    Only the requested flavour panels are created. Unrequested flavours are None.
    """
    import matplotlib.pyplot as plt

    flavours = [flav for flav in flavours if flav in FLAV_AXIS]

    if not flavours:
        raise ValueError("No valid flavours requested for SF canvas.")

    axs = [None, None, None]

    if len(flavours) == 1:
        fig, ax = plt.subplots(figsize=(10.0, 6.0))
        axs[FLAV_AXIS[flavours[0]]] = ax

        if logx:
            _format_logx(ax)

        ax.set_xlabel(xlabel, fontsize=PLOT_AXIS_LABEL_SIZE)

        if title:
            ax.set_title(title, fontsize=PLOT_TITLE_SIZE)

        fig.subplots_adjust(left=0.13, right=0.97, top=0.91, bottom=0.13)
        return fig, axs

    fig_height = 3.0 * len(flavours)
    fig = plt.figure(figsize=(8.0, fig_height))
    gs = fig.add_gridspec(len(flavours), hspace=0.0)
    created_axes = list(gs.subplots(sharex=True))

    if len(flavours) == 2:
        created_axes = list(created_axes)
    else:
        created_axes = list(created_axes)

    for flav, ax in zip(flavours, created_axes):
        axs[FLAV_AXIS[flav]] = ax

    bottom_ax = created_axes[-1]

    if logx:
        _format_logx(bottom_ax)

    bottom_ax.set_xlabel(xlabel, fontsize=PLOT_AXIS_LABEL_SIZE)

    for ax in created_axes[:-1]:
        ax.tick_params(labelbottom=False)

    if title:
        created_axes[0].set_title(title, fontsize=PLOT_TITLE_SIZE)

    fig.subplots_adjust(left=0.13, right=0.97, top=0.93, bottom=0.08)

    return fig, axs


def hide_touching_ticklabel(ax) -> None:
    """
    Hide the upper-most y tick label on a lower panel.

    This avoids overlapping y tick labels between stacked panels when hspace=0.
    """
    yticks = ax.get_yticklabels()
    if yticks:
        yticks[-1].set_visible(False)
        yticks[-1].set_fontsize(5)


def hide_touching_ticklabels(axs) -> None:
    """
    Apply the stacked-panel tick-label cleanup to all lower axes.
    """
    for ax in axs[1:]:
        if ax is not None:
            hide_touching_ticklabel(ax)


# -------------------------------------------------------------------------
# Plotting primitive styles
# -------------------------------------------------------------------------


def sf_errorbar_kwargs(flav: str, *, alpha: float = 1.0) -> dict:
    """
    Standard keyword arguments for fitted SF points.

    Usage:
        ax.errorbar(
            Pts,
            SFs,
            xerr=errPts,
            yerr=errSFs,
            **sf_errorbar_kwargs("b"),
        )
    """
    colour = FLAV_COLOUR[flav]

    return {
        "fmt": "o",
        "color": colour,
        "markerfacecolor": colour,
        "markeredgecolor": colour,
        "markeredgewidth": 0.35,
        "markersize": 5.8,
        "elinewidth": 1.25,
        "capsize": 2.5,
        "capthick": 1.0,
        "alpha": alpha,
        "linestyle": "None",
        "zorder": 5,
    }


def reference_errorbar_kwargs(
    *,
    marker: str = "D",
    alpha: float = 0.6,
    colour: str = "0.38",
) -> dict:
    """Style truth/CDI points so their uncertainties remain visible."""

    return {
        "fmt": marker,
        "color": colour,
        "markerfacecolor": "white",
        "markeredgecolor": colour,
        "markeredgewidth": 1.15,
        "markersize": 5.8,
        "elinewidth": 1.30,
        "capsize": 2.8,
        "capthick": 1.10,
        "alpha": alpha,
        "linestyle": "None",
        "zorder": 8,
    }



# -------------------------------------------------------------------------
# Legend helpers
# -------------------------------------------------------------------------


def _fit_handles(*, alpha: float = 1.0, flavours=None):
    """
    Tuple handle showing fitted SF colours in one legend entry.
    """
    if flavours is None:
        flavours = ("l", "c", "b")

    return tuple(
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="None",
            color=FLAV_COLOUR[flav],
            markerfacecolor=FLAV_COLOUR[flav],
            markeredgecolor=FLAV_COLOUR[flav],
            markeredgewidth=0.35,
            markersize=6,
            alpha=alpha,
        )
        for flav in flavours
    )


def _reference_handle(
    marker: str = "D",
    *,
    colour: str = "0.38",
    alpha: float = 0.6,
):
    """Open grey marker used for truth/CDI/reference SFs."""

    return Line2D(
        [0],
        [0],
        marker=marker,
        linestyle="None",
        color=colour,
        markerfacecolor="white",
        markeredgecolor=colour,
        markeredgewidth=1.15,
        markersize=6,
        alpha=alpha,
    )



def add_sf_legend(
    ax,
    reference_label: str | None,
    *,
    nominal_fit: bool = False,
    external_reference: bool = False,
    flavours=None,
    loc: str = "upper right",
    fontsize: int = 12,
) -> None:
    """
    Add the standard SF legend.

    nominal_fit=True gives:
        Nominal fit SFs
        Alt fit SFs
        reference_label

    nominal_fit=False gives:
        Fit SFs
        reference_label
    """
    if nominal_fit:
        handles = [
            _fit_handles(alpha=0.55, flavours=flavours),
            _fit_handles(alpha=1.0, flavours=flavours),
        ]
        labels = [
            "Nominal fit SFs",
            "Alt fit SFs",
        ]
    else:
        handles = [
            _fit_handles(alpha=1.0, flavours=flavours),
        ]
        labels = [
            "Fit SFs",
        ]

    if reference_label is not None:
        handles.append(_reference_handle())
        labels.append(reference_label)

    if external_reference:
        handles.append(_reference_handle(marker="^"))
        labels.append("External reference")

    ax.legend(
        handles=handles,
        labels=labels,
        handler_map={tuple: HandlerTuple(ndivide=None)},
        loc=loc,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="black",
        fontsize=fontsize,
        borderpad=0.6,
        handlelength=1.8,
        handletextpad=0.8,
        labelspacing=0.5,
    )


# -------------------------------------------------------------------------
# Label helpers
# -------------------------------------------------------------------------


def pcbt_label(wp: int | str) -> str:
    """
    Return a human-readable PCBT bin label.
    """
    try:
        return PCBT_WP_LABELS[int(wp)]
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"Unknown PCBT working point: {wp!r}") from error


def run_lumi_label(*, is_run2: bool) -> str:
    """Return the standard data-taking label used by Fit plots."""

    return "Run 2 140/fb" if is_run2 else "Run 3 166/fb"


def make_gn2_pcbt_title(
    *,
    wp: int | str,
    reco_alg: str,
    is_run2: bool = False,
    anti_sf: bool = False,
    tagger: str = "GN2v01",
) -> str:
    """Return the standard PCBT SF title from explicit fit settings."""

    wp_label = PCBT_INTERVAL_DISPLAY_LABELS["100-90"] if anti_sf else pcbt_label(wp)
    return (
        f"{run_lumi_label(is_run2=is_run2)}, "
        f"{tagger} {wp_label}, {reco_alg}"
    )
