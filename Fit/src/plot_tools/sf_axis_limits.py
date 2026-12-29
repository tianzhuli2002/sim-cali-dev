"""Axis-limit helpers for fitted scale-factor plots.

The fitted bins define the relevant pT domain and the displayed SF range. The central values of an external CDI or
truth reference are kept inside the frame (a closure or calibration comparison must show its reference), while the
reference error bars may extend beyond it, so they cannot compress the fitted result's y-axis.
"""

from __future__ import annotations

import math
from numbers import Real


def _number(value):
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def _finite_values(values, *, name: str) -> list[float]:
    result = []
    for value in values:
        number = _number(value)
        if number is None:
            raise ValueError(f"{name} contains a non-finite value: {value!r}")
        result.append(number)
    return result


def _is_sequence(value) -> bool:
    return not isinstance(value, (str, bytes, Real)) and hasattr(value, "__iter__")


def _split_errors(values, size: int, *, name: str) -> tuple[list[float], list[float]]:
    """Return lower/upper absolute errors in Matplotlib-compatible forms."""

    if values is None:
        zeros = [0.0] * size
        return zeros, zeros.copy()

    if isinstance(values, Real):
        error = abs(float(values))
        if not math.isfinite(error):
            raise ValueError(f"{name} is non-finite: {values!r}")
        repeated = [error] * size
        return repeated, repeated.copy()

    sequence = list(values)
    if len(sequence) == 2 and all(_is_sequence(item) for item in sequence):
        lower = _finite_values(sequence[0], name=f"{name} lower")
        upper = _finite_values(sequence[1], name=f"{name} upper")
        if len(lower) != size or len(upper) != size:
            raise ValueError(
                f"{name} asymmetric lengths do not match the {size} plotted points"
            )
        return [abs(x) for x in lower], [abs(x) for x in upper]

    symmetric = _finite_values(sequence, name=name)
    if len(symmetric) != size:
        raise ValueError(f"{name} length mismatch: expected {size}, got {len(symmetric)}")
    symmetric = [abs(x) for x in symmetric]
    return symmetric, symmetric.copy()


def _set_padded_xlim(ax, lower: float, upper: float, *, padding_fraction: float) -> None:
    edges = getattr(ax, "_sf_pt_edges", None)
    if edges:                       # physical log pT axis of the calibrated bins (sf_plot_style.pt_axis)
        ax.set_xlim(edges[0] / 1.10, edges[-1] * 1.10)     # also a single pT bin (one point, no range of its own)
        return

    if upper <= lower:
        raise ValueError(f"Invalid x range: [{lower}, {upper}]")

    if ax.get_xscale() == "log":
        if lower <= 0:
            raise ValueError(f"Logarithmic pT axes require a positive lower edge; got {lower}")
        log_lower = math.log(lower)
        log_upper = math.log(upper)
        padding = padding_fraction * (log_upper - log_lower)
        ax.set_xlim(math.exp(log_lower - padding), math.exp(log_upper + padding))
        return

    padding = max(1.0e-12, padding_fraction * (upper - lower))
    ax.set_xlim(lower - padding, upper + padding)


def _set_fit_center_ticks(ax, centers, *, maximum_ticks: int = 8) -> None:
    if getattr(ax, "_sf_pt_edges", None):      # the pT axis is labelled at its bin edges
        return
    unique = sorted({_number(value) for value in centers if _number(value) is not None})
    if not unique or len(unique) > maximum_ticks:
        return
    ax.set_xticks(unique)
    ax.set_xticklabels([str(int(x)) if float(x).is_integer() else f"{x:g}" for x in unique])


def _set_y_envelope(
    ax,
    lower_values,
    upper_values,
    *,
    include_unity: bool,
    padding_fraction: float,
    minimum_padding: float,
) -> None:
    if not lower_values or not upper_values:
        return

    lower = min(lower_values)
    upper = max(upper_values)
    if include_unity:
        lower = min(lower, 1.0)
        upper = max(upper, 1.0)

    span = max(0.0, upper - lower)
    padding = max(float(minimum_padding), float(padding_fraction) * span)
    # a panel naming native reference intervals at its bottom (sf_plot_style.annotate_reference_bins) keeps that
    # band free of central values
    band = 0.10 * (span + 2 * padding) if getattr(ax, "_sf_label_band", False) else 0.0
    ax.set_ylim(lower - padding - band, upper + padding)


def apply_fit_array_limits(
    ax,
    x_values,
    y_values,
    *,
    x_errors=None,
    y_errors=None,
    set_x: bool = True,
    include_unity: bool = True,
    x_padding_fraction: float = 0.0125,
    y_padding_fraction: float = 0.08,
    minimum_y_padding: float = 0.002,
    label_fit_centers: bool = True,
    reference_values=None,
    reference_errors=None,
) -> None:
    """Apply x and y limits from the fitted points and their uncertainties, and keep the central values of the
    reference (CDI or generator truth) inside the frame. reference_errors (ordinary plotsf, symmetric, aligned
    with reference_values) keeps the full reference uncertainty inside the frame too; without it the reference
    error bars may extend beyond the frame."""

    xs = _finite_values(list(x_values), name="fitted x values")
    ys = _finite_values(list(y_values), name="fitted y values")
    if not xs or len(xs) != len(ys):
        raise ValueError("Fitted x/y arrays must be non-empty and have equal lengths")

    xlo, xhi = _split_errors(x_errors, len(xs), name="fitted x errors")
    ylo, yhi = _split_errors(y_errors, len(ys), name="fitted y errors")

    fit_low = min(x - error for x, error in zip(xs, xlo))
    fit_high = max(x + error for x, error in zip(xs, xhi))
    lower_y = [y - error for y, error in zip(ys, ylo)]
    upper_y = [y + error for y, error in zip(ys, yhi)]
    if reference_values is not None:
        errors = list(reference_errors) if reference_errors is not None else [0.0] * len(reference_values)
        pairs = [(_number(x), abs(_number(e) or 0.0)) for x, e in zip(reference_values, errors)]
        pairs = [(x, e) for x, e in pairs if x is not None]
        lower_y += [x - e for x, e in pairs]
        upper_y += [x + e for x, e in pairs]

    if set_x:
        _set_padded_xlim(ax, fit_low, fit_high, padding_fraction=x_padding_fraction)
        if label_fit_centers:
            _set_fit_center_ticks(ax, xs)

    _set_y_envelope(
        ax,
        lower_y,
        upper_y,
        include_unity=include_unity,
        padding_fraction=y_padding_fraction,
        minimum_padding=minimum_y_padding,
    )


def _fit_rows(rows) -> list[dict]:
    """Validate and normalise fitted rows used to determine plot limits."""

    valid = []
    for index, row in enumerate(rows):
        context = (
            f"row={index}, fit={row.get('fit_label', '<unknown>')}, "
            f"flavour={row.get('flavour', '<unknown>')}, "
            f"WP={row.get('wp', '<unknown>')}"
        )
        low = _number(row.get("pt_low"))
        high = _number(row.get("pt_high"))
        sf = _number(row.get("sf"))
        error = _number(row.get("sf_error"))
        if low is None or high is None or sf is None or error is None:
            raise ValueError(f"Malformed fitted SF row ({context}): {row}")
        if high <= low:
            raise ValueError(f"Invalid fitted pT interval [{low}, {high}] ({context})")

        center = _number(row.get("pt_center"))
        if center is None:
            center = 0.5 * (low + high)
        if not low <= center <= high:
            raise ValueError(
                f"Fitted pT centre {center} lies outside [{low}, {high}] ({context})"
            )

        copied = dict(row)
        copied.update(
            {
                "pt_low": low,
                "pt_high": high,
                "pt_center": center,
                "sf": sf,
                "sf_error": abs(error),
            }
        )
        valid.append(copied)
    return valid



def apply_fit_pt_xlim(
    ax,
    rows,
    *,
    x_padding_fraction: float = 0.0125,
    label_fit_centers: bool = True,
) -> None:
    valid = _fit_rows(rows)
    if not valid:
        return
    fit_low = min(row["pt_low"] for row in valid)
    fit_high = max(row["pt_high"] for row in valid)
    _set_padded_xlim(ax, fit_low, fit_high, padding_fraction=x_padding_fraction)
    if label_fit_centers:
        _set_fit_center_ticks(ax, [row["pt_center"] for row in valid])


def apply_fit_sf_ylim(
    ax,
    rows,
    *,
    include_unity: bool = True,
    y_padding_fraction: float = 0.08,
    minimum_y_padding: float = 0.002,
) -> None:
    valid = _fit_rows(rows)
    if not valid:
        return

    lower_y = [row["sf"] - row["sf_error"] for row in valid]
    upper_y = [row["sf"] + row["sf_error"] for row in valid]
    # the drawn reference stays inside the frame with its uncertainty (as apply_fit_array_limits with
    # reference_errors) when the settings show it
    for row in rows:
        value = _number(row.get("reference_sf"))
        if value is None:
            continue
        error = _number(row.get("reference_error")) if row.get("show_reference_uncertainty", True) else None
        lower_y.append(value - abs(error or 0.0))
        upper_y.append(value + abs(error or 0.0))

    _set_y_envelope(
        ax,
        lower_y,
        upper_y,
        include_unity=include_unity,
        padding_fraction=y_padding_fraction,
        minimum_padding=minimum_y_padding,
    )


def apply_fit_row_limits(ax, rows) -> None:
    """Apply fitted-domain x limits and the fitted SF uncertainty envelope."""

    apply_fit_pt_xlim(ax, rows)
    apply_fit_sf_ylim(ax, rows)
