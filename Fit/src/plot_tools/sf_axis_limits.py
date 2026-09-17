"""Axis-limit helpers for fitted scale-factor plots.

Each panel is scaled from every visible fitted/reference envelope.  Reference
errors are included only when the corresponding error bars are actually drawn.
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
    ax.set_ylim(lower - padding, upper + padding)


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
    include_reference_errors: bool = True,
) -> None:
    """Apply limits from fitted points and all visible reference quantities."""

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
        refs = _finite_values(list(reference_values), name="reference values")
        if len(refs) != len(ys):
            raise ValueError(
                "Reference values must have the same length as fitted y values"
            )
        rlo, rhi = _split_errors(
            reference_errors if include_reference_errors else None,
            len(refs),
            name="reference errors",
        )
        lower_y.extend(ref - error for ref, error in zip(refs, rlo))
        upper_y.extend(ref + error for ref, error in zip(refs, rhi))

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
    include_reference_errors: bool = True,
) -> None:
    valid = _fit_rows(rows)
    if not valid:
        return

    lower_y = [row["sf"] - row["sf_error"] for row in valid]
    upper_y = [row["sf"] + row["sf_error"] for row in valid]

    references = []
    reference_errors = []
    for row in valid:
        reference = _number(row.get("reference_sf"))
        if reference is None:
            continue
        references.append(reference)
        error = _number(row.get("reference_error"))
        reference_errors.append(0.0 if error is None else abs(error))
    if references:
        if len(references) != len(valid):
            # A comparison table may contain rows without references.  Those
            # rows still contribute fitted envelopes; only finite references
            # are added below.
            for row in valid:
                reference = _number(row.get("reference_sf"))
                if reference is not None:
                    lower_y.append(
                        reference - (
                            abs(_number(row.get("reference_error")) or 0.0)
                            if include_reference_errors else 0.0
                        )
                    )
                    upper_y.append(
                        reference + (
                            abs(_number(row.get("reference_error")) or 0.0)
                            if include_reference_errors else 0.0
                        )
                    )
        else:
            lower_y.extend(
                reference - (error if include_reference_errors else 0.0)
                for reference, error in zip(references, reference_errors)
            )
            upper_y.extend(
                reference + (error if include_reference_errors else 0.0)
                for reference, error in zip(references, reference_errors)
            )

    _set_y_envelope(
        ax,
        lower_y,
        upper_y,
        include_unity=include_unity,
        padding_fraction=y_padding_fraction,
        minimum_padding=minimum_y_padding,
    )


def apply_fit_row_limits(
    ax,
    rows,
    *,
    include_reference_errors: bool | None = None,
) -> None:
    """Apply limits from the visible fitted/reference envelopes.

    ``rows`` is normally one panel's data.  Reference error bars are included
    only when the same rows are configured to display them; a hidden
    reference uncertainty still contributes its central marker, never a
    silently invisible envelope.
    """

    apply_fit_pt_xlim(ax, rows)
    if include_reference_errors is None:
        reference_rows = [
            row for row in rows if _number(row.get("reference_sf")) is not None
        ]
        flags = {
            bool(row.get("show_reference_uncertainty", True))
            for row in reference_rows
        }
        if len(flags) > 1:
            raise ValueError(
                "Rows in one SF panel disagree on show_reference_uncertainty"
            )
        include_reference_errors = bool(flags) and flags.pop()
    apply_fit_sf_ylim(
        ax,
        rows,
        include_reference_errors=include_reference_errors,
    )
