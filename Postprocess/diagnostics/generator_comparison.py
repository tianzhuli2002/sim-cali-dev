#!/usr/bin/env python3
"""Standalone generator-comparison diagnostics for Fit-ready ROOT inputs.

The command deliberately has no Fit imports.  Every ROOT path used for a
comparison is supplied explicitly by the caller, while the six common PCBT
intervals and the ordered W-probe pair vocabulary are kept here as physical
diagnostic conventions.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from typing import Iterable


COMMON_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
W_PROBE_PT_CELLS = tuple(
    (w1, w2)
    for w1_index, w1 in enumerate(COMMON_PT)
    for w2_index, w2 in enumerate(COMMON_PT)
    if w1_index >= w2_index
)
PCBT_INTERVALS = (
    ("100-90", "100"),
    ("90-85", "90"),
    ("85-77", "85"),
    ("77-70", "77"),
    ("70-65", "70"),
    ("65-0", "65"),
)
W_PROBE_PAIRS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")


def parse_source_spec(spec: str) -> tuple[str, Path]:
    """Parse one explicit ``LABEL=ROOT_FILE`` source specification."""
    label, separator, filename = str(spec).partition("=")
    label = label.strip()
    filename = filename.strip()
    if not separator or not label or not filename:
        raise ValueError(f"Source must be LABEL=ROOT_FILE, got {spec!r}")
    path = Path(filename).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Generator source does not exist: {path}")
    return label, path


def weighted_efficiency(pass_sumw, fail_sumw, pass_sumw2, fail_sumw2):
    """Return weighted P/(P+F) and its independent Sumw2 uncertainty."""
    values = tuple(float(value) for value in (pass_sumw, fail_sumw, pass_sumw2, fail_sumw2))
    if not all(math.isfinite(value) for value in values):
        raise ValueError(f"Non-finite efficiency inputs: {values}")
    if values[2] < 0 or values[3] < 0 or values[0] + values[1] <= 0:
        raise ValueError(f"Invalid efficiency inputs: {values}")
    total = values[0] + values[1]
    efficiency = values[0] / total
    variance = (
        values[1] ** 2 * values[2] + values[0] ** 2 * values[3]
    ) / total ** 4
    if variance < 0 or not math.isfinite(variance):
        raise ValueError(f"Invalid efficiency variance: {variance}")
    return efficiency, math.sqrt(variance)


def ratio_with_uncertainty(numerator, numerator_error, denominator, denominator_error):
    numerator = float(numerator)
    denominator = float(denominator)
    numerator_error = abs(float(numerator_error))
    denominator_error = abs(float(denominator_error))
    if not all(math.isfinite(value) for value in (
        numerator, denominator, numerator_error, denominator_error
    )) or denominator == 0:
        raise ValueError(
            "Invalid ratio inputs: "
            f"num={numerator}, num_err={numerator_error}, "
            f"den={denominator}, den_err={denominator_error}"
        )
    ratio = numerator / denominator
    error = math.sqrt(
        (numerator_error / denominator) ** 2
        + (numerator * denominator_error / denominator ** 2) ** 2
    )
    return ratio, error


def _comparison_ratio(numerator, numerator_error, denominator, denominator_error):
    """Return a ratio, leaving bins with no reference denominator undefined."""
    if float(denominator) == 0.0:
        # A zero reference has no meaningful comparison, including when the
        # comparison has non-zero content.  NaN makes the gap explicit in
        # both the CSV and matplotlib; it must never be presented as zero.
        return math.nan, math.nan
    return ratio_with_uncertainty(
        numerator, numerator_error, denominator, denominator_error
    )


def fraction_with_uncertainty(value, error, components, *, component_index=None):
    """Return one component fraction with the shared-total covariance kept."""
    value = float(value)
    error = abs(float(error))
    components = [(float(item), abs(float(item_error))) for item, item_error in components]
    total = sum(item for item, _ in components)
    if not all(math.isfinite(item) for item in (value, error, total)):
        raise ValueError("Non-finite composition inputs")
    # Signed MC weights can make one ordered-pair contribution negative; the
    # physical closure is the signed fraction sum, so only the total
    # denominator is required to be positive.
    if total <= 0 or error < 0:
        raise ValueError(f"Invalid composition inputs: value={value}, error={error}, total={total}")
    if component_index is None:
        matches = [
            index for index, item in enumerate(components)
            if item == (value, error)
        ]
        if len(matches) != 1:
            raise ValueError("component_index is required for repeated composition inputs")
        component_index = matches[0]
    if not 0 <= int(component_index) < len(components):
        raise ValueError(f"Invalid composition component index: {component_index}")
    variance = (
        error * (total - value) / total ** 2
    ) ** 2 + sum(
        (value * item_error / total ** 2) ** 2
        for index, (item, item_error) in enumerate(components)
        if index != component_index
    )
    if variance < 0 or not math.isfinite(variance):
        raise ValueError(f"Invalid composition variance: {variance}")
    return value / total, math.sqrt(variance)


def normalise_shape(values, errors):
    """Unit-normalise one histogram with the shared-total covariance.

    The total contains every bin, so ``Cov(Y_i, sum(Y)) = Var(Y_i)`` for
    independent input bins.  This is the weighted-bin analogue of the usual
    multinomial normalisation covariance and avoids treating a bin and the
    total containing it as independent measurements.
    """
    values = [float(value) for value in values]
    errors = [abs(float(error)) for error in errors]
    if len(values) != len(errors):
        raise ValueError(
            f"Histogram contents/errors have different lengths: {len(values)} != {len(errors)}"
        )
    if not all(math.isfinite(error) for error in errors):
        raise ValueError(f"Non-finite histogram errors: {errors}")
    integral = sum(values)
    if not math.isfinite(integral) or integral <= 0:
        raise ValueError(f"Cannot unit-normalise histogram with integral {integral}")
    variances = [error * error for error in errors]
    total_variance = sum(variances)
    result = []
    result_errors = []
    for value, error, variance in zip(values, errors, variances):
        result.append(value / integral)
        covariance = variance
        propagated = (
            variance / integral**2
            + value**2 * total_variance / integral**4
            - 2.0 * value * covariance / integral**3
        )
        if propagated < -1.0e-12 * max(1.0, variance / integral**2):
            raise ValueError(
                "Negative unit-area variance after shared-total covariance: "
                f"value={value}, variance={variance}, total={integral}"
            )
        result_errors.append(math.sqrt(max(0.0, propagated)))
    return result, result_errors


def rebin_histogram(edges, values, errors, target_edges, *, label="histogram"):
    """Combine complete source bins into exact physical target intervals.

    No interpolation or fractional-bin redistribution is allowed.  The
    returned contents and variances are sums of the source contents and
    ``Sumw2`` values, respectively.  ``target_edges`` must be an exact subset
    of the source axis edges.
    """
    edges = tuple(float(value) for value in edges)
    values = tuple(float(value) for value in values)
    errors = tuple(abs(float(value)) for value in errors)
    target_edges = tuple(float(value) for value in target_edges)
    if len(values) != len(edges) - 1 or len(errors) != len(values):
        raise ValueError(
            f"{label} has inconsistent axis/content lengths: "
            f"edges={len(edges)}, values={len(values)}, errors={len(errors)}"
        )
    if len(target_edges) < 2 or any(
        right <= left for left, right in zip(target_edges[:-1], target_edges[1:])
    ):
        raise ValueError(f"{label} has invalid target edges: {target_edges}")
    if any(
        not math.isfinite(item)
        for item in (*edges, *values, *errors, *target_edges)
    ):
        raise ValueError(f"{label} contains a non-finite axis/content value")
    if any(right <= left for left, right in zip(edges[:-1], edges[1:])):
        raise ValueError(f"{label} has non-increasing source edges: {edges}")

    def edge_index(value):
        matches = [
            index for index, edge in enumerate(edges)
            if math.isclose(edge, value, rel_tol=0.0, abs_tol=1.0e-9 * max(1.0, abs(value)))
        ]
        if len(matches) != 1:
            raise ValueError(
                f"{label} target edge {value:g} is not an exact source edge: {edges}"
            )
        return matches[0]

    indices = [edge_index(value) for value in target_edges]
    if any(right <= left for left, right in zip(indices[:-1], indices[1:])):
        raise ValueError(f"{label} target edges are not ordered source boundaries")

    rebinned_values = []
    rebinned_errors = []
    for first, last in zip(indices[:-1], indices[1:]):
        rebinned_values.append(sum(values[first:last]))
        rebinned_errors.append(math.sqrt(sum(error**2 for error in errors[first:last])))

    if not math.isclose(
        sum(rebinned_values), sum(values), rel_tol=0.0,
        abs_tol=1.0e-9 * max(1.0, sum(abs(value) for value in values)),
    ):
        raise RuntimeError(f"{label} Sumw is not conserved by exact rebinning")
    source_sumw2 = sum(error**2 for error in errors)
    rebinned_sumw2 = sum(error**2 for error in rebinned_errors)
    if not math.isclose(
        rebinned_sumw2, source_sumw2, rel_tol=0.0,
        abs_tol=1.0e-9 * max(1.0, source_sumw2),
    ):
        raise RuntimeError(f"{label} Sumw2 is not conserved by exact rebinning")
    return target_edges, tuple(rebinned_values), tuple(rebinned_errors)


def _root_module():
    try:
        import ROOT
    except ImportError as exc:  # pragma: no cover - depends on experiment environment
        raise RuntimeError("PyROOT is required for generator comparisons") from exc
    return ROOT


class RootSource:
    def __init__(self, label: str, path: Path):
        self.label = label
        self.path = path
        self.file = None

    def __enter__(self):
        root = _root_module()
        self.file = root.TFile.Open(str(self.path), "READ")
        if not self.file or self.file.IsZombie():
            raise RuntimeError(f"Cannot open generator source {self.path}")
        return self

    def __exit__(self, *_exc):
        if self.file:
            self.file.Close()

    def histogram(self, path: str):
        hist = self.file.Get(str(path))
        if not hist:
            raise RuntimeError(f"Missing histogram: file={self.path}, path={path}")
        if not hist.InheritsFrom("TH1"):
            raise RuntimeError(
                f"Expected TH1 histogram: file={self.path}, path={path}, "
                f"class={hist.ClassName()}"
            )
        return hist


def histogram_arrays(hist):
    """Read regular bins and exact axis edges from a ROOT TH1."""
    bins = int(hist.GetNbinsX())
    values = [float(hist.GetBinContent(index)) for index in range(1, bins + 1)]
    errors = [float(hist.GetBinError(index)) for index in range(1, bins + 1)]
    edges = [float(hist.GetXaxis().GetBinLowEdge(1))]
    edges.extend(float(hist.GetXaxis().GetBinUpEdge(index)) for index in range(1, bins + 1))
    if not all(math.isfinite(value) for value in (*values, *errors, *edges)):
        raise RuntimeError(f"Histogram {hist.GetName()} contains non-finite values")
    return edges, values, errors


def _sum_histograms(source: RootSource, paths: Iterable[str]):
    reference_edges = None
    values = None
    variances = None
    for path in paths:
        edges, contents, errors = histogram_arrays(source.histogram(path))
        if reference_edges is None:
            reference_edges = edges
            values = [0.0] * len(contents)
            variances = [0.0] * len(contents)
        if edges != reference_edges or len(contents) != len(values):
            raise RuntimeError(f"Incompatible histogram axes in {source.path}: {path}")
        for index, (value, error) in enumerate(zip(contents, errors)):
            values[index] += value
            variances[index] += error * error
    if reference_edges is None:
        raise ValueError("At least one histogram path is required")
    return reference_edges, values, [math.sqrt(value) for value in variances]


def _format_path(template: str, **values) -> str:
    try:
        return str(template).format(**values)
    except KeyError as exc:
        raise ValueError(
            f"Histogram template {template!r} requires placeholder {exc.args[0]!r}"
        ) from exc


def _base_output(path: Path) -> Path:
    path = Path(path).expanduser()
    return path.with_suffix("") if path.suffix else path


def _write_csv(path: Path, rows: list[dict]):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise RuntimeError(f"No diagnostic rows to write: {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _plot_series(path: Path, title: str, xlabel: str, ylabel: str, series, edges=None):
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - plotting environment dependent
        raise RuntimeError("matplotlib is required for diagnostic plots") from exc
    path.parent.mkdir(parents=True, exist_ok=True)
    figure, axis = plt.subplots(figsize=(8.0, 5.0))
    for label, values, errors in series:
        if edges is None:
            x = list(range(len(values)))
            axis.errorbar(x, values, yerr=errors, marker="o", label=label)
        else:
            x = [(low + high) / 2.0 for low, high in zip(edges, edges[1:])]
            axis.errorbar(x, values, yerr=errors, marker="o", label=label)
    axis.set_title(title)
    axis.set_xlabel(xlabel)
    axis.set_ylabel(ylabel)
    axis.grid(True, alpha=0.25)
    axis.legend()
    figure.tight_layout()
    figure.savefig(path.with_suffix(".png"), dpi=160)
    figure.savefig(path.with_suffix(".pdf"))
    plt.close(figure)


def _plot_comparison(
    path: Path,
    title: str,
    xlabel: str,
    ylabel: str,
    series,
    ratios,
    edges=None,
    x_tick_labels=None,
    vertical_lines=(),
):
    """Plot physical-bin overlays with an explicit comparison/reference ratio."""
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - plotting environment dependent
        raise RuntimeError("matplotlib is required for diagnostic plots") from exc
    path.parent.mkdir(parents=True, exist_ok=True)
    figure, (upper, lower) = plt.subplots(
        2,
        1,
        figsize=(8.0, 7.0),
        sharex=True,
        gridspec_kw={"height_ratios": (3.0, 1.2)},
    )

    def x_values(values):
        if edges is None:
            return list(range(len(values)))
        return [(low + high) / 2.0 for low, high in zip(edges, edges[1:])]

    for label, values, errors in series:
        is_data = str(label).lower().startswith("data")
        if edges is not None and not is_data:
            upper.stairs(values, edges, label=label, linewidth=1.5)
        else:
            upper.errorbar(
                x_values(values), values, yerr=errors, marker="o", ms=3.0,
                linewidth=1.0, label=label,
            )
    for label, values, errors in ratios:
        lower.errorbar(
            x_values(values), values, yerr=errors, marker="o", ms=3.0,
            linewidth=1.0, label=label,
        )

    for value, line_label in vertical_lines:
        upper.axvline(value, color="black", linestyle="--", linewidth=1.0,
                      label=line_label)
        lower.axvline(value, color="black", linestyle="--", linewidth=0.9)

    upper.set_title(title)
    upper.set_ylabel(ylabel)
    upper.grid(True, alpha=0.25)
    upper.legend()
    lower.axhline(1.0, color="black", linewidth=1.0)
    lower.set_xlabel(xlabel)
    lower.set_ylabel("comparison / reference")
    if x_tick_labels is not None:
        lower.set_xticks(x_values(x_tick_labels))
        lower.set_xticklabels(x_tick_labels, rotation=45, ha="right")
    elif edges is not None:
        lower.set_xlim(edges[0], edges[-1])
    lower.grid(True, alpha=0.25)
    if ratios:
        lower.legend()
    figure.tight_layout()
    figure.savefig(path.with_suffix(".png"), dpi=160)
    figure.savefig(path.with_suffix(".pdf"))
    plt.close(figure)


def run_histogram_comparison(sources, histogram_path: str, output: Path, *, unit_area=False):
    rows = []
    series = []
    source_values = []
    edges = None
    with_sources = [RootSource(label, path) for label, path in sources]
    for source in with_sources:
        with source:
            current_edges, values, errors = _sum_histograms(source, [histogram_path])
        if edges is None:
            edges = current_edges
        elif edges != current_edges:
            raise RuntimeError(f"Incompatible comparison axes for {histogram_path}")
        if unit_area:
            values, errors = normalise_shape(values, errors)
        series.append((source.label, values, errors))
        source_values.append((source.label, values, errors))

    reference_label, reference_values, reference_errors = source_values[0]
    ratios = []
    for label, values, errors in source_values[1:]:
        ratio_values = []
        ratio_errors = []
        for value, error, reference, reference_error in zip(
            values, errors, reference_values, reference_errors
        ):
            ratio, ratio_error = _comparison_ratio(
                value, error, reference, reference_error
            )
            ratio_values.append(ratio)
            ratio_errors.append(ratio_error)
        ratios.append((label, ratio_values, ratio_errors))
    for label, values, errors in source_values:
        for index, (value, error) in enumerate(zip(values, errors)):
            row = {
                "source": label,
                "reference_source": reference_label,
                "bin": index + 1,
                "value": value,
                "error": error,
                "reference_value": reference_values[index],
                "reference_error": reference_errors[index],
                "histogram": histogram_path,
                "normalisation": "unit_area" if unit_area else "absolute",
                "source_edge_low": edges[index],
                "source_edge_high": edges[index + 1],
            }
            if label == reference_label:
                row.update({"ratio": 1.0, "ratio_error": 0.0})
            else:
                ratio, ratio_error = _comparison_ratio(
                    value,
                    error,
                    reference_values[index],
                    reference_errors[index],
                )
                row.update({"ratio": ratio, "ratio_error": ratio_error})
            rows.append({
                **row,
            })
    base = _base_output(output)
    _write_csv(base.with_suffix(".csv"), rows)
    _plot_comparison(
        base,
        "Generator comparison",
        "Histogram bin",
        "Unit-area content" if unit_area else "Sumw",
        series,
        ratios,
        edges=edges,
    )
    return rows


def run_pcbt_efficiency(
    sources, template: str, output: Path, flavour: str, pt_bin=(20, 40),
    *, topology="", probe=""
):
    rows = []
    series = []
    low, high = (int(pt_bin[0]), int(pt_bin[1]))
    for label, path in sources:
        points = []
        with RootSource(label, path) as source:
            for interval, wp in PCBT_INTERVALS:
                paths = [
                    _format_path(
                        template, label=label, topology=topology, probe=probe, flavour=flavour,
                        wp=interval_wp, interval=interval_name,
                        low=low, high=high,
                    )
                    for interval_name, interval_wp in PCBT_INTERVALS
                ]
                edges, contents, errors = _sum_histograms(source, paths)
                selected_edges, selected, selected_errors = _sum_histograms(
                    source, [
                        _format_path(
                            template, label=label, topology=topology, probe=probe, flavour=flavour,
                            wp=wp, interval=interval, low=low, high=high,
                        )
                    ]
                )
                if edges != selected_edges:
                    raise RuntimeError(f"PCBT efficiency axes differ for {label}/{interval}")
                pass_sumw = sum(selected)
                pass_sumw2 = sum(error * error for error in selected_errors)
                total_sumw = sum(contents)
                total_sumw2 = sum(error * error for error in errors)
                fail_sumw = total_sumw - pass_sumw
                fail_sumw2 = total_sumw2 - pass_sumw2
                if fail_sumw2 < -1e-8:
                    raise RuntimeError(
                        f"PCBT Sumw2 closure failed for {label}/{flavour}/{interval}: "
                        f"total={total_sumw2}, pass={pass_sumw2}"
                    )
                efficiency, uncertainty = weighted_efficiency(
                    pass_sumw, fail_sumw, pass_sumw2, max(0.0, fail_sumw2)
                )
                points.append((efficiency, uncertainty))
        total_efficiency = sum(point[0] for point in points)
        if not math.isclose(total_efficiency, 1.0, rel_tol=0.0, abs_tol=1.0e-10):
            raise RuntimeError(
                f"PCBT efficiency closure failed for {label}/{flavour}: "
                f"sum={total_efficiency}"
            )
        series.append((label, [point[0] for point in points], [point[1] for point in points]))

    reference_label, reference_values, reference_errors = series[0]
    ratios = []
    for label, values, errors in series[1:]:
        ratio_values = []
        ratio_errors = []
        for value, error, reference, reference_error in zip(
            values, errors, reference_values, reference_errors
        ):
            ratio, ratio_error = _comparison_ratio(
                value, error, reference, reference_error
            )
            ratio_values.append(ratio)
            ratio_errors.append(ratio_error)
        ratios.append((label, ratio_values, ratio_errors))

    # Keep the full yield provenance in the CSV while adding the derived
    # comparison to the same row, so a plot can always be reproduced from it.
    for label, path in sources:
        with RootSource(label, path) as source:
            for interval, wp in PCBT_INTERVALS:
                paths = [
                    _format_path(
                        template, label=label, topology=topology, probe=probe, flavour=flavour,
                        wp=interval_wp, interval=interval_name,
                        low=low, high=high,
                    )
                    for interval_name, interval_wp in PCBT_INTERVALS
                ]
                _, contents, errors = _sum_histograms(source, paths)
                _, selected, selected_errors = _sum_histograms(
                    source,
                    [_format_path(
                        template, label=label, topology=topology, probe=probe, flavour=flavour,
                        wp=wp, interval=interval, low=low, high=high,
                    )],
                )
                pass_sumw = sum(selected)
                pass_sumw2 = sum(error * error for error in selected_errors)
                total_sumw = sum(contents)
                total_sumw2 = sum(error * error for error in errors)
                fail_sumw = total_sumw - pass_sumw
                fail_sumw2 = max(0.0, total_sumw2 - pass_sumw2)
                efficiency, uncertainty = weighted_efficiency(
                    pass_sumw, fail_sumw, pass_sumw2, fail_sumw2
                )
                index = next(index for index, item in enumerate(PCBT_INTERVALS) if item == (interval, wp))
                row = {
                    "source": label,
                    "reference_source": reference_label,
                    "flavour": flavour,
                    "interval": interval,
                    "wp": wp,
                    "efficiency": efficiency,
                    "error": uncertainty,
                    "pass_sumw": pass_sumw,
                    "fail_sumw": fail_sumw,
                    "pass_sumw2": pass_sumw2,
                    "fail_sumw2": fail_sumw2,
                    "reference_efficiency": reference_values[index],
                    "reference_error": reference_errors[index],
                }
                if label == reference_label:
                    row.update({"ratio": 1.0, "ratio_error": 0.0})
                else:
                    ratio, ratio_error = _comparison_ratio(
                        efficiency,
                        uncertainty,
                        reference_values[index],
                        reference_errors[index],
                    )
                    row.update({"ratio": ratio, "ratio_error": ratio_error})
                rows.append(row)
    base = _base_output(output)
    _write_csv(base.with_suffix(".csv"), rows)
    _plot_comparison(
        base,
        f"PCBT efficiency: {flavour}",
        "PCBT interval",
        "Efficiency",
        series,
        ratios,
        x_tick_labels=[interval for interval, _wp in PCBT_INTERVALS],
    )
    return rows


def run_w_composition(
    sources, template: str, output: Path, w1_wp: str, w2_wp: str, *, topology="", probe=""
):
    rows = []
    series = []
    source_values = []
    for label, path in sources:
        values = []
        errors = []
        with RootSource(label, path) as source:
            for (low1, high1), (low2, high2) in W_PROBE_PT_CELLS:
                raw = []
                for pair in W_PROBE_PAIRS:
                    hist_path = _format_path(
                        template, label=label, topology=topology, probe=probe, pair=pair,
                        w1_wp=w1_wp, w2_wp=w2_wp,
                        low1=low1, high1=high1, low2=low2, high2=high2,
                        pt1=f"{low1}_{high1}", pt2=f"{low2}_{high2}",
                    )
                    _, contents, hist_errors = _sum_histograms(source, [hist_path])
                    raw.append((pair, sum(contents), math.sqrt(sum(error * error for error in hist_errors))))
                total = sum(item[1] for item in raw)
                if total <= 0:
                    raise RuntimeError(
                        f"Non-positive W pair composition denominator for {label}, "
                        f"pT=[{low1},{high1})x[{low2},{high2})"
                    )
                cell_fractions = []
                cell_errors = []
                for index, (pair, value, error) in enumerate(raw):
                    fraction, fraction_error = fraction_with_uncertainty(
                        value, error,
                        [(item[1], item[2]) for item in raw],
                        component_index=index,
                    )
                    cell_fractions.append(fraction)
                    cell_errors.append(fraction_error)
                    rows.append({
                        "source": label, "pair": pair,
                        "reference_source": sources[0][0],
                        "w1_wp": w1_wp, "w2_wp": w2_wp,
                        "w1_low": low1, "w1_high": high1,
                        "w2_low": low2, "w2_high": high2,
                        "yield": value, "yield_error": error,
                        "fraction": fraction, "fraction_error": fraction_error,
                    })
                if not math.isclose(sum(cell_fractions), 1.0, rel_tol=0.0, abs_tol=1.0e-10):
                    raise RuntimeError(
                        f"W pair composition closure failed for {label}, "
                        f"pT=[{low1},{high1})x[{low2},{high2})"
                    )
                values.extend(cell_fractions)
                errors.extend(cell_errors)
        series.append((label, values, errors))
        source_values.append((label, values, errors))

    reference_label, reference_values, reference_errors = source_values[0]
    ratios = []
    for label, values, errors in source_values[1:]:
        ratio_values = []
        ratio_errors = []
        for value, error, reference, reference_error in zip(
            values, errors, reference_values, reference_errors
        ):
            ratio, ratio_error = _comparison_ratio(
                value, error, reference, reference_error
            )
            ratio_values.append(ratio)
            ratio_errors.append(ratio_error)
        ratios.append((label, ratio_values, ratio_errors))
    for row in rows:
        index = (
            W_PROBE_PAIRS.index(row["pair"])
            + len(W_PROBE_PAIRS) * W_PROBE_PT_CELLS.index(
                ((row["w1_low"], row["w1_high"]), (row["w2_low"], row["w2_high"]))
            )
        )
        row["reference_fraction"] = reference_values[index]
        row["reference_fraction_error"] = reference_errors[index]
        if row["source"] == reference_label:
            row.update({"ratio": 1.0, "ratio_error": 0.0})
        else:
            ratio_values, ratio_errors = ratio_by_source[row["source"]]
            row.update({
                "ratio": ratio_values[index],
                "ratio_error": ratio_errors[index],
            })
    base = _base_output(output)
    _write_csv(base.with_suffix(".csv"), rows)
    _plot_comparison(
        base,
        "Ordered W-probe composition",
        "Ordered pair/pT cell",
        "Fraction",
        series,
        ratios,
        x_tick_labels=[
            f"{low1}-{high1}/{low2}-{high2}"
            for (low1, high1), (low2, high2) in W_PROBE_PT_CELLS
        ],
    )
    return rows


def run_conditional_shapes(
    sources, template: str, conditions: list[str], output: Path, *, topology="", probe=""
):
    rows = []
    series = []
    source_values = []
    for label, path in sources:
        source_shapes = []
        with RootSource(label, path) as source:
            for condition in conditions:
                hist_path = _format_path(
                    template, label=label, topology=topology, probe=probe, condition=condition
                )
                edges, values, errors = _sum_histograms(source, [hist_path])
                values, errors = normalise_shape(values, errors)
                series.append((f"{label}:{condition}", values, errors))
                source_shapes.append((condition, hist_path, edges, values, errors))
        source_values.append((label, source_shapes))

    reference_label, reference_shapes = source_values[0]
    reference_by_condition = {
        condition: (hist_path, edges, values, errors)
        for condition, hist_path, edges, values, errors in reference_shapes
    }
    ratios = []
    for label, shapes in source_values[1:]:
        for condition, hist_path, edges, values, errors in shapes:
            _reference_hist_path, reference_edges, reference_values, reference_errors = (
                reference_by_condition[condition]
            )
            if edges != reference_edges:
                raise RuntimeError(f"Conditional-shape axes differ for {label}/{condition}")
            ratio_values = []
            ratio_errors = []
            for value, error, reference, reference_error in zip(
                values, errors, reference_values, reference_errors
            ):
                ratio, ratio_error = _comparison_ratio(
                    value, error, reference, reference_error
                )
                ratio_values.append(ratio)
                ratio_errors.append(ratio_error)
            ratios.append((f"{label}:{condition}", ratio_values, ratio_errors))

    ratio_by_source_condition = {label: (values, errors) for label, values, errors in ratios}
    for label, shapes in source_values:
        for condition, hist_path, _edges, values, errors in shapes:
            reference_item = reference_by_condition[condition]
            _reference_hist_path, reference_edges, reference_values, reference_errors = reference_item
            for index, (value, error) in enumerate(zip(values, errors)):
                row = {
                    "source": label,
                    "reference_source": reference_label,
                    "condition": condition,
                    "bin": index + 1,
                    "value": value,
                    "error": error,
                    "reference_value": reference_values[index],
                    "reference_error": reference_errors[index],
                    "histogram": hist_path,
                }
                if label == reference_label:
                    row.update({"ratio": 1.0, "ratio_error": 0.0})
                else:
                    ratio_values, ratio_errors = ratio_by_source_condition[f"{label}:{condition}"]
                    row.update({
                        "ratio": ratio_values[index],
                        "ratio_error": ratio_errors[index],
                    })
                rows.append(row)
    base = _base_output(output)
    _write_csv(base.with_suffix(".csv"), rows)
    _plot_comparison(
        base,
        "Conditional unit-area shapes",
        "Histogram bin",
        "Unit-area content",
        series,
        ratios,
    )
    return rows


def run_prefit_data(
    sources,
    data_source,
    backgrounds,
    histogram_path: str,
    output: Path,
    *,
    normalisation="absolute",
):
    rows = []
    series = []
    predictions = []
    with RootSource(data_source[0], data_source[1]) as data:
        edges, data_values, data_errors = _sum_histograms(data, [histogram_path])
    background_values = [0.0] * len(data_values)
    background_variances = [0.0] * len(data_values)
    for label, path in backgrounds:
        with RootSource(label, path) as source:
            current_edges, values, errors = _sum_histograms(source, [histogram_path])
        if current_edges != edges:
            raise RuntimeError(f"Background axis differs for {label}/{histogram_path}")
        for index, (value, error) in enumerate(zip(values, errors)):
            background_values[index] += value
            background_variances[index] += error * error
    if normalisation == "unit_area":
        data_values, data_errors = normalise_shape(data_values, data_errors)

    for label, path in sources:
        with RootSource(label, path) as source:
            current_edges, signal_values, signal_errors = _sum_histograms(source, [histogram_path])
        if current_edges != edges:
            raise RuntimeError(f"Hypothesis axis differs for {label}/{histogram_path}")
        prediction = [signal + background for signal, background in zip(signal_values, background_values)]
        prediction_errors = [
            math.sqrt(signal_error ** 2 + background_error ** 2)
            for signal_error, background_error in zip(
                signal_errors, (math.sqrt(value) for value in background_variances)
            )
        ]
        if normalisation == "unit_area":
            prediction, prediction_errors = normalise_shape(prediction, prediction_errors)
        predictions.append((label, prediction, prediction_errors))

    series.append((f"data:{data_source[0]}", data_values, data_errors))
    ratios = []
    for label, prediction, prediction_errors in predictions:
        ratio_values = []
        ratio_errors = []
        for data_value, data_error, prediction_value, prediction_error in zip(
            data_values, data_errors, prediction, prediction_errors
        ):
            ratio, ratio_error = _comparison_ratio(
                data_value,
                data_error,
                prediction_value,
                prediction_error,
            )
            ratio_values.append(ratio)
            ratio_errors.append(ratio_error)
        series.append((f"prediction:{label}", prediction, prediction_errors))
        ratios.append((f"data / {label}", ratio_values, ratio_errors))
        for index, (data_value, prediction_value) in enumerate(zip(data_values, prediction)):
            rows.append({
                "hypothesis": label, "data_source": data_source[0],
                "bin": index + 1,
                "data": data_value, "prediction": prediction_value,
                "background": background_values[index],
                "residual": data_value - prediction_value,
                "data_over_prediction": ratio_values[index],
                "data_over_prediction_error": ratio_errors[index],
                "source_edge_low": edges[index],
                "source_edge_high": edges[index + 1],
                "normalisation": normalisation,
            })
    base = _base_output(output)
    _write_csv(base.with_suffix(".csv"), rows)
    _plot_comparison(
        base,
        "Pre-fit data and common-background predictions",
        "Histogram bin",
        "Unit-area content" if normalisation == "unit_area" else "Sumw",
        series,
        ratios,
        edges=edges,
    )
    return rows


def _read_csv_rows(path: Path) -> list[dict[str, str]]:
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Diagnostic CSV does not exist: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Diagnostic CSV is empty: {path}")
    return rows


def _csv_float(row: dict[str, str], key: str, path: Path) -> float:
    try:
        value = float(row[key])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"CSV {path} has an invalid {key!r}: {row}") from exc
    if not math.isfinite(value):
        raise ValueError(f"CSV {path} has a non-finite {key!r}: {value}")
    return value


def _csv_flavour(row: dict[str, str], path: Path) -> str:
    value = str(row.get("flavour_token", row.get("flavour", ""))).strip().lower()
    aliases = {"light": "l", "charm": "c", "bottom": "b"}
    value = aliases.get(value, value)
    if value not in {"b", "c", "l"}:
        raise ValueError(f"CSV {path} has an unsupported flavour {value!r}: {row}")
    return value


def _csv_wp(row: dict[str, str], path: Path) -> str:
    value = row.get("pcbt_wp", row.get("WP", ""))
    if not str(value).strip() and row.get("pcbt_interval"):
        value = str(row["pcbt_interval"]).split("-", 1)[0]
    value = str(value).strip().removeprefix("WP")
    if not value.isdigit():
        raise ValueError(f"CSV {path} has an invalid PCBT WP {value!r}: {row}")
    return value


def _transfer_series_label(row: dict[str, str], source_label: str) -> str:
    process = str(row.get("process", "")).strip()
    probe = str(row.get("probe", "")).strip()
    tagger = str(row.get("physical_tagger", "")).strip()
    if process == "zll":
        topology = "Zll"
    elif process == "ttbar":
        topology = f"ttbar {probe}" if probe else "ttbar"
    else:
        topology = process or "transfer"
    if tagger:
        topology = f"{topology} {tagger}"
    return f"{topology} ({source_label})"


def run_fit_reference(fit_csv: Path, transfer_csvs, output: Path):
    """Compare fitted shared SFs with explicit topology-specific transfers.

    The input tables are deliberately external to Fit.  A transfer table is
    expected to contain the alternative/nominal truth value in ``truth_sf``
    and may contain the provenance fields emitted by the historical truth
    table (``process``, ``probe`` and generator sample labels).
    """
    fit_rows = _read_csv_rows(fit_csv)
    fit_lookup = {}
    for row in fit_rows:
        flavour = _csv_flavour(row, fit_csv)
        wp = _csv_wp(row, fit_csv)
        low = int(_csv_float(row, "pT_low", fit_csv))
        high = int(_csv_float(row, "pT_high", fit_csv))
        key = (flavour, wp, low, high)
        if key in fit_lookup:
            raise ValueError(f"Duplicate fitted SF point in {fit_csv}: {key}")
        fit_value_key = "SF_fit" if "SF_fit" in row else "sf"
        fit_error_key = "SF_fit_error" if "SF_fit_error" in row else "sf_error"
        fit_lookup[key] = {
            "value": _csv_float(row, fit_value_key, fit_csv),
            "error": abs(_csv_float(row, fit_error_key, fit_csv)),
            "row": row,
        }

    transfer_points = {}
    for source_label, source_path in transfer_csvs:
        for row in _read_csv_rows(source_path):
            flavour = _csv_flavour(row, source_path)
            wp = _csv_wp(row, source_path)
            low = int(_csv_float(row, "pt_low", source_path))
            high = int(_csv_float(row, "pt_high", source_path))
            key = (flavour, wp, low, high)
            value = _csv_float(row, "truth_sf", source_path)
            error = abs(_csv_float(row, "truth_sf_error", source_path))
            label = _transfer_series_label(row, source_label)
            series_key = (label, key)
            if series_key in transfer_points:
                raise ValueError(
                    f"Duplicate topology transfer point in {source_path}: {label}/{key}"
                )
            transfer_points[series_key] = {
                "label": label,
                "value": value,
                "error": error,
                "row": row,
                "source": source_path,
            }

    keys = sorted(
        {key for _label, key in transfer_points if key in fit_lookup},
        key=lambda item: (item[0], int(item[1]), item[2], item[3]),
    )
    if not keys:
        raise RuntimeError(
            "No fitted SF and topology-transfer points share flavour/WP/pT coordinates"
        )

    rows = []
    labels = sorted({label for label, _key in transfer_points})
    for key in keys:
        fit = fit_lookup[key]
        flavour, wp, low, high = key
        for label in labels:
            point = transfer_points.get((label, key))
            if point is None:
                continue
            ratio, ratio_error = _comparison_ratio(
                point["value"], point["error"], fit["value"], fit["error"]
            )
            source_row = point["row"]
            rows.append({
                "flavour": flavour,
                "pcbt_wp": wp,
                "pt_low": low,
                "pt_high": high,
                "transfer_label": label,
                "fit_value": fit["value"],
                "fit_error": fit["error"],
                "transfer_value": point["value"],
                "transfer_error": point["error"],
                "transfer_over_fit": ratio,
                "transfer_over_fit_error": ratio_error,
                "fit_csv": str(Path(fit_csv).resolve()),
                "transfer_csv": str(point["source"].resolve()),
                "nominal_sample": source_row.get("nominal_sample", ""),
                "alternative_sample": source_row.get("alternative_sample", ""),
            })

    base = _base_output(output)
    _write_csv(base.with_suffix(".csv"), rows)
    for flavour in ("l", "c", "b"):
        flavour_keys = [key for key in keys if key[0] == flavour]
        if not flavour_keys:
            continue
        series = [(
            "combined fit",
            [fit_lookup[key]["value"] for key in flavour_keys],
            [fit_lookup[key]["error"] for key in flavour_keys],
        )]
        ratios = []
        for label in labels:
            points = [transfer_points.get((label, key)) for key in flavour_keys]
            if not any(point is not None for point in points):
                continue
            values = [point["value"] if point is not None else math.nan for point in points]
            errors = [point["error"] if point is not None else math.nan for point in points]
            ratio_values = []
            ratio_errors = []
            for key, point in zip(flavour_keys, points):
                if point is None:
                    ratio_values.append(math.nan)
                    ratio_errors.append(math.nan)
                    continue
                ratio, ratio_error = _comparison_ratio(
                    point["value"], point["error"],
                    fit_lookup[key]["value"], fit_lookup[key]["error"],
                )
                ratio_values.append(ratio)
                ratio_errors.append(ratio_error)
            series.append((label, values, errors))
            ratios.append((label, ratio_values, ratio_errors))
        plot_path = base.parent / f"{base.name}_{flavour}"
        _plot_comparison(
            plot_path,
            f"Fitted SF versus topology transfers ({flavour})",
            "PCBT WP / common pT [GeV]",
            "SF / transfer",
            series,
            ratios,
            x_tick_labels=[f"{key[1]}\n{key[2]}-{key[3]}" for key in flavour_keys],
        )
    return rows


def _parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode",
        choices=(
            "yield", "shape", "unit-area", "pcbt-efficiency", "w-composition",
            "conditional-shape", "data", "fit-reference",
        ),
    )
    parser.add_argument("--reference", help="Reference source LABEL=ROOT_FILE")
    parser.add_argument("--compare", action="append", default=[], help="Comparison source LABEL=ROOT_FILE")
    parser.add_argument("--output", required=True, type=Path, help="Output basename")
    parser.add_argument("--hist", help="Explicit histogram path for yield/shape/data modes")
    parser.add_argument("--hist-template", help="Explicit format string for interval/pair/conditional modes")
    parser.add_argument("--topology", default="", help="Physical topology label for template/CSV provenance")
    parser.add_argument("--probe", default="", help="Physical probe label for template/CSV provenance")
    parser.add_argument("--flavour", default="b")
    parser.add_argument("--pt-low", type=int, default=20)
    parser.add_argument("--pt-high", type=int, default=40)
    parser.add_argument("--w1-wp", default="90")
    parser.add_argument("--w2-wp", default="90")
    parser.add_argument("--condition", action="append", dest="conditions")
    parser.add_argument("--data-source", help="Data source LABEL=ROOT_FILE for mode=data")
    parser.add_argument("--background", action="append", default=[], help="Common background LABEL=ROOT_FILE")
    parser.add_argument("--fit-csv", type=Path, help="Fitted-SF CSV for mode=fit-reference")
    parser.add_argument(
        "--transfer-csv", action="append", default=[], metavar="LABEL=CSV_FILE",
        help="Topology truth-transfer CSV for mode=fit-reference",
    )
    parser.add_argument(
        "--normalisation",
        choices=("absolute", "unit_area", "unit-area"),
        default="absolute",
        help="Normalisation for histogram and data-comparison modes",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = _parse_args(argv)
    if args.mode == "fit-reference":
        if not args.fit_csv:
            raise ValueError("--fit-csv is required for mode=fit-reference")
        if not args.transfer_csv:
            raise ValueError("--transfer-csv is required for mode=fit-reference")
        transfer_csvs = [parse_source_spec(item) for item in args.transfer_csv]
        return run_fit_reference(args.fit_csv, transfer_csvs, args.output)

    if not args.reference or not args.compare:
        raise ValueError("--reference and at least one --compare are required")
    sources = [parse_source_spec(args.reference)] + [parse_source_spec(item) for item in args.compare]
    if len({label for label, _ in sources}) != len(sources):
        raise ValueError("Reference and comparison source labels must be unique")
    if args.mode in {"yield", "shape", "unit-area", "data"}:
        if not args.hist:
            raise ValueError(f"--hist is required for mode={args.mode}")
        if args.mode == "data":
            if not args.data_source:
                raise ValueError("--data-source is required for mode=data")
            data_source = parse_source_spec(args.data_source)
            backgrounds = [parse_source_spec(item) for item in args.background]
            return run_prefit_data(
                sources,
                data_source,
                backgrounds,
                args.hist,
                args.output,
                normalisation=(
                    "unit_area" if args.normalisation == "unit-area" else args.normalisation
                ),
            )
        return run_histogram_comparison(
            sources, args.hist, args.output,
            unit_area=args.mode in {"shape", "unit-area"},
        )
    if not args.hist_template:
        raise ValueError(f"--hist-template is required for mode={args.mode}")
    if args.mode == "pcbt-efficiency":
        return run_pcbt_efficiency(
            sources, args.hist_template, args.output, args.flavour,
            pt_bin=(args.pt_low, args.pt_high),
            topology=args.topology, probe=args.probe,
        )
    if args.mode == "w-composition":
        return run_w_composition(
            sources, args.hist_template, args.output, args.w1_wp, args.w2_wp,
            topology=args.topology, probe=args.probe,
        )
    conditions = args.conditions or []
    if not conditions:
        raise ValueError("--condition is required at least once for mode=conditional-shape")
    return run_conditional_shapes(
        sources, args.hist_template, conditions, args.output,
        topology=args.topology, probe=args.probe,
    )


if __name__ == "__main__":
    main()
