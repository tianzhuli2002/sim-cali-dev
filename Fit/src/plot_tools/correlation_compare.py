#!/usr/bin/env python3
"""Compare two resolved-fit correlation matrices by physical parameter name.

The comparison is deliberately small and explicit: common parameter pairs are
written to a CSV and the largest absolute changes are shown in one bar plot.
Only recognised SF and physical composition/rate-NF names are compared;
statistical/systematic nuisance names are not a physics comparison. Parameters
are matched by their names, never by matrix position. Unmatched parameters are
reported separately so a changed model cannot look like a correlation change
through accidental positional alignment.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from config_tools.fit_paths import resolve_trex_output_dir
from plot_tools.correlation import (
    compact_label,
    load_correlation_matrix,
    parse_parameter,
    parameter_sort_key,
)
from plot_tools.sf_points import settings_args


def _csv_tokens(value: str) -> list[str]:
    return [item.strip() for item in str(value).split(",") if item.strip()]


def _slug(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "-", str(value)).strip("-").lower() or "fit"


def _formats(raw: str | None, first_args) -> tuple[str, ...]:
    values = _csv_tokens(raw or ",".join(first_args.plotting.formats))
    values = tuple(item.lower().lstrip(".") for item in values)
    if not values or any(item not in {"pdf", "png"} for item in values):
        raise ValueError("--formats must contain one or more of pdf,png")
    if len(set(values)) != len(values):
        raise ValueError("--formats must not contain duplicate values")
    return values


def _common_parameter_order(parameters_a, parameters_b):
    # Correlation matrices also contain hundreds of TREx/statistical nuisance
    # parameters.  They are intentionally not compared by this physics-facing
    # helper: positional or wholesale nuisance comparisons obscure the SF/NF
    # degeneracies this command is meant to expose.  Unknown names are still
    # reported through the unmatched tables below.
    common = {
        name for name in set(parameters_a) & set(parameters_b)
        if parse_parameter(name).kind in {"SF", "Norm_bLep", "Norm_W", "Norm_Zll"}
    }
    return sorted(common, key=parameter_sort_key)


def _physical_parameters(parameters):
    return {
        name for name in parameters
        if parse_parameter(name).kind in {"SF", "Norm_bLep", "Norm_W", "Norm_Zll"}
    }


def _validate_matrix(parameters, matrix, label):
    if len(parameters) != len(set(parameters)):
        raise ValueError(f"{label} correlation parameters are not unique")
    expected = list(parameters)
    if list(matrix.index) != expected or list(matrix.columns) != expected:
        raise ValueError(f"{label} correlation matrix labels do not match its parameter order")
    values = matrix.to_numpy(dtype=float)
    if values.shape != (len(expected), len(expected)):
        raise ValueError(f"{label} correlation matrix is not square: {values.shape}")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{label} correlation matrix contains non-finite values")
    if np.any(np.abs(values) > 1.0 + 1.0e-8):
        raise ValueError(f"{label} correlation matrix contains values outside [-1,1]")
    if not np.allclose(values, values.T, atol=1.0e-8, rtol=1.0e-8):
        raise ValueError(f"{label} correlation matrix is not symmetric")
    if not np.allclose(np.diag(values), 1.0, atol=1.0e-6, rtol=0.0):
        raise ValueError(f"{label} correlation matrix diagonal is not unity")


def compare_matrices(parameters_a, matrix_a, parameters_b, matrix_b):
    """Return exact-name physical delta rows and unmatched parameter names."""
    _validate_matrix(parameters_a, matrix_a, "first")
    _validate_matrix(parameters_b, matrix_b, "second")
    common = _common_parameter_order(parameters_a, parameters_b)
    rows = []
    for row_index, row_name in enumerate(common):
        for column_name in common[row_index:]:
            rho_a = float(matrix_a.loc[row_name, column_name])
            rho_b = float(matrix_b.loc[row_name, column_name])
            delta = rho_b - rho_a
            if not all(math.isfinite(value) for value in (rho_a, rho_b, delta)):
                raise ValueError(
                    f"Non-finite correlation comparison for {row_name},{column_name}"
                )
            rows.append(
                {
                    "parameter_a": row_name,
                    "parameter_b": column_name,
                    "rho_a": rho_a,
                    "rho_b": rho_b,
                    "delta_rho": delta,
                }
            )
    physical_a = _physical_parameters(parameters_a)
    physical_b = _physical_parameters(parameters_b)
    return rows, sorted(physical_a - physical_b, key=parameter_sort_key), sorted(
        physical_b - physical_a, key=parameter_sort_key
    )


def _save(fig, stem: Path, formats: tuple[str, ...]) -> None:
    stem.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(stem.with_suffix(f".{fmt}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def _write_csv(rows, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["parameter_a", "parameter_b", "rho_a", "rho_b", "delta_rho"]
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _write_unmatched(values, path: Path, label: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["fit", "parameter"])
        writer.writeheader()
        writer.writerows({"fit": label, "parameter": value} for value in values)


def plot_top_deltas(rows, output_dir: Path, formats: tuple[str, ...], labels: tuple[str, str], top: int) -> None:
    eligible = sorted(rows, key=lambda row: abs(float(row["delta_rho"])), reverse=True)
    selected = eligible[: max(0, int(top))]
    if not selected:
        return
    selected.reverse()
    ylabels = [
        f"{compact_label(row['parameter_a'])}  ×  {compact_label(row['parameter_b'])}"
        for row in selected
    ]
    fig, ax = plt.subplots(figsize=(11.0, max(4.5, 0.34 * len(selected) + 1.5)))
    values = [float(row["delta_rho"]) for row in selected]
    colours = ["tab:red" if value < 0 else "tab:blue" for value in values]
    ax.barh(range(len(selected)), values, color=colours, alpha=0.82)
    ax.axvline(0.0, color="0.2", linewidth=0.9)
    ax.set_yticks(range(len(selected)), ylabels)
    ax.set_xlabel(r"$\Delta\rho = \rho_{%s} - \rho_{%s}$" % (labels[1], labels[0]))
    ax.set_title("Largest correlation changes")
    ax.grid(True, axis="x", alpha=0.25)
    fig.tight_layout()
    _save(fig, output_dir / "correlation_delta_top", formats)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", required=True, help="Exactly two comma-separated settings files")
    parser.add_argument("--labels", help="Optional two comma-separated fit labels")
    parser.add_argument("--output-dir")
    parser.add_argument("--formats", default=None, help="Override [plotting].formats")
    parser.add_argument("--top", type=int, default=20, help="Number of largest changes to plot")
    return parser


def main(argv=None) -> int:
    namespace = build_parser().parse_args(argv)
    settings = _csv_tokens(namespace.settings)
    if len(settings) != 2:
        raise ValueError("--settings must contain exactly two settings files")
    labels = _csv_tokens(namespace.labels) if namespace.labels else [Path(item).stem for item in settings]
    if len(labels) != 2:
        raise ValueError("--labels must contain exactly two labels")
    args_a, args_b = (settings_args(item) for item in settings)
    directory_a = resolve_trex_output_dir(args_a, must_exist=True)
    directory_b = resolve_trex_output_dir(args_b, must_exist=True)
    formats = _formats(namespace.formats, args_a)
    output_dir = (
        Path(namespace.output_dir).expanduser().resolve()
        if namespace.output_dir
        else directory_a.parent / "correlation_comparisons" / f"{_slug(labels[0])}_vs_{_slug(labels[1])}"
    )
    parameters_a, matrix_a = load_correlation_matrix(directory_a)
    parameters_b, matrix_b = load_correlation_matrix(directory_b)
    rows, unmatched_a, unmatched_b = compare_matrices(
        parameters_a, matrix_a, parameters_b, matrix_b
    )
    if not rows:
        raise RuntimeError("The compared correlation matrices have no common parameters")
    tables = output_dir / "tables"
    _write_csv(rows, tables / "correlation_delta.csv")
    _write_unmatched(unmatched_a, tables / "correlation_unmatched_first.csv", labels[0])
    _write_unmatched(unmatched_b, tables / "correlation_unmatched_second.csv", labels[1])
    plot_top_deltas(rows, output_dir, formats, (labels[0], labels[1]), namespace.top)
    print(f"Compared {len(rows)} common correlation pairs")
    print(f"Unmatched parameters: {labels[0]}={len(unmatched_a)}, {labels[1]}={len(unmatched_b)}")
    print(f"Output directory: {output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
