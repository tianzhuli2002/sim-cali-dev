#!/usr/bin/env python3

from __future__ import annotations

import re
import csv
import argparse
from pathlib import Path
from typing import Sequence

import yaml

pd = None
np = None
plt = None


def _load_plotting():
    global pd, np, plt
    if plt is None:
        import pandas as pandas
        import numpy as numpy
        import matplotlib.pyplot as pyplot

        pd = pandas
        np = numpy
        plt = pyplot


# -----------------------------
# Parameter grouping
# -----------------------------

GROUPS = {
    "SFb": (
        "SFb_",
        "SF_b_",
        "SF_b",
    ),
    "SFc": (
        "SFc_",
        "SF_c_",
        "SF_c",
    ),
    "SFl": (
        "SFl_",
        "SF_l_",
        "SF_l",
    ),
    "Norm_bLep": (
        "Norm_bLep_",
    ),
    "Norm_W": (
        "Norm_W_",
    ),
    "Norm_Zll": (
        "Norm_Zll_",
        "Norm_Zll",
    ),
}

DEFAULT_PLOTS = {
    "corr_all_SF": {
        "groups": ["SFb", "SFc", "SFl"],
        "title": "SFb, SFc and SFl correlations",
        "filename": "corr_all_SF",
    },
    "corr_SFb_SFc_Norm_bLep": {
        "groups": ["SFb", "SFc", "Norm_bLep"],
        "title": "SFb, SFc and Norm_bLep correlations",
        "filename": "corr_SFb_SFc_Norm_bLep",
    },
    "corr_SFb_SFc_SFl_Norm_W": {
        "groups": ["SFb", "SFc", "SFl", "Norm_W"],
        "title": "SFb, SFc, SFl and Norm_W correlations",
        "filename": "corr_SFb_SFc_SFl_Norm_W",
    },
    "corr_SFl_Norm_Zll": {
        "groups": ["SFl", "Norm_Zll"],
        "title": "SFl and Norm_Zll correlations",
        "filename": "corr_SFl_Norm_Zll",
    },
    "corr_SF_Norm_Zll": {
        "groups": ["SFb", "SFc", "SFl", "Norm_Zll"],
        "title": "SFs and Norm_Zll correlations",
        "filename": "corr_SF_Norm_Zll",
    },
    "corr_all_fit_relevant": {
        "groups": ["SFb", "SFc", "SFl", "Norm_bLep", "Norm_W", "Norm_Zll"],
        "title": "SF and normalisation correlations",
        "filename": "corr_all_fit_relevant",
    },
}


# -----------------------------
# Loading / validation
# -----------------------------

def load_correlation_matrix(directory: str | Path, filename: str = "CorrelationMatrix.yaml"):
    filepath = Path(directory) / filename

    if not filepath.exists():
        raise FileNotFoundError(f"Could not find {filepath}")

    with filepath.open() as f:
        data = yaml.safe_load(f)

    # TREx/YAML can sometimes be emitted as a list of dicts.
    if isinstance(data, list):
        merged = {}
        for item in data:
            if isinstance(item, dict):
                merged.update(item)
        data = merged

    if not isinstance(data, dict):
        raise ValueError(f"Unexpected YAML structure in {filepath}: {type(data)}")

    if "parameters" not in data or "correlation_rows" not in data:
        raise KeyError(
            f"{filepath} must contain 'parameters' and 'correlation_rows'. "
            f"Available keys: {list(data.keys())}"
        )

    params = list(data["parameters"])
    rows = data["correlation_rows"]

    corr = pd.DataFrame(rows, index=params, columns=params, dtype=float)

    if corr.shape[0] != corr.shape[1]:
        raise ValueError(f"Correlation matrix is not square: {corr.shape}")

    if list(corr.index) != list(corr.columns):
        raise ValueError("Correlation matrix row/column parameter order mismatch")

    print("Loaded:", filepath)
    print("Matrix shape:", corr.shape)
    values = corr.values
    if not np.all(np.isfinite(values)):
        bad = np.argwhere(~np.isfinite(values))[0]
        raise ValueError(
            f"Correlation matrix contains a non-finite value at "
            f"({params[int(bad[0])]}, {params[int(bad[1])]})"
        )
    if np.any(np.abs(values) > 1.0 + 1.0e-8):
        bad = np.argwhere(np.abs(values) > 1.0 + 1.0e-8)[0]
        raise ValueError(
            f"Correlation outside [-1,1] at "
            f"({params[int(bad[0])]}, {params[int(bad[1])]})="
            f"{values[tuple(bad)]}"
        )
    if not np.allclose(values, values.T, atol=1e-8, rtol=1e-8):
        raise ValueError(f"Correlation matrix is not symmetric: {filepath}")

    diag = np.diag(values)
    if not np.allclose(diag, 1.0, atol=1e-6, rtol=0.0):
        bad = np.where(np.abs(diag - 1.0) > 1e-6)[0]
        raise ValueError(
            f"Correlation diagonal differs from one for "
            f"{[params[int(index)] for index in bad[:10]]}"
        )

    print("Validated correlation matrix:", filepath, corr.shape)
    return params, corr


# -----------------------------
# Sorting / matching helpers
# -----------------------------

def startswith_any(name: str, prefixes: Sequence[str]) -> bool:
    return any(name.startswith(prefix) for prefix in prefixes)


def group_of_param(name: str) -> str:
    for group, prefixes in GROUPS.items():
        if startswith_any(name, prefixes):
            return group
    return "Other"


def natural_key(text: str):
    parts = re.split(r"(\d+)", text)
    return [int(p) if p.isdigit() else p.lower() for p in parts]


def extract_wp(name: str) -> int:
    # Handles pcbt90, PCBTWP90, WP90, etc.
    patterns = [
        r"pcbt(\d+)",
        r"PCBTWP(\d+)",
        r"WP(\d+)",
    ]
    for pat in patterns:
        m = re.search(pat, name, flags=re.IGNORECASE)
        if m:
            return int(m.group(1))
    return 999


def extract_pt_low_high(name: str) -> tuple[int, int]:
    # Common forms: 20_40, pt20to40, 20to40, 140_400
    patterns = [
        r"pt(\d+)to(\d+)",
        r"_(\d+)to(\d+)",
        r"_(\d+)_(\d+)(?:_|$)",
    ]

    candidates = []
    for pat in patterns:
        for m in re.finditer(pat, name):
            lo, hi = int(m.group(1)), int(m.group(2))
            if 0 <= lo < hi <= 5000:
                candidates.append((lo, hi))

    if candidates:
        # Usually the last numerical pair is the pT range.
        return candidates[-1]

    return (999999, 999999)


def param_sort_key(name: str):
    group_order = {
        "SFb": 0,
        "SFc": 1,
        "SFl": 2,
        "Norm_bLep": 3,
        "Norm_W": 4,
        "Norm_Zll": 5,
        "Other": 99,
    }

    group = group_of_param(name)
    wp = extract_wp(name)
    ptlo, pthi = extract_pt_low_high(name)

    return (group_order.get(group, 99), wp, ptlo, pthi, natural_key(name))


def select_params(params: Sequence[str], groups: Sequence[str]) -> list[str]:
    prefixes = []
    for group in groups:
        if group not in GROUPS:
            raise KeyError(f"Unknown group '{group}'. Known groups: {sorted(GROUPS)}")
        prefixes.extend(GROUPS[group])

    selected = [p for p in params if startswith_any(p, tuple(prefixes))]
    return sorted(selected, key=param_sort_key)


def short_label(name: str) -> str:
    label = name

    replacements = [
        ("Norm_", "N_"),
        ("Norm_bLep_", "N_bLep_"),
        ("Norm_Zll_", "N_Zll_"),
        ("SFb_", "SFb_"),
        ("SFc_", "SFc_"),
        ("SFl_", "SFl_"),
        ("SF_b_", "SFb_"),
        ("SF_c_", "SFc_"),
        ("SF_l_", "SFl_"),
        ("PCBTWP", "WP"),
        ("pcbt", "WP"),
        ("_run2", ""),
        ("_run3", ""),
    ]

    for old, new in replacements:
        label = label.replace(old, new)

    label = label.replace("_", " ")
    return label


def group_boundaries(ordered_params: Sequence[str]) -> list[tuple[int, str]]:
    boundaries = []
    last = None
    for i, p in enumerate(ordered_params):
        g = group_of_param(p)
        if g != last:
            boundaries.append((i, g))
            last = g
    return boundaries


# -----------------------------
# Plotting
# -----------------------------

def auto_figsize(n: int, min_size: float = 6.0, max_size: float = 30.0, scale: float = 0.30):
    size = max(min_size, min(max_size, scale * n))
    return size, size


def plot_subset(
    corr: pd.DataFrame,
    params: Sequence[str],
    groups: Sequence[str],
    outpath_base: Path,
    title: str,
    formats: Sequence[str],
    annotate_threshold: float,
    max_params: int,
    use_short_labels: bool = True,
):
    keep = select_params(params, groups)

    print(f"\nPlotting: {title}")
    print(f"Groups: {', '.join(groups)}")
    print(f"Number of parameters: {len(keep)}")

    if len(keep) == 0:
        raise RuntimeError(
            f"No parameters matched groups={list(groups)} for requested plot {title!r}"
        )

    if len(keep) > max_params:
        raise RuntimeError(
            f"{len(keep)} parameters selected for {title!r}, above "
            f"--max-params={max_params}; choose a smaller explicit plot"
        )

    sub = corr.loc[keep, keep]

    fig_w, fig_h = auto_figsize(len(keep))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    im = ax.imshow(
        sub.values,
        vmin=-1,
        vmax=1,
        cmap="coolwarm",
        interpolation="nearest",
        rasterized=True,
    )

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Correlation")

    labels = [short_label(p) if use_short_labels else p for p in keep]

    ax.set_xticks(range(len(keep)))
    ax.set_yticks(range(len(keep)))
    ax.set_xticklabels(labels, rotation=90, fontsize=6)
    ax.set_yticklabels(labels, fontsize=6)

    # Group boundary lines and labels.
    boundaries = group_boundaries(keep)
    for start, group in boundaries:
        if start > 0:
            ax.axhline(start - 0.5, color="black", linewidth=0.8)
            ax.axvline(start - 0.5, color="black", linewidth=0.8)

    # Numeric annotations for sizeable correlations.
    values = sub.values
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            val = float(values[i, j])
            if i == j:
                continue
            if abs(val) >= annotate_threshold:
                ax.text(
                    j,
                    i,
                    f"{100.0 * val:.0f}",
                    ha="center",
                    va="center",
                    fontsize=5,
                    color="black" if abs(val) < 0.70 else "white",
                )

    ax.set_title(title)
    ax.set_xlim(-0.5, len(keep) - 0.5)
    ax.set_ylim(len(keep) - 0.5, -0.5)

    plt.tight_layout()

    for fmt in formats:
        outpath = outpath_base.with_suffix(f".{fmt}")
        fig.savefig(outpath, bbox_inches="tight")
        print(f"Saved -> {outpath}")

    plt.close(fig)


# -----------------------------
# Summaries
# -----------------------------

def write_group_summary(params: Sequence[str], outpath: Path):
    counts = {g: 0 for g in GROUPS}
    counts["Other"] = 0

    members = {g: [] for g in counts}

    for p in params:
        g = group_of_param(p)
        counts[g] += 1
        members[g].append(p)

    with outpath.open("w") as f:
        f.write("# Correlation-matrix parameter group summary\n\n")
        for g in ["SFb", "SFc", "SFl", "Norm_bLep", "Norm_W", "Norm_Zll", "Other"]:
            f.write(f"## {g}: {counts[g]}\n")
            for p in sorted(members[g], key=param_sort_key):
                f.write(f"- {p}\n")
            f.write("\n")

    print(f"Saved -> {outpath}")


def write_top_correlations(
    corr: pd.DataFrame,
    outpath: Path,
    threshold: float,
    max_rows: int,
    groups: Sequence[str] | None = None,
):
    params = list(corr.index)

    if groups:
        selected = set(select_params(params, groups))
        params = [p for p in params if p in selected]

    rows = []
    for i, p1 in enumerate(params):
        for j in range(i + 1, len(params)):
            p2 = params[j]
            val = float(corr.loc[p1, p2])
            if abs(val) >= threshold:
                rows.append(
                    {
                        "abs_corr": abs(val),
                        "corr": val,
                        "param1": p1,
                        "group1": group_of_param(p1),
                        "param2": p2,
                        "group2": group_of_param(p2),
                    }
                )

    rows.sort(key=lambda r: r["abs_corr"], reverse=True)
    rows = rows[:max_rows]

    with outpath.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["abs_corr", "corr", "group1", "param1", "group2", "param2"],
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Saved -> {outpath} ({len(rows)} rows)")


def write_cross_group_correlations(
    corr: pd.DataFrame,
    outpath: Path,
    first_group: str,
    second_group: str,
):
    """Write every correlation between two named parameter groups."""
    first = select_params(list(corr.index), [first_group])
    second = select_params(list(corr.index), [second_group])
    rows = [
        {
            "abs_corr": abs(float(corr.loc[p1, p2])),
            "corr": float(corr.loc[p1, p2]),
            "group1": first_group,
            "param1": p1,
            "group2": second_group,
            "param2": p2,
        }
        for p1 in first
        for p2 in second
    ]
    rows.sort(key=lambda row: row["abs_corr"], reverse=True)
    with outpath.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=["abs_corr", "corr", "group1", "param1", "group2", "param2"],
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved -> {outpath} ({len(rows)} rows)")


def write_missing_group_warnings(params: Sequence[str]):
    print("\n=== Group counts ===")
    for group in ["SFb", "SFc", "SFl", "Norm_bLep", "Norm_W", "Norm_Zll"]:
        selected = select_params(params, [group])
        print(f"{group:12s}: {len(selected)}")
        if len(selected) == 0:
            print(f"  WARNING: no parameters matched {group} prefixes {GROUPS[group]}")


# -----------------------------
# Main
# -----------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Plot and summarise subsets of a TRExFitter CorrelationMatrix.yaml"
    )
    parser.add_argument(
        "directory",
        nargs="?",
        help="Path to directory containing CorrelationMatrix.yaml",
    )
    parser.add_argument(
        "--settings",
        help="Resolve the TREx output directory from canonical settings",
    )
    parser.add_argument(
        "--matrix-name",
        default="CorrelationMatrix.yaml",
        help="Correlation matrix YAML filename",
    )
    parser.add_argument(
        "--outdir",
        default=None,
        help="Output directory. Default: same as input directory",
    )
    parser.add_argument(
        "--formats",
        default="pdf,png",
        help="Comma-separated output formats, e.g. pdf,png",
    )
    parser.add_argument(
        "--annotate-threshold",
        type=float,
        default=0.10,
        help="Only annotate cells with |corr| >= threshold",
    )
    parser.add_argument(
        "--top-threshold",
        type=float,
        default=0.20,
        help="Threshold for writing top-correlation CSV",
    )
    parser.add_argument(
        "--top-max-rows",
        type=int,
        default=500,
        help="Maximum number of top correlations to write",
    )
    parser.add_argument(
        "--max-params",
        type=int,
        default=120,
        help="Skip plots with more than this many parameters",
    )
    parser.add_argument(
        "--plots",
        default="default",
        help=(
            "Plots to make. Use 'default' or comma-separated plot keys. "
            f"Known keys: {','.join(DEFAULT_PLOTS)}"
        ),
    )
    parser.add_argument(
        "--full-labels",
        action="store_true",
        help="Use full parameter names on axes instead of compact labels",
    )

    args = parser.parse_args()

    _load_plotting()

    if bool(args.directory) == bool(args.settings):
        parser.error("provide exactly one of directory or --settings")
    if args.settings:
        from config_tools.fit_paths import resolve_trex_output_dir

        directory = resolve_trex_output_dir(args.settings, must_exist=True)
    else:
        directory = Path(args.directory)
    outdir = Path(args.outdir) if args.outdir else directory
    outdir.mkdir(parents=True, exist_ok=True)

    formats = [x.strip().lstrip(".") for x in args.formats.split(",") if x.strip()]

    params, corr = load_correlation_matrix(directory, args.matrix_name)

    write_missing_group_warnings(params)

    write_group_summary(
        params=params,
        outpath=outdir / "corr_parameter_groups.md",
    )

    write_top_correlations(
        corr=corr,
        outpath=outdir / "corr_top_all.csv",
        threshold=args.top_threshold,
        max_rows=args.top_max_rows,
        groups=None,
    )

    write_top_correlations(
        corr=corr,
        outpath=outdir / "corr_top_fit_relevant.csv",
        threshold=args.top_threshold,
        max_rows=args.top_max_rows,
        groups=["SFb", "SFc", "SFl", "Norm_bLep", "Norm_W", "Norm_Zll"],
    )

    write_cross_group_correlations(
        corr=corr,
        outpath=outdir / "corr_SFl_vs_Zll.csv",
        first_group="SFl",
        second_group="Norm_Zll",
    )

    if args.plots == "default":
        plot_keys = list(DEFAULT_PLOTS.keys())
    else:
        plot_keys = [x.strip() for x in args.plots.split(",") if x.strip()]

    for key in plot_keys:
        if key not in DEFAULT_PLOTS:
            raise KeyError(f"Unknown plot key '{key}'. Known keys: {sorted(DEFAULT_PLOTS)}")

        spec = DEFAULT_PLOTS[key]
        plot_subset(
            corr=corr,
            params=params,
            groups=spec["groups"],
            outpath_base=outdir / spec["filename"],
            title=spec["title"],
            formats=formats,
            annotate_threshold=args.annotate_threshold,
            max_params=args.max_params,
            use_short_labels=not args.full_labels,
        )


if __name__ == "__main__":
    main()
