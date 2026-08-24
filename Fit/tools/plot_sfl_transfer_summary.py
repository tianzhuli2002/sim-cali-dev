#!/usr/bin/env python3
"""Summarise one-bin SFl-transfer TREx YAML outputs.

The script compares matched *_postFit.yaml files from a no-light-SF and a
CDI-light-SF TREx Plots directory. It produces a complete CSV, ranked summary
plots, WP-pair pT heatmaps, and a compact list of representative standard TREx
plots to inspect.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import shutil
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

import matplotlib.pyplot as plt
import numpy as np
import yaml

PT_ORDER = ["20-40", "40-60", "60-140", "140-400"]
COMPACT_PT = {
    "2040": "20-40",
    "4060": "40-60",
    "60140": "60-140",
    "140400": "140-400",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compare one-bin no-SF and CDI-SF TREx prefit YAML outputs."
    )
    parser.add_argument("--no-sf-dir", required=True, type=Path)
    parser.add_argument("--cdi-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument(
        "--min-data",
        type=float,
        default=10.0,
        help="Minimum data yield for ranked/representative selections.",
    )
    parser.add_argument("--top-n", type=int, default=25)
    parser.add_argument(
        "--top-wp-pairs",
        type=int,
        default=8,
        help="Number of highest-statistics WP pairs for which to make pT heatmaps.",
    )
    parser.add_argument(
        "--formats",
        default="png,pdf",
        help="Comma-separated output formats, e.g. png,pdf.",
    )
    parser.add_argument(
        "--copy-selected",
        action="store_true",
        help="Copy the selected standard TREx PNGs into the summary directory.",
    )
    return parser.parse_args()


def first_mapping(value: Any, name: str) -> dict[str, Any]:
    if isinstance(value, dict):
        return value
    if isinstance(value, list) and value and isinstance(value[0], dict):
        return value[0]
    raise RuntimeError(f"Expected mapping/list-of-mapping for {name}, got {type(value).__name__}")


def numeric_list(mapping: dict[str, Any], key: str, *, default: list[float] | None = None) -> list[float]:
    value = mapping.get(key, default)
    if value is None:
        raise RuntimeError(f"Missing required YAML field {key!r}")
    if not isinstance(value, list):
        value = [value]
    result = [float(item) for item in value]
    if not all(math.isfinite(item) for item in result):
        raise RuntimeError(f"Non-finite values in YAML field {key!r}: {result}")
    return result


def quadrature(values: Iterable[float]) -> float:
    return math.sqrt(sum(float(value) ** 2 for value in values))


def load_region_yaml(path: Path) -> dict[str, Any]:
    with path.open() as stream:
        payload = yaml.safe_load(stream)
    if not isinstance(payload, dict):
        raise RuntimeError(f"Top-level YAML object is not a mapping: {path}")

    total = first_mapping(payload.get("Total"), "Total")
    data = first_mapping(payload.get("Data"), "Data")
    figure = first_mapping(payload.get("Figure"), "Figure")

    total_yields = numeric_list(total, "Yield")
    data_yields = numeric_list(data, "Yield")
    unc_up = numeric_list(total, "UncertaintyUp", default=[0.0] * len(total_yields))
    unc_down = numeric_list(total, "UncertaintyDown", default=[0.0] * len(total_yields))
    edges = numeric_list(figure, "BinEdges")

    if len(edges) != len(total_yields) + 1:
        raise RuntimeError(
            f"Inconsistent binning in {path}: {len(edges)} edges for {len(total_yields)} yields"
        )
    if len(data_yields) != len(total_yields):
        raise RuntimeError(
            f"Data/total bin-count mismatch in {path}: {len(data_yields)} vs {len(total_yields)}"
        )

    samples: dict[str, float] = {}
    raw_samples = payload.get("Samples", [])
    if isinstance(raw_samples, list):
        for sample in raw_samples:
            if not isinstance(sample, dict) or "Name" not in sample:
                continue
            samples[str(sample["Name"])] = sum(numeric_list(sample, "Yield", default=[0.0]))

    return {
        "prediction": sum(total_yields),
        "data": sum(data_yields),
        "uncertainty_up": quadrature(unc_up),
        "uncertainty_down": quadrature(abs(value) for value in unc_down),
        "bin_count": len(total_yields),
        "bin_edges": edges,
        "samples": samples,
    }


def region_key(path: Path) -> str:
    suffix = "_postFit.yaml"
    if not path.name.endswith(suffix):
        raise ValueError(path)
    return path.name[: -len(suffix)]


def parse_region(name: str) -> dict[str, str]:
    match = re.fullmatch(
        r"CL_ENHANCED_PCBT(?P<wp1>\d+)_PCBT(?P<wp2>\d+)"
        r"(?:_(?P<split>GN2(?:lt|ge)6))?_(?P<rest>.+)",
        name,
    )
    if not match:
        return {
            "wp1": "?",
            "wp2": "?",
            "split": "",
            "pt1": "?",
            "pt2": "?",
        }

    rest = match.group("rest")
    tokens = rest.split("_")
    pt1 = pt2 = "?"

    if len(tokens) == 2 and tokens[0] in COMPACT_PT and tokens[1] in COMPACT_PT:
        pt1 = COMPACT_PT[tokens[0]]
        pt2 = COMPACT_PT[tokens[1]]
    elif len(tokens) == 4 and all(token.isdigit() for token in tokens):
        pt1 = f"{int(tokens[0])}-{int(tokens[1])}"
        pt2 = f"{int(tokens[2])}-{int(tokens[3])}"

    return {
        "wp1": match.group("wp1"),
        "wp2": match.group("wp2"),
        "split": match.group("split") or "",
        "pt1": pt1,
        "pt2": pt2,
    }


def safe_ratio(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator != 0.0 else math.nan


def finite_or_blank(value: float) -> str | float:
    return value if math.isfinite(value) else ""


def sanitise_field(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def collect_yaml(directory: Path) -> dict[str, Path]:
    if not directory.is_dir():
        raise NotADirectoryError(directory)
    result: dict[str, Path] = {}
    for path in sorted(directory.glob("CL_ENHANCED_*_postFit.yaml")):
        key = region_key(path)
        if key in result:
            raise RuntimeError(f"Duplicate region YAML {key!r} in {directory}")
        result[key] = path
    if not result:
        raise RuntimeError(f"No CL_ENHANCED_*_postFit.yaml files found in {directory}")
    return result


def make_rows(no_dir: Path, cdi_dir: Path) -> list[dict[str, Any]]:
    no_files = collect_yaml(no_dir)
    cdi_files = collect_yaml(cdi_dir)
    missing_no = sorted(set(cdi_files) - set(no_files))
    missing_cdi = sorted(set(no_files) - set(cdi_files))
    if missing_no or missing_cdi:
        raise RuntimeError(
            "YAML region mismatch:\n"
            f"  missing in no-SF ({len(missing_no)}): {missing_no[:10]}\n"
            f"  missing in CDI   ({len(missing_cdi)}): {missing_cdi[:10]}"
        )

    rows: list[dict[str, Any]] = []
    for name in sorted(no_files):
        no = load_region_yaml(no_files[name])
        cdi = load_region_yaml(cdi_files[name])
        if no["bin_edges"] != cdi["bin_edges"]:
            raise RuntimeError(f"Different bin edges between variants for {name}")
        if not math.isclose(no["data"], cdi["data"], rel_tol=0.0, abs_tol=1e-9):
            raise RuntimeError(f"Different data yields between variants for {name}: {no['data']} vs {cdi['data']}")

        pred_no = float(no["prediction"])
        pred_cdi = float(cdi["prediction"])
        data = float(no["data"])
        unc_no = max(float(no["uncertainty_up"]), float(no["uncertainty_down"]))
        unc_cdi = max(float(cdi["uncertainty_up"]), float(cdi["uncertainty_down"]))
        data_unc = math.sqrt(data) if data >= 0.0 else math.nan

        ratio_no = safe_ratio(data, pred_no)
        ratio_cdi = safe_ratio(data, pred_cdi)
        transfer = safe_ratio(pred_cdi, pred_no) - 1.0 if pred_no != 0 else math.nan
        agreement_improvement = (
            abs(ratio_no - 1.0) - abs(ratio_cdi - 1.0)
            if math.isfinite(ratio_no) and math.isfinite(ratio_cdi)
            else math.nan
        )

        denom_no = math.hypot(data_unc, unc_no) if math.isfinite(data_unc) else math.nan
        denom_cdi = math.hypot(data_unc, unc_cdi) if math.isfinite(data_unc) else math.nan
        pull_no = safe_ratio(data - pred_no, denom_no)
        pull_cdi = safe_ratio(data - pred_cdi, denom_cdi)
        pull_improvement = (
            abs(pull_no) - abs(pull_cdi)
            if math.isfinite(pull_no) and math.isfinite(pull_cdi)
            else math.nan
        )

        parsed = parse_region(name)
        row: dict[str, Any] = {
            "region": name,
            **parsed,
            "data": data,
            "prediction_no_sf": pred_no,
            "prediction_cdi": pred_cdi,
            "prediction_unc_no_sf": unc_no,
            "prediction_unc_cdi": unc_cdi,
            "data_over_prediction_no_sf": ratio_no,
            "data_over_prediction_cdi": ratio_cdi,
            "transfer_fraction": transfer,
            "agreement_improvement": agreement_improvement,
            "pull_no_sf": pull_no,
            "pull_cdi": pull_cdi,
            "pull_improvement": pull_improvement,
            "bin_count": no["bin_count"],
            "no_sf_yaml": str(no_files[name]),
            "cdi_yaml": str(cdi_files[name]),
            "no_sf_png": str(no_dir / f"{name}.png"),
            "cdi_png": str(cdi_dir / f"{name}.png"),
        }

        for sample in sorted(set(no["samples"]) | set(cdi["samples"])):
            field = sanitise_field(sample)
            sample_no = float(no["samples"].get(sample, 0.0))
            sample_cdi = float(cdi["samples"].get(sample, 0.0))
            row[f"sample_no_sf__{field}"] = sample_no
            row[f"sample_cdi__{field}"] = sample_cdi
            row[f"sample_transfer__{field}"] = (
                safe_ratio(sample_cdi, sample_no) - 1.0 if sample_no != 0 else math.nan
            )

        rows.append(row)

    return rows


def save_csv(rows: list[dict[str, Any]], path: Path) -> None:
    fields: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for field in row:
            if field not in seen:
                fields.append(field)
                seen.add(field)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: finite_or_blank(value) if isinstance(value, float) else value for key, value in row.items()})


def compact_label(row: dict[str, Any]) -> str:
    split = f" {row['split']}" if row["split"] else ""
    return f"{row['wp1']}/{row['wp2']}{split}; {row['pt1']} × {row['pt2']}"


def save_figure(fig: plt.Figure, base: Path, formats: list[str]) -> None:
    for fmt in formats:
        fig.savefig(base.with_suffix(f".{fmt}"), bbox_inches="tight")
    plt.close(fig)


def eligible(rows: list[dict[str, Any]], min_data: float) -> list[dict[str, Any]]:
    return [
        row for row in rows
        if row["data"] >= min_data
        and math.isfinite(row["transfer_fraction"])
        and math.isfinite(row["agreement_improvement"])
    ]


def plot_ranked_transfer(rows: list[dict[str, Any]], outdir: Path, top_n: int, formats: list[str]) -> None:
    selected = sorted(rows, key=lambda row: abs(row["transfer_fraction"]), reverse=True)[:top_n]
    selected.reverse()
    fig, ax = plt.subplots(figsize=(11, max(5.5, 0.34 * len(selected))))
    values = [100.0 * row["transfer_fraction"] for row in selected]
    labels = [compact_label(row) for row in selected]
    ax.barh(np.arange(len(selected)), values)
    ax.axvline(0.0, linewidth=1)
    ax.set_yticks(np.arange(len(selected)), labels)
    ax.set_xlabel("Prediction change from applying CDI SFl [%]")
    ax.set_title(f"Largest SFl-transfer effects (data ≥ {min(row['data'] for row in selected):g} in selected set)")
    for index, (value, row) in enumerate(zip(values, selected)):
        ax.text(value, index, f"  D={row['data']:.0f}", va="center", fontsize="small")
    fig.tight_layout()
    save_figure(fig, outdir / "ranked_transfer_effect", formats)


def plot_ranked_improvement(rows: list[dict[str, Any]], outdir: Path, top_n: int, formats: list[str]) -> None:
    positive = sorted(rows, key=lambda row: row["agreement_improvement"], reverse=True)[: max(1, top_n // 2)]
    negative = sorted(rows, key=lambda row: row["agreement_improvement"])[: max(1, top_n // 2)]
    selected_map = {row["region"]: row for row in positive + negative}
    selected = sorted(selected_map.values(), key=lambda row: row["agreement_improvement"])
    fig, ax = plt.subplots(figsize=(11, max(5.5, 0.34 * len(selected))))
    values = [row["agreement_improvement"] for row in selected]
    labels = [compact_label(row) for row in selected]
    ax.barh(np.arange(len(selected)), values)
    ax.axvline(0.0, linewidth=1)
    ax.set_yticks(np.arange(len(selected)), labels)
    ax.set_xlabel("Improvement in |data/prediction − 1| (positive is better)")
    ax.set_title("Regions most improved or worsened by the CDI light-SF transfer")
    fig.tight_layout()
    save_figure(fig, outdir / "ranked_data_agreement_improvement", formats)


def ratio_error(data: float, prediction: float, prediction_unc: float) -> float:
    if prediction <= 0.0 or data < 0.0:
        return math.nan
    return math.sqrt(data / prediction**2 + (data * prediction_unc / prediction**2) ** 2)


def plot_selected_ratios(rows: list[dict[str, Any]], outdir: Path, top_n: int, formats: list[str]) -> list[dict[str, Any]]:
    ranked = sorted(
        rows,
        key=lambda row: abs(row["transfer_fraction"]) * math.sqrt(max(row["data"], 0.0)),
        reverse=True,
    )[: min(top_n, 24)]
    ranked.reverse()
    y = np.arange(len(ranked))
    no_values = [row["data_over_prediction_no_sf"] for row in ranked]
    cdi_values = [row["data_over_prediction_cdi"] for row in ranked]
    no_errors = [ratio_error(row["data"], row["prediction_no_sf"], row["prediction_unc_no_sf"]) for row in ranked]
    cdi_errors = [ratio_error(row["data"], row["prediction_cdi"], row["prediction_unc_cdi"]) for row in ranked]

    fig, ax = plt.subplots(figsize=(11, max(6.0, 0.38 * len(ranked))))
    ax.errorbar(no_values, y - 0.12, xerr=no_errors, fmt="o", label="SFl = 1")
    ax.errorbar(cdi_values, y + 0.12, xerr=cdi_errors, fmt="s", label="SFl = CDI")
    ax.axvline(1.0, linewidth=1)
    ax.set_yticks(y, [compact_label(row) for row in ranked])
    finite_values = [value for value in no_values + cdi_values if math.isfinite(value)]
    if finite_values:
        low = min(finite_values)
        high = max(finite_values)
        margin = max(0.08, 0.12 * max(high - low, 0.2))
        ax.set_xlim(max(0.0, low - margin), high + margin)
    ax.set_xlabel("Data / prediction")
    ax.set_title("Most visible SFl-transfer regions")
    ax.legend()
    fig.tight_layout()
    save_figure(fig, outdir / "selected_data_over_prediction", formats)
    return list(reversed(ranked))


def plot_transfer_scatter(rows: list[dict[str, Any]], outdir: Path, formats: list[str]) -> None:
    x = np.array([100.0 * row["transfer_fraction"] for row in rows], dtype=float)
    y = np.array([row["agreement_improvement"] for row in rows], dtype=float)
    sizes = np.array([20.0 + min(260.0, 4.0 * math.sqrt(max(row["data"], 0.0))) for row in rows])
    fig, ax = plt.subplots(figsize=(9, 7))
    ax.scatter(x, y, s=sizes, alpha=0.65)
    ax.axhline(0.0, linewidth=1)
    ax.axvline(0.0, linewidth=1)
    ax.set_xlabel("Prediction change from applying CDI SFl [%]")
    ax.set_ylabel("Improvement in |data/prediction − 1|")
    ax.set_title("Impact of CDI SFl across all sufficiently populated regions")
    fig.tight_layout()
    save_figure(fig, outdir / "transfer_vs_data_agreement", formats)


def wp_pair_key(row: dict[str, Any]) -> tuple[str, str, str]:
    return str(row["wp1"]), str(row["wp2"]), str(row["split"])


def plot_heatmaps(rows: list[dict[str, Any]], outdir: Path, top_pairs: int, formats: list[str]) -> None:
    grouped: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        if row["pt1"] in PT_ORDER and row["pt2"] in PT_ORDER:
            grouped[wp_pair_key(row)].append(row)

    selected_pairs = sorted(
        grouped,
        key=lambda key: sum(row["data"] for row in grouped[key]),
        reverse=True,
    )[:top_pairs]
    heatmap_dir = outdir / "transfer_heatmaps"
    heatmap_dir.mkdir(parents=True, exist_ok=True)

    for wp1, wp2, split in selected_pairs:
        matrix = np.full((len(PT_ORDER), len(PT_ORDER)), np.nan)
        data_matrix = np.full_like(matrix, np.nan)
        for row in grouped[(wp1, wp2, split)]:
            i = PT_ORDER.index(row["pt1"])
            j = PT_ORDER.index(row["pt2"])
            matrix[i, j] = 100.0 * row["transfer_fraction"]
            data_matrix[i, j] = row["data"]

        fig, ax = plt.subplots(figsize=(7.2, 6.2))
        image = ax.imshow(matrix)
        fig.colorbar(image, ax=ax, label="CDI / unity prediction − 1 [%]")
        ax.set_xticks(np.arange(len(PT_ORDER)), PT_ORDER, rotation=35, ha="right")
        ax.set_yticks(np.arange(len(PT_ORDER)), PT_ORDER)
        ax.set_xlabel("W2 pT [GeV]")
        ax.set_ylabel("W1 pT [GeV]")
        suffix = f" ({split})" if split else ""
        ax.set_title(f"PCBT{wp1} / PCBT{wp2}{suffix}")
        for i in range(len(PT_ORDER)):
            for j in range(len(PT_ORDER)):
                if math.isfinite(matrix[i, j]):
                    ax.text(j, i, f"{matrix[i, j]:+.1f}%\nD={data_matrix[i, j]:.0f}", ha="center", va="center", fontsize="small")
        fig.tight_layout()
        tag = f"PCBT{wp1}_PCBT{wp2}" + (f"_{split}" if split else "")
        save_figure(fig, heatmap_dir / tag, formats)


def write_pair_summary(rows: list[dict[str, Any]], path: Path) -> None:
    grouped: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        grouped[wp_pair_key(row)].append(row)
    with path.open("w", newline="") as stream:
        fields = [
            "wp1", "wp2", "split", "region_count", "total_data",
            "data_weighted_transfer_fraction", "max_abs_transfer_fraction",
            "data_weighted_agreement_improvement",
        ]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for key, group in sorted(grouped.items()):
            total_data = sum(row["data"] for row in group)
            weight = total_data if total_data > 0 else len(group)
            weighted_transfer = sum(row["data"] * row["transfer_fraction"] for row in group) / weight
            weighted_improvement = sum(row["data"] * row["agreement_improvement"] for row in group) / weight
            writer.writerow({
                "wp1": key[0],
                "wp2": key[1],
                "split": key[2],
                "region_count": len(group),
                "total_data": total_data,
                "data_weighted_transfer_fraction": weighted_transfer,
                "max_abs_transfer_fraction": max(abs(row["transfer_fraction"]) for row in group),
                "data_weighted_agreement_improvement": weighted_improvement,
            })


def representative_rows(rows: list[dict[str, Any]], top_n: int) -> list[tuple[dict[str, Any], set[str]]]:
    reasons: dict[str, set[str]] = defaultdict(set)
    by_region = {row["region"]: row for row in rows}

    selectors = [
        ("largest transfer", sorted(rows, key=lambda row: abs(row["transfer_fraction"]), reverse=True)[:8]),
        ("best data agreement improvement", sorted(rows, key=lambda row: row["agreement_improvement"], reverse=True)[:8]),
        ("largest worsening", sorted(rows, key=lambda row: row["agreement_improvement"])[:5]),
        (
            "highest-statistics visible transfer",
            sorted(
                [row for row in rows if abs(row["transfer_fraction"]) >= 0.005],
                key=lambda row: row["data"],
                reverse=True,
            )[:8],
        ),
    ]
    for reason, selected in selectors:
        for row in selected:
            reasons[row["region"]].add(reason)

    ranked_names = sorted(
        reasons,
        key=lambda name: (
            len(reasons[name]),
            abs(by_region[name]["transfer_fraction"]) * math.sqrt(max(by_region[name]["data"], 0.0)),
        ),
        reverse=True,
    )[: max(top_n, 20)]
    return [(by_region[name], reasons[name]) for name in ranked_names]


def write_representatives(
    rows: list[dict[str, Any]],
    path: Path,
    copy_selected: bool,
    output_dir: Path,
    top_n: int,
) -> None:
    selected = representative_rows(rows, top_n)
    fields = [
        "region", "reasons", "data", "prediction_no_sf", "prediction_cdi",
        "transfer_percent", "data_over_prediction_no_sf", "data_over_prediction_cdi",
        "agreement_improvement", "no_sf_png", "cdi_png",
    ]
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row, reasons in selected:
            writer.writerow({
                "region": row["region"],
                "reasons": "; ".join(sorted(reasons)),
                "data": row["data"],
                "prediction_no_sf": row["prediction_no_sf"],
                "prediction_cdi": row["prediction_cdi"],
                "transfer_percent": 100.0 * row["transfer_fraction"],
                "data_over_prediction_no_sf": row["data_over_prediction_no_sf"],
                "data_over_prediction_cdi": row["data_over_prediction_cdi"],
                "agreement_improvement": row["agreement_improvement"],
                "no_sf_png": row["no_sf_png"],
                "cdi_png": row["cdi_png"],
            })

    if copy_selected:
        for variant, field in (("no_sf", "no_sf_png"), ("cdi", "cdi_png")):
            target_dir = output_dir / "selected_standard_plots" / variant
            target_dir.mkdir(parents=True, exist_ok=True)
            for row, _ in selected:
                source = Path(row[field])
                if source.is_file():
                    shutil.copy2(source, target_dir / source.name)


def main() -> None:
    args = parse_args()
    formats = [item.strip().lstrip(".") for item in args.formats.split(",") if item.strip()]
    if not formats:
        raise ValueError("At least one output format is required")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = make_rows(args.no_sf_dir.resolve(), args.cdi_dir.resolve())
    save_csv(rows, args.output_dir / "sfl_transfer_regions.csv")
    write_pair_summary(rows, args.output_dir / "sfl_transfer_wp_pair_summary.csv")

    selected = eligible(rows, args.min_data)
    if not selected:
        raise RuntimeError(f"No regions remain after --min-data {args.min_data}")

    plot_ranked_transfer(selected, args.output_dir, args.top_n, formats)
    plot_ranked_improvement(selected, args.output_dir, args.top_n, formats)
    plot_selected_ratios(selected, args.output_dir, args.top_n, formats)
    plot_transfer_scatter(selected, args.output_dir, formats)
    plot_heatmaps(selected, args.output_dir, args.top_wp_pairs, formats)
    write_representatives(
        selected,
        args.output_dir / "representative_regions.tsv",
        args.copy_selected,
        args.output_dir,
        args.top_n,
    )

    improved = sum(row["agreement_improvement"] > 0 for row in selected)
    worsened = sum(row["agreement_improvement"] < 0 for row in selected)
    print(f"Matched regions: {len(rows)}")
    print(f"Selected regions (data >= {args.min_data:g}): {len(selected)}")
    print(f"Improved |data/pred - 1|: {improved}")
    print(f"Worsened |data/pred - 1|: {worsened}")
    print(f"Output: {args.output_dir.resolve()}")
    print(f"Representative list: {(args.output_dir / 'representative_regions.tsv').resolve()}")


if __name__ == "__main__":
    main()
