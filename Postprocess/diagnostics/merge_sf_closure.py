#!/usr/bin/env python3
"""Merge maintained ``sf_compare`` tables into one closure schema.

This is deliberately a table adapter only.  Truth values, uncertainties and
pulls are produced by ``plot_tools.sf_compare`` and are never recomputed here.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


FIELDS = (
    "candidate", "topology", "flavour", "WP", "pT_low", "pT_high",
    "SF_fit", "SF_fit_error", "SF_truth", "SF_truth_error", "delta",
    "pull_fit_only", "pull_reference_aware", "closure_class",
    "within_1sigma", "within_2sigma", "closure_eligible", "settings_path",
)


def _value(row: dict[str, str], *names: str, default: str = "") -> str:
    for name in names:
        value = row.get(name)
        if value not in (None, ""):
            return value
    return default


def _float(value: str) -> float | None:
    if value in (None, "", "nan", "NaN"):
        return None
    parsed = float(value)
    return parsed if math.isfinite(parsed) else None


def _bool(value: str) -> str:
    if value in (True, "True", "true", "1", 1):
        return "True"
    if value in (False, "False", "false", "0", 0):
        return "False"
    return ""


def _normalise(row: dict[str, str], label: str) -> dict[str, str]:
    error = _float(_value(row, "SF_fit_error", "sf_error", default="0"))
    eligible_value = _value(row, "closure_eligible", default="")
    eligible = _bool(eligible_value)
    if eligible == "":
        eligible = "True" if error is not None and error > 0.0 else "False"
    closure = _value(row, "closure_class", default="")
    if not closure:
        closure = "fitted" if eligible == "True" and error and error > 0.0 else "fixed"

    output = {
        "candidate": _value(row, "candidate", "fit_label", default=label),
        "topology": _value(row, "topology", default="unknown"),
        "flavour": _value(row, "flavour"),
        "WP": _value(row, "WP", "wp"),
        "pT_low": _value(row, "pT_low", "pt_low"),
        "pT_high": _value(row, "pT_high", "pt_high"),
        "SF_fit": _value(row, "SF_fit", "sf"),
        "SF_fit_error": _value(row, "SF_fit_error", "sf_error", default="0"),
        "SF_truth": _value(row, "SF_truth", "reference_sf"),
        "SF_truth_error": _value(row, "SF_truth_error", "reference_error"),
        "delta": _value(row, "delta"),
        "pull_fit_only": _value(row, "pull_fit_only", "pull_fit_uncertainty"),
        "pull_reference_aware": _value(row, "pull_reference_aware", "pull_total_uncertainty", "pull"),
        "closure_class": closure,
        "within_1sigma": _value(row, "within_1sigma", "within_fit_1sigma") if closure == "fitted" else "",
        "within_2sigma": _value(row, "within_2sigma", "within_fit_2sigma") if closure == "fitted" else "",
        "closure_eligible": eligible,
        "settings_path": _value(row, "settings_path", "settings_file"),
    }
    if not output["candidate"]:
        output["candidate"] = label
    return output


def _read_spec(spec: str) -> tuple[str, Path]:
    label, separator, raw_path = spec.partition("=")
    if not separator or not label or not raw_path:
        raise ValueError(f"--input must be LABEL=CSV, got {spec!r}")
    return label, Path(raw_path)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--input", action="append", required=True, metavar="LABEL=CSV")
    args = parser.parse_args()

    rows: list[dict[str, str]] = []
    for spec in args.input:
        label, path = _read_spec(spec)
        if not path.is_file():
            raise FileNotFoundError(path)
        with path.open(newline="") as handle:
            source = list(csv.DictReader(handle))
        if not source:
            raise RuntimeError(f"empty closure table: {path}")
        rows.extend(_normalise(row, label) for row in source)

    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "sf_closure_points.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    grouped: dict[tuple[str, str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        if row["closure_class"] == "fitted" and row["pull_fit_only"] not in ("", "nan", "NaN"):
            key = (row["candidate"], row["topology"], row["flavour"], row["WP"])
            grouped.setdefault(key, []).append(row)

    summary = []
    for (candidate, topology, flavour, wp), group in sorted(grouped.items()):
        pulls = [float(row["pull_fit_only"]) for row in group]
        summary.append({
            "candidate": candidate,
            "topology": topology,
            "flavour": flavour,
            "WP": wp,
            "n_fitted": len(pulls),
            "within_1sigma": sum(abs(value) <= 1.0 for value in pulls),
            "within_2sigma": sum(abs(value) <= 2.0 for value in pulls),
            "rms_pull_fit_only": math.sqrt(sum(value * value for value in pulls) / len(pulls)),
            "worst_abs_pull_fit_only": max(abs(value) for value in pulls),
        })
    with (args.output / "sf_closure_summary.csv").open("w", newline="") as handle:
        fields = tuple(summary[0]) if summary else (
            "candidate", "topology", "flavour", "WP", "n_fitted",
            "within_1sigma", "within_2sigma", "rms_pull_fit_only",
            "worst_abs_pull_fit_only",
        )
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(summary)

    print(f"wrote {len(rows)} closure points and {len(summary)} summaries to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
