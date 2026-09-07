#!/usr/bin/env python3
"""Require canonical Zll truth references to be invariant across Z0--Z5."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[1]
for path in (REPO, REPO / "Fit" / "src"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from config_tools import arguments_utils, truth_reference  # noqa: E402


DEFAULT_SETTINGS = tuple(
    REPO / "Fit" / "settings" / "fullstat_run3" / f"Z{index}.ini"
    for index in range(6)
)
FIELDS = (
    "eff_nom",
    "eff_nom_error",
    "eff_alt",
    "eff_alt_error",
    "ratio",
    "ratio_error",
)


def _parse(path: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(cli, parser)


def _points(settings: Path, *, include_untagged: bool) -> dict[str, dict]:
    args = _parse(settings)
    if args.calibration_profile != "zll":
        raise ValueError(f"{settings}: expected topology/profile zll")
    if args.zll_parent_tagger != "GN2Flip":
        raise ValueError(f"{settings}: canonical score/truth contract requires zll.tagger=GN2Flip")
    wps = list(args.working_points)
    if include_untagged:
        wps.append("100")
    output = {}
    for flavour in ("b", "c", "l"):
        for wp in wps:
            for low, high in (tuple(map(int, values)) for values in args.jet_pt.values()):
                point = truth_reference.truth_sf_pcbt(
                    args, flavour, wp, low, high
                ).as_dict()
                key = f"{flavour}:pcbt{wp}:{low}-{high}"
                output[key] = {field: float(point[field]) for field in FIELDS}
    return output


def compare(settings: tuple[Path, ...], tolerance: float, include_untagged: bool) -> dict:
    if len(settings) < 2:
        raise ValueError("At least two settings files are required")
    evaluated = {path.stem: _points(path, include_untagged=include_untagged) for path in settings}
    baseline_name = settings[0].stem
    baseline = evaluated[baseline_name]
    mismatches = []
    for name, points in evaluated.items():
        if set(points) != set(baseline):
            mismatches.append({
                "model": name,
                "reason": "point inventory differs",
                "missing": sorted(set(baseline) - set(points)),
                "extra": sorted(set(points) - set(baseline)),
            })
            continue
        for key in sorted(baseline):
            for field in FIELDS:
                reference = baseline[key][field]
                value = points[key][field]
                if not math.isclose(value, reference, rel_tol=0.0, abs_tol=tolerance):
                    mismatches.append({
                        "model": name,
                        "point": key,
                        "field": field,
                        "baseline": reference,
                        "value": value,
                        "difference": value - reference,
                    })
    return {
        "baseline": baseline_name,
        "settings": [str(path.resolve()) for path in settings],
        "fields": list(FIELDS),
        "include_untagged_interval": include_untagged,
        "absolute_tolerance": tolerance,
        "points_per_model": len(baseline),
        "mismatches": mismatches,
        "status": "PASS" if not mismatches else "FAIL",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("settings", nargs="*", type=Path, default=list(DEFAULT_SETTINGS))
    parser.add_argument("--tolerance", type=float, default=1e-12)
    parser.add_argument("--exclude-untagged", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args(argv)
    try:
        report = compare(
            tuple(args.settings),
            tolerance=args.tolerance,
            include_untagged=not args.exclude_untagged,
        )
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text, end="")
    return 0 if report["status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
