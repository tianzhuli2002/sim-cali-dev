#!/usr/bin/env python3
"""Report channel-level FastFrames luminosity and weight provenance.

This intentionally does not decide which values are physically correct.  It
makes differences between the maintained ttbar and Zll production configs
explicit so a simultaneous calibration cannot silently assume they are the
same.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

try:
    import yaml
except ImportError as exc:  # pragma: no cover - runtime dependency
    raise RuntimeError("PyYAML is required for FastFrames provenance checks") from exc


REPO = Path(__file__).resolve().parents[1]
DEFAULT_CONFIGS = {
    "ttbar_sl": REPO / "FastFramesConfig" / "TtbarSingleLeptonCalibration.yml",
    "zll": REPO / "FastFramesConfig" / "ZllCalibration.yml",
}
RUN3_CAMPAIGNS = ("mc23a", "mc23d", "mc23e")


def _weight_terms(expression: str) -> tuple[str, ...]:
    return tuple(
        term.strip()
        for term in str(expression).replace("\n", " ").split("*")
        if term.strip()
    )


def _load(path: Path) -> dict:
    payload = yaml.safe_load(path.read_text())
    if not isinstance(payload, dict) or not isinstance(payload.get("general"), dict):
        raise ValueError(f"{path}: missing mapping-valued general section")
    general = payload["general"]
    luminosity = general.get("luminosity")
    if not isinstance(luminosity, dict):
        raise ValueError(f"{path}: general.luminosity must be a mapping")
    missing = [campaign for campaign in RUN3_CAMPAIGNS if campaign not in luminosity]
    if missing:
        raise ValueError(f"{path}: missing Run-3 luminosities {missing}")
    weights = _weight_terms(general.get("default_event_weights", ""))
    if not weights:
        raise ValueError(f"{path}: general.default_event_weights is empty")
    return {
        "config": str(path.resolve()),
        "luminosity": {campaign: float(luminosity[campaign]) for campaign in RUN3_CAMPAIGNS},
        "run3_total_luminosity": sum(float(luminosity[campaign]) for campaign in RUN3_CAMPAIGNS),
        "default_event_weights": list(weights),
    }


def build_report(ttbar: Path, zll: Path) -> dict:
    channels = {"ttbar_sl": _load(ttbar), "zll": _load(zll)}
    tt = channels["ttbar_sl"]
    zz = channels["zll"]
    luminosity_differences = {
        campaign: {
            "ttbar_sl": tt["luminosity"][campaign],
            "zll": zz["luminosity"][campaign],
            "difference": tt["luminosity"][campaign] - zz["luminosity"][campaign],
        }
        for campaign in RUN3_CAMPAIGNS
        if tt["luminosity"][campaign] != zz["luminosity"][campaign]
    }
    tt_weights = set(tt["default_event_weights"])
    zll_weights = set(zz["default_event_weights"])
    weight_differences = {
        "ttbar_only": sorted(tt_weights - zll_weights),
        "zll_only": sorted(zll_weights - tt_weights),
    }
    differs = bool(
        luminosity_differences
        or weight_differences["ttbar_only"]
        or weight_differences["zll_only"]
    )
    return {
        "channels": channels,
        "luminosity_differences": luminosity_differences,
        "weight_differences": weight_differences,
        "status": "REVIEW_REQUIRED" if differs else "MATCH",
        "interpretation": (
            "Differences require documented channel/GRL/weight provenance before a final combined fit; "
            "this checker does not assume the values should be identical."
            if differs
            else "The maintained Run-3 luminosity and default-weight contracts match exactly."
        ),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ttbar", type=Path, default=DEFAULT_CONFIGS["ttbar_sl"])
    parser.add_argument("--zll", type=Path, default=DEFAULT_CONFIGS["zll"])
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Return non-zero when the two channel contracts differ.",
    )
    args = parser.parse_args(argv)
    try:
        report = build_report(args.ttbar, args.zll)
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text, end="")
    return 2 if args.strict and report["status"] != "MATCH" else 0


if __name__ == "__main__":
    raise SystemExit(main())
