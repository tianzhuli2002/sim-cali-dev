#!/usr/bin/env python3
"""Run the small real-subset physics-validation products.

The command takes explicit ROOT paths.  It never searches a directory for the
first matching file, and it does not alter the maintained Postprocess or Fit
configuration.  Existing score/origin builders are invoked when their exact
diagnostic schemas are available; canonical-parent-only products are reported
as unavailable until a current FastFrames smoke has produced them.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent
if str(BASE) not in sys.path:
    sys.path.insert(0, str(BASE))

from diagnostics.physics_validation import run_validation


FAMILIES = (
    "controls", "zll-contract", "zll-aux", "zll-score", "electron",
    "w-origin", "w-sv-state", "w-pcbt", "raw-gn2", "w-efficiencies",
    "d1c", "sfc77", "sfc65",
)


def _path(value: str | None) -> Path | None:
    return Path(value).expanduser().resolve() if value else None


def _role_path(value: str) -> tuple[str, Path]:
    if "=" not in value:
        raise argparse.ArgumentTypeError("expected LABEL=ROOT_FILE")
    label, filename = value.split("=", 1)
    if not label.strip() or not filename.strip():
        raise argparse.ArgumentTypeError("expected non-empty LABEL=ROOT_FILE")
    return label.strip(), _path(filename)  # type: ignore[return-value]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Build explicit physics-validation tables and plots from small ROOT smokes."
    )
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--ttbar-nominal", type=_path)
    parser.add_argument("--ttbar-alternative", type=_path)
    parser.add_argument("--ttbar-data", type=_path)
    parser.add_argument("--ttbar-electron-nominal", type=_path)
    parser.add_argument("--ttbar-electron-alternative", type=_path)
    parser.add_argument("--ttbar-electron-data", type=_path)
    parser.add_argument("--ttbar-electron-background", action="append", default=[], type=_role_path,
                        metavar="LABEL=ROOT_FILE")
    parser.add_argument(
        "--ttbar-w-parent", type=_path,
        help="compact ttbar ROOT file containing MuonCalibrationTruthParent for W/SV diagnostics",
    )
    parser.add_argument(
        "--ttbar-d1c-parent", type=_path,
        help="compact ttbar ROOT file containing MuonCalibrationD1cDiagnosticsTruth",
    )
    parser.add_argument("--ttbar-nominal-split", type=_path)
    parser.add_argument("--ttbar-alternative-split", type=_path)
    parser.add_argument("--ttbar-data-split", type=_path)
    parser.add_argument("--ttbar-background", action="append", default=[], type=_role_path,
                        metavar="LABEL=ROOT_FILE")
    parser.add_argument("--zll-nominal", type=_path)
    parser.add_argument("--zll-alternative", type=_path)
    parser.add_argument("--zll-data", type=_path)
    parser.add_argument("--zll-background", action="append", default=[], type=_role_path,
                        metavar="LABEL=ROOT_FILE")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--family", action="append", choices=FAMILIES,
                           help="run only this explicit diagnostic family; repeat as needed")
    selection.add_argument("--all", action="store_true", help="run every diagnostic family")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    output = args.output.expanduser().resolve()
    payload = {
        "ttbar_nominal": args.ttbar_nominal,
        "ttbar_alternative": args.ttbar_alternative,
        "ttbar_data": args.ttbar_data,
        "ttbar_electron_nominal": args.ttbar_electron_nominal,
        "ttbar_electron_alternative": args.ttbar_electron_alternative,
        "ttbar_electron_data": args.ttbar_electron_data,
        "ttbar_electron_backgrounds": dict(args.ttbar_electron_background),
        "ttbar_w_parent": args.ttbar_w_parent,
        "ttbar_d1c_parent": args.ttbar_d1c_parent,
        "ttbar_nominal_split": args.ttbar_nominal_split,
        "ttbar_alternative_split": args.ttbar_alternative_split,
        "ttbar_data_split": args.ttbar_data_split,
        "ttbar_backgrounds": dict(args.ttbar_background),
        "zll_nominal": args.zll_nominal,
        "zll_alternative": args.zll_alternative,
        "zll_data": args.zll_data,
        "zll_backgrounds": dict(args.zll_background),
    }
    try:
        report = run_validation(payload, output, families=set(args.family or FAMILIES))
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"Physics validation output: {output}")
    print(f"Plot/table validation: {report['plot_validation']['status']}")
    return 0 if report["plot_validation"]["status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
