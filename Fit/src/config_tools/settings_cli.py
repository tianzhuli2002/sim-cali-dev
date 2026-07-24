from __future__ import annotations

import argparse
from pathlib import Path

from config_tools import arguments_utils, fit_paths


def _settings_files(root: Path):
    for path in sorted(root.glob("*.ini")):
        text = path.read_text(errors="replace")
        if "[fit]" in text and "[paths]" in text:
            yield path


def _validate(path: Path) -> None:
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    args = arguments_utils.args_from_config(cli, parser)
    model = args.fit_model
    print(
        f"OK {path}: fit={fit_paths.fit_tag(args)} "
        f"profile={model.calibration_profile} target={model.fit_target}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Validate canonical simcalib settings without ROOT.")
    subparsers = parser.add_subparsers(dest="command", required=True)
    validate = subparsers.add_parser("validate")
    validate.add_argument("--settings")
    validate.add_argument("--all", action="store_true")
    validate.add_argument("--root", default=str(Path(__file__).resolve().parents[2]))
    args = parser.parse_args()
    if not args.settings and not args.all:
        parser.error("validate requires --settings or --all")
    paths = list(_settings_files(Path(args.root))) if args.all else [Path(args.settings)]
    failures = []
    for path in paths:
        try:
            _validate(path)
        except Exception as exc:
            failures.append((path, exc))
            print(f"ERROR {path}: {exc}")
    if failures:
        print(f"FAILED: {len(failures)} of {len(paths)} settings files")
        return 2
    print(f"Validated {len(paths)} settings files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
