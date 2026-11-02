#!/usr/bin/env python3
"""Run one optional Postprocess physics diagnostic."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

BASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from postprocess_diagnostic_jobs import DIAGNOSTIC_JOBS
from postprocess_context import ConfigError, load_context
from postprocess_jobs import (
    RunOptions,
    print_jobs,
    resolve_diagnostic_job,
    resolve_topology,
)
from selection_catalogue import ZLL_PCBT_BY_LABEL, ZLL_PHYSICAL_TAGGERS


DEFAULT_CONFIG = BASE_DIR / "configs" / "diagnostics.yml"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run an optional diagnostic on merged or projected products."
    )
    parser.add_argument("job", nargs="?", help="Diagnostic name; use --list-jobs.")
    parser.add_argument("topology", nargs="?", help="ttbar or zll")
    parser.add_argument("--config", default=str(DEFAULT_CONFIG))
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--compile-only", action="store_true")
    parser.add_argument("--profile", help="Configured alt-nom comparison profile.")
    parser.add_argument("--tables-only", action="store_true")
    parser.add_argument("--plots-only", action="store_true")
    parser.add_argument("--named-only", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--rebuild-cache", action="store_true")
    parser.add_argument(
        "--zll-tagger", dest="physical_tagger", choices=ZLL_PHYSICAL_TAGGERS,
        help="Physical Zll response coordinate for Zll diagnostics (default: config value).",
    )
    parser.add_argument(
        "--selection",
        action="append",
        choices=("Base", "WAnti90", *ZLL_PCBT_BY_LABEL),
        help="probe-diagnostics selection; repeat as needed.",
    )
    parser.add_argument("--list-jobs", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.list_jobs:
            if args.job or args.topology:
                raise ConfigError("--list-jobs does not accept JOB or TOPOLOGY")
            print_jobs(DIAGNOSTIC_JOBS)
            return 0
        if not args.job or not args.topology:
            raise ConfigError("JOB and TOPOLOGY are required; use --list-jobs")

        job = resolve_diagnostic_job(args.job)
        topology = resolve_topology(args.topology)
        if topology not in job.topologies:
            raise ConfigError(
                f"diagnostic {job.name} is not supported for topology {topology}"
            )
        if args.profile and job.name != "alt-nom":
            raise ConfigError("--profile is only supported by alt-nom")
        b_options = (
            args.tables_only
            or args.plots_only
            or args.named_only
            or args.rebuild_cache
            or args.workers != 1
        )
        if b_options and job.name != "b-enh-diagnostics":
            raise ConfigError(
                "--tables-only, --plots-only, --named-only, --workers and "
                "--rebuild-cache are supported by b-enh-diagnostics"
            )
        if args.tables_only and args.plots_only:
            raise ConfigError("--tables-only and --plots-only are mutually exclusive")
        if args.named_only and args.plots_only:
            raise ConfigError("--named-only and --plots-only are mutually exclusive")
        if args.rebuild_cache and args.plots_only:
            raise ConfigError("--rebuild-cache and --plots-only are mutually exclusive")
        if args.workers < 1:
            raise ConfigError("--workers must be a positive integer")
        if args.selection and job.name != "probe-diagnostics":
            raise ConfigError("--selection is supported by probe-diagnostics")
        if args.physical_tagger and topology != "zll":
            raise ConfigError("--zll-tagger is supported only for zll diagnostics")

        context = load_context(
            args.config,
            required_job=job.config_section,
            required_topology=topology,
        )
        print(f"Postprocess config: {context.config_path}")
        print(f"Running diagnostic {job.name} for {topology}")
        job.handler(
            context,
            topology,
            RunOptions(
                dry_run=args.dry_run,
                compile_only=args.compile_only,
                profile=args.profile,
                tables_only=args.tables_only,
                plots_only=args.plots_only,
                named_only=args.named_only,
                workers=args.workers,
                rebuild_cache=args.rebuild_cache,
                selections=tuple(args.selection) if args.selection else (),
                physical_tagger=args.physical_tagger,
            ),
        )
        return 0
    except (
        ConfigError,
        FileNotFoundError,
        FileExistsError,
        RuntimeError,
        subprocess.CalledProcessError,
        ValueError,
    ) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
