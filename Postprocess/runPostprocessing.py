#!/usr/bin/env python3
"""Run one configured Postprocess job for one topology."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

BASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from postprocess_context import ConfigError, load_context
from postprocess_jobs import RunOptions, print_jobs, resolve_job, resolve_topology
from selection_catalogue import ZLL_PCBT_BY_LABEL


DEFAULT_CONFIG = BASE_DIR / "configs" / "postprocess.yml"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run one named ttbar or Zll Postprocess action."
        )
    )
    parser.add_argument("job", nargs="?", help="Job name; use --list-jobs.")
    parser.add_argument("topology", nargs="?", help="ttbar or zll")
    parser.add_argument("--config", default=str(DEFAULT_CONFIG), help="Postprocess YAML configuration.")
    parser.add_argument("--dry-run", action="store_true", help="Validate and print the resolved plan without running it.")
    parser.add_argument("--compile-only", action="store_true", help="Compile ROOT code for supported ROOT jobs only.")
    parser.add_argument("--profile", help="Configured comparison profile for alt-nom.")
    parser.add_argument("--local", action="store_true", help="Run merge locally instead of submitting Condor jobs.")
    parser.add_argument("--only", help="Process one exact configured ROOT filename.")
    parser.add_argument("--resume", action="store_true", help="Skip validated/existing outputs where supported.")
    parser.add_argument("--force", action="store_true", help="Replace existing outputs where supported.")
    parser.add_argument("--verbose", action="store_true", help="Print every resolved physical merge input.")
    parser.add_argument("--ready-only", action="store_true", help="Merge complete configured families and report incomplete ones.")
    parser.add_argument("--tables-only", action="store_true", help="b-enh-diagnostics: calculate tables without rendering plots.")
    parser.add_argument("--plots-only", action="store_true", help="b-enh-diagnostics: render from existing tables without opening large ROOT parents.")
    parser.add_argument("--named-only", action="store_true", help="b-enh-diagnostics: calculate named operating points and essential plots only.")
    parser.add_argument("--workers", type=int, default=1, help="b-enh-diagnostics source workers (default: 1).")
    parser.add_argument("--rebuild-cache", action="store_true", help="b-enh-diagnostics: rebuild stale or requested aggregate caches.")
    parser.add_argument("--stage", choices=("merged", "inputs"), help="check: validate merged or final input files.")
    parser.add_argument("--selection", action="append", choices=(
        "Base", "WAnti90", *ZLL_PCBT_BY_LABEL,
    ),
                        help="probe-diagnostics: diagnostic projection (repeatable).")
    parser.add_argument("--list-jobs", action="store_true", help="List supported jobs and exit.")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    try:
        if args.list_jobs:
            if args.job or args.topology:
                raise ConfigError("--list-jobs does not accept JOB or TOPOLOGY")
            context = load_context(args.config)
            print_jobs(context)
            return 0

        if not args.job or not args.topology:
            raise ConfigError("JOB and TOPOLOGY are required; use --list-jobs")

        job = resolve_job(args.job)
        topology = resolve_topology(args.topology)
        if topology not in job.topologies:
            raise ConfigError(
                f"job {job.name} is not supported for topology {topology}"
            )
        if args.profile and job.name != "alt-nom":
            raise ConfigError("--profile is only supported by alt-nom")
        if args.local and job.name != "merge":
            raise ConfigError("--local is only supported by merge")
        if args.verbose and job.name != "merge":
            raise ConfigError("--verbose is only supported by merge")
        if args.ready_only and job.name != "merge":
            raise ConfigError("--ready-only is only supported by merge")
        if args.only and job.name not in {"merge", "make-inputs"}:
            raise ConfigError(
                "--only is supported by merge and make-inputs"
            )
        if (args.resume or args.force) and job.name not in {"merge", "make-inputs"}:
            raise ConfigError(
                "--resume and --force are supported by merge and make-inputs"
            )
        if args.resume and args.force:
            raise ConfigError("--resume and --force are mutually exclusive")
        if (args.tables_only or args.plots_only or args.named_only or args.rebuild_cache or args.workers != 1) and job.name != "b-enh-diagnostics":
            raise ConfigError("--tables-only, --plots-only, --named-only, --workers and --rebuild-cache are supported by b-enh-diagnostics")
        if args.tables_only and args.plots_only:
            raise ConfigError("--tables-only and --plots-only are mutually exclusive")
        if args.named_only and args.plots_only:
            raise ConfigError("--named-only and --plots-only are mutually exclusive")
        if args.rebuild_cache and args.plots_only:
            raise ConfigError("--rebuild-cache and --plots-only are mutually exclusive")
        if args.workers < 1:
            raise ConfigError("--workers must be a positive integer")
        if args.stage and job.name != "check":
            raise ConfigError("--stage is supported by check")
        if args.selection and job.name != "probe-diagnostics":
            raise ConfigError("--selection is supported by probe-diagnostics")

        context = load_context(
            args.config,
            required_job=job.config_section,
            required_topology=topology if job.config_section is not None else None,
        )
        print(f"Postprocess config: {context.config_path}")
        print(f"Running {job.name} for {topology}")
        job.handler(
            context,
            topology,
            RunOptions(
                dry_run=args.dry_run,
                compile_only=args.compile_only,
                profile=args.profile,
                local=args.local,
                only=args.only,
                resume=args.resume,
                force=args.force,
                verbose=args.verbose,
                ready_only=args.ready_only,
                tables_only=args.tables_only,
                plots_only=args.plots_only,
                named_only=args.named_only,
                workers=args.workers,
                rebuild_cache=args.rebuild_cache,
                stage=args.stage,
                selections=tuple(args.selection) if args.selection else (),
            ),
        )
        return 0

    except (
        ConfigError,
        FileNotFoundError,
        RuntimeError,
        subprocess.CalledProcessError,
        ValueError,
    ) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
