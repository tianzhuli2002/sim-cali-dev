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
from postprocess_jobs import (
    PRODUCTION_JOBS,
    RunOptions,
    print_jobs,
    resolve_production_job,
    resolve_topology,
)


DEFAULT_CONFIG = BASE_DIR / "configs" / "postprocess.yml"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Merge FastFrames outputs and build fit inputs."
        )
    )
    parser.add_argument("job", nargs="?", help="Job name; use --list-jobs.")
    parser.add_argument("topology", nargs="?", help="ttbar or zll")
    parser.add_argument("--config", default=str(DEFAULT_CONFIG), help="Postprocess YAML configuration.")
    parser.add_argument(
        "--output-root",
        help="Override the configured output root for this run (useful for isolated production).",
    )
    parser.add_argument("--dry-run", action="store_true", help="Validate and print the resolved plan without running it.")
    parser.add_argument("--compile-only", action="store_true", help="Compile ROOT code for supported ROOT jobs only.")
    parser.add_argument("--local", action="store_true", help="Run merge locally instead of submitting Condor jobs.")
    parser.add_argument("--only", help="Process one exact configured ROOT filename.")
    parser.add_argument("--resume", action="store_true", help="Skip validated/existing outputs where supported.")
    parser.add_argument("--force", action="store_true", help="Replace existing outputs where supported.")
    parser.add_argument("--verbose", action="store_true", help="Print every resolved physical merge input.")
    parser.add_argument("--ready-only", action="store_true", help="Merge complete configured families and report incomplete ones.")
    parser.add_argument("--workers", type=int, default=1, help="Parallel make-inputs source files (default: 1).")
    parser.add_argument("--list-jobs", action="store_true", help="List supported jobs and exit.")
    parser.add_argument("--yields", help="map-templates: source of the flavour x pT x PCBT parent yields")
    parser.add_argument("--templates", help="map-templates: source of the conditional templates inside each parent")
    parser.add_argument("--fallback", choices=("yields",), help="ttbar map-templates: retain yield-owner templates for unsupported parents")
    parser.add_argument("--period", choices=("run3", "run2"), help="map-templates: run period (default: run3)")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    try:
        if args.list_jobs:
            if args.job or args.topology:
                raise ConfigError("--list-jobs does not accept JOB or TOPOLOGY")
            print_jobs(PRODUCTION_JOBS)
            return 0

        if not args.job or not args.topology:
            raise ConfigError("JOB and TOPOLOGY are required; use --list-jobs")

        job = resolve_production_job(args.job)
        topology = resolve_topology(args.topology)
        if args.workers < 1:
            raise ConfigError("--workers must be at least 1")
        if args.workers > 1 and job.name != "make-inputs":
            raise ConfigError("--workers > 1 is supported only by make-inputs")
        if topology not in job.topologies:
            raise ConfigError(
                f"job {job.name} is not supported for topology {topology}"
            )
        if args.compile_only and job.name != "make-inputs":
            raise ConfigError("--compile-only is supported only by make-inputs")
        if args.local and job.name != "merge":
            raise ConfigError("--local is only supported by merge")
        if args.verbose and job.name != "merge":
            raise ConfigError("--verbose is only supported by merge")
        if args.ready_only and job.name != "merge":
            raise ConfigError("--ready-only is only supported by merge")
        if job.name == "map-templates":
            if not args.yields or not args.templates:
                raise ConfigError("map-templates needs --yields and --templates")
            if args.yields == args.templates:
                raise ConfigError("map-templates requires different yield and template sources")
            if args.fallback and topology != "ttbar":
                raise ConfigError("--fallback applies only to map-templates ttbar")
        elif args.yields or args.templates or args.period or args.fallback:
            raise ConfigError("--yields, --templates, --period and --fallback apply only to map-templates")
        if args.only and job.name not in {"merge", "make-inputs"}:
            raise ConfigError(
                "--only is supported by merge and make-inputs"
            )
        if (args.resume or args.force) and job.name not in {"merge", "make-inputs", "map-templates"}:
            raise ConfigError(
                "--resume and --force are supported by merge, make-inputs and map-templates"
            )
        if args.resume and args.force:
            raise ConfigError("--resume and --force are mutually exclusive")

        context = load_context(
            args.config,
            required_job=job.config_section,
            required_topology=topology if job.config_section is not None else None,
            output_root_override=args.output_root,
        )
        print(f"Postprocess config: {context.config_path}")
        print(f"Running {job.name} for {topology}")
        job.handler(
            context,
            topology,
            RunOptions(
                dry_run=args.dry_run,
                compile_only=args.compile_only,
                local=args.local,
                only=args.only,
                resume=args.resume,
                force=args.force,
                verbose=args.verbose,
                ready_only=args.ready_only,
                workers=args.workers,
                yields=args.yields,
                templates=args.templates,
                period=args.period or "run3",
                fallback=args.fallback or "strict",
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
