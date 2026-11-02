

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
            "Merge FastFrames output, build fit inputs, or validate products."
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
    parser.add_argument("--stage", choices=("merged", "inputs"), help="check: validate merged or final input files.")
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help=(
            "Bounded source-file workers for make-inputs or "
            "check --stage inputs (default: 1)."
        ),
    )
    parser.add_argument(
        "--validation",
        choices=("full", "quick", "none"),
        default="full",
        help=(
            "make-inputs validation policy: full performs independent source "
            "closure, quick checks the generated ROOT structure in the generation "
            "worker, none skips validation before publication (default: full)."
        ),
    )
    parser.add_argument("--list-jobs", action="store_true", help="List supported jobs and exit.")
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
        workers_allowed = (
            job.name == "make-inputs"
            or (
                job.name == "check"
                and args.stage in {None, "inputs"}
            )
        )
        if args.workers > 1 and not workers_allowed:
            raise ConfigError(
                "--workers > 1 is supported by make-inputs and "
                "check --stage inputs"
            )
        if args.validation != "full" and job.name != "make-inputs":
            raise ConfigError("--validation is supported only by make-inputs")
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
        if args.only and job.name not in {"merge", "make-inputs", "map-templates"}:
            raise ConfigError(
                "--only is supported by merge and make-inputs"
            )
        if (args.resume or args.force) and job.name not in {"merge", "make-inputs", "map-templates"}:
            raise ConfigError(
                "--resume and --force are supported by merge and make-inputs"
            )
        if args.resume and job.name == "map-templates":
            raise ConfigError("map-templates does not support --resume; use --force to replace an existing mapped product")
        if args.resume and args.force:
            raise ConfigError("--resume and --force are mutually exclusive")
        if args.stage and job.name != "check":
            raise ConfigError("--stage is supported by check")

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
                stage=args.stage,
                workers=args.workers,
                validation=args.validation,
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
