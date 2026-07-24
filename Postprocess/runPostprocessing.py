#!/usr/bin/env python3
"""Run one configured Postprocess job for one topology."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

from postprocess_context import ConfigError, load_context
from postprocess_jobs import RunOptions, print_jobs, resolve_job, resolve_topology


DEFAULT_CONFIG = Path(__file__).resolve().parent / "configs" / "postprocess.yml"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run one configured ttbar or Zll postprocessing job."
    )
    parser.add_argument("job", nargs="?", help="Job number or name. Use --list-jobs to inspect.")
    parser.add_argument("topology", nargs="?", help="ttbar or zll")
    parser.add_argument("--config", default=str(DEFAULT_CONFIG), help="Postprocess YAML configuration.")
    parser.add_argument("--dry-run", action="store_true", help="Print the resolved plan without running it.")
    parser.add_argument("--compile-only", action="store_true", help="Compile ROOT code for supported ROOT jobs only.")
    parser.add_argument("--profile", help="Configured comparison profile (job 8).")
    parser.add_argument("--local", action="store_true", help="Run job 1 locally instead of submitting Condor jobs.")
    parser.add_argument("--force", action="store_true", help="Explicitly allow a documented overwrite where supported.")
    parser.add_argument("--list-jobs", action="store_true", help="List supported jobs and exit.")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        context = load_context(args.config)
        if args.list_jobs:
            if args.job or args.topology:
                raise ConfigError("--list-jobs does not accept JOB or TOPOLOGY")
            print_jobs(context)
            return 0
        if not args.job or not args.topology:
            raise ConfigError("JOB and TOPOLOGY are required; use --list-jobs")
        job = resolve_job(args.job)
        topology = resolve_topology(args.topology)
        if topology not in job.topologies:
            raise ConfigError(f"job {job.number} ({job.name}) is not supported for topology {topology}")
        if args.profile and job.number != "8":
            raise ConfigError("--profile is only supported by job 8 (alt-nom-plots)")
        if args.local and job.number != "1":
            raise ConfigError("--local is only supported by job 1 (merge)")
        print(f"Postprocess config: {context.config_path}")
        print(f"Running job {job.number} ({job.name}) for topology {topology}")
        job.handler(context, topology, RunOptions(
            dry_run=args.dry_run,
            compile_only=args.compile_only,
            profile=args.profile,
            local=args.local,
            force=args.force,
        ))
        return 0
    except (ConfigError, FileNotFoundError, RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
