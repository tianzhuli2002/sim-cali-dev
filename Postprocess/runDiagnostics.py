#!/usr/bin/env python3
"""Input diagnostics of the Postprocess input collection, as configured in configs/diagnostics.yml.

    runDiagnostics.py [--config YAML] [--plots NAME] [--family F] [--redraw] [--dry-run]   (see --help)
    runDiagnostics.py <study> <topology> [--config YAML]                                    (see --list-jobs)

The first form runs the plot requests of the YAML (diagnostics/inputs.py); the second one study of its `studies`
section on the merged files.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

BASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from production.context import ConfigError
from production.jobs import RunOptions, print_jobs, resolve_topology
from diagnostics.studies import STUDIES, resolve_study
from selection_catalogue import ZLL_PCBT_BY_LABEL

DIAGNOSTICS_CONFIG = BASE_DIR / "configs" / "diagnostics.yml"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run one study of the `studies` section of a diagnostics YAML.")
    parser.add_argument("job", nargs="?", help="study name; use --list-jobs")
    parser.add_argument("topology", nargs="?", help="ttbar or zll")
    parser.add_argument("--config", default=str(DIAGNOSTICS_CONFIG), help="diagnostics YAML")
    parser.add_argument("--output-root", type=Path, help="write below this directory instead of output_root")
    parser.add_argument("--inputs", type=Path, help="read this input collection instead of the configured one")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--tables-only", action="store_true")
    parser.add_argument("--plots-only", action="store_true")
    parser.add_argument("--named-only", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--rebuild-cache", action="store_true")
    parser.add_argument("--selection", action="append", choices=("Base", "WAnti90", *ZLL_PCBT_BY_LABEL),
                        help="probe-diagnostics selection; repeat as needed.")
    parser.add_argument("--list-jobs", action="store_true")
    return parser


def run_study(argv: list[str]) -> int:
    from diagnostics.inputs import ConfigError as DiagnosticsConfigError, study_context

    args = build_parser().parse_args(argv)
    try:
        if args.list_jobs:
            print_jobs(STUDIES)
            return 0
        if not args.job or not args.topology:
            raise ConfigError("JOB and TOPOLOGY are required; use --list-jobs")
        job = resolve_study(args.job)
        topology = resolve_topology(args.topology)
        if topology not in job.topologies:
            raise ConfigError(f"study {job.name} is not supported for topology {topology}")
        if args.workers < 1:
            raise ConfigError("--workers must be a positive integer")
        b_options = args.tables_only or args.plots_only or args.named_only or args.rebuild_cache or args.workers != 1
        if b_options and job.name != "b-enh-diagnostics":
            raise ConfigError("--tables-only, --plots-only, --named-only, --workers and --rebuild-cache are "
                              "supported by b-enh-diagnostics")
        if args.plots_only and (args.tables_only or args.named_only or args.rebuild_cache):
            raise ConfigError("--plots-only excludes --tables-only, --named-only and --rebuild-cache")
        if args.selection and job.name != "probe-diagnostics":
            raise ConfigError("--selection is supported by probe-diagnostics")
        context = study_context(args.config, job.config_section, topology, output_root=args.output_root,
                                inputs=args.inputs)
        print(f"Diagnostics config: {args.config}\nRunning study {job.name} for {topology}")
        job.handler(context, topology, RunOptions(
            dry_run=args.dry_run, tables_only=args.tables_only, plots_only=args.plots_only,
            named_only=args.named_only, workers=args.workers, rebuild_cache=args.rebuild_cache,
            selections=tuple(args.selection) if args.selection else ()))
        return 0
    except (ConfigError, DiagnosticsConfigError, FileNotFoundError, FileExistsError, RuntimeError,
            subprocess.CalledProcessError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv and (argv[0] == "--list-jobs" or not argv[0].startswith("-")):
        return run_study(argv)
    from diagnostics.inputs import main as configured

    return configured(argv, DIAGNOSTICS_CONFIG)


if __name__ == "__main__":
    raise SystemExit(main())
