from __future__ import annotations

from argparse import ArgumentParser
from dataclasses import dataclass
from typing import Callable

from postprocess_config import list_configured_jobs, run_configured_postprocessing
from postprocess_jobs import ERROR, JobSpec, parse_jobs, print_jobs, run_job_specs


@dataclass(frozen=True)
class WrapperDefinition:
    job_specs: dict[str, JobSpec]
    task_aliases: dict[str, tuple[str, list[str] | None]]
    task_resolver: Callable
    jobs_help_example: str = "1,3-true,7"
    plot_yvar_choices: tuple[str, ...] | None = None
    plot_channel_choices: tuple[str, ...] | None = None


def build_common_parser(definition: WrapperDefinition) -> ArgumentParser:
    parser = ArgumentParser()

    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--jobs",
        help=(
            "Comma-separated job numbers. Pass job parameters with hyphens, "
            f"for example: {definition.jobs_help_example}"
        ),
        type=str,
    )
    group.add_argument("--task", choices=sorted(definition.task_aliases), help="Named task alias for one wrapper job.")
    group.add_argument("--print-jobs", help="Print available job numbers.", action="store_true")

    parser.add_argument("--config", default="", help="Postprocessing-only YAML config.")
    parser.add_argument("--job", default="", help="Configured postprocessing job name.")
    parser.add_argument("--list", action="store_true", help="List configured jobs for this wrapper.")

    parser.add_argument("--write-new-files", default="true", choices=("true", "false"))
    parser.add_argument("--pt-edges", default="")
    parser.add_argument("--check-path", default="")

    parser.add_argument("--plot-nominal", default="", help="Nominal ROOT file for plotting tasks.")
    parser.add_argument("--plot-alt", default="", help="Alternative ROOT file for plotting tasks.")
    parser.add_argument("--plot-hist", default="", help="Histogram path for alt/nom plotting tasks.")
    parser.add_argument("--plot-output", default="", help="Output image path for plotting tasks.")
    parser.add_argument("--plot-outdir", default="", help="Output directory for multi-plot tasks.")
    parser.add_argument("--plot-yvar", default="jet1_eta", choices=definition.plot_yvar_choices)
    parser.add_argument("--plot-channel", default="inclusive", choices=definition.plot_channel_choices)

    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing them.")
    parser.add_argument("--compile-only", action="store_true", help="Compile C++ ROOT helpers without running macros.")

    return parser


def run_wrapper_main(wrapper_file: str, definition: WrapperDefinition) -> None:
    parser = build_common_parser(definition)
    args = parser.parse_args()

    if args.config:
        if args.list:
            list_configured_jobs(args.config, wrapper_file)
            return

        run_configured_postprocessing(
            args.config,
            wrapper_file,
            dry_run=args.dry_run,
            job_name=args.job or None,
        )
        return

    if args.print_jobs:
        print_jobs(definition.job_specs)
        return

    if args.jobs:
        jobs_to_run = parse_jobs(args.jobs)
    elif args.task:
        jobs_to_run = definition.task_resolver(args)
    else:
        print(ERROR("No jobs to run."))
        print_jobs(definition.job_specs)
        raise SystemExit(1)

    run_job_specs(
        definition.job_specs,
        jobs_to_run,
        dry_run=args.dry_run,
        compile_only=args.compile_only,
    )
