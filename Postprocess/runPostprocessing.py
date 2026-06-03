from argparse import ArgumentParser
from pathlib import Path

from postprocess_jobs import (
    BASE_DIR,
    JobSpec,
    ERROR,
    print_jobs,
    parse_jobs,
    run_job_specs,
    run_python_action,
    run_root_macro,
)


def _merge_files(_params, dry_run, compile_only):
    def action():
        from PostprocessingPython import mergeFiles

        mergeFiles.main()

    run_python_action("PostprocessingPython.mergeFiles.main()", action, dry_run=dry_run, compile_only=compile_only)


def _flavour_fractions(_params, dry_run, compile_only):
    run_root_macro("RunFlavourFractions.cpp", dry_run=dry_run, compile_only=compile_only)


def _pt_splits(params, dry_run, compile_only):
    run_root_macro("RunPtSplit.cpp", f"({params[0]})", dry_run=dry_run, compile_only=compile_only)


def _sv_mass_per_flavour(_params, dry_run, compile_only):
    run_root_macro("RunSVMassPerFlavour.cpp", dry_run=dry_run, compile_only=compile_only)


def _make_plots(_params, dry_run, compile_only):
    def action():
        import os
        from PostprocessingPython.Plotter import createConfig

        cwd = Path.cwd()
        try:
            os.chdir(BASE_DIR / "PostprocessingPython" / "Plotter")
            createConfig.main()
            os.system("trex-fitter hwd pre_fit_variables.yaml")
        finally:
            os.chdir(cwd)

    run_python_action(
        "create Plotter config and run: trex-fitter hwd pre_fit_variables.yaml",
        action,
        dry_run=dry_run,
        compile_only=compile_only,
    )


def _check_outputs(params, dry_run, compile_only):
    def action():
        from PostprocessingPython import checkOuputs

        checkOuputs.main(params[0])

    run_python_action(
        f"PostprocessingPython.checkOuputs.main({params[0]!r})",
        action,
        dry_run=dry_run,
        compile_only=compile_only,
    )


def _per_flavour_hyper_b(_params, dry_run, compile_only):
    run_root_macro("RunPerFlavourHyPERB.cpp", dry_run=dry_run, compile_only=compile_only)


JOB_SPECS = {
    "1": JobSpec("1", "merge", "Merge output files.", _merge_files),
    "2": JobSpec("2", "flavour-fractions", "Produce the flavour fractions histograms.", _flavour_fractions),
    "3": JobSpec(
        "3",
        "pt-split",
        "Split output files in pT bins.",
        _pt_splits,
        min_params=1,
        max_params=1,
        parameter_help="CreateNewFiles->true/false",
    ),
    "4": JobSpec(
        "4",
        "sv-mass",
        "Produce the plots showing SV mass split by flavour for final selection.",
        _sv_mass_per_flavour,
    ),
    "5": JobSpec(
        "5",
        "plots",
        "Make plots (using TRexFitter) with the settings defined under PostprocessingPython/Plotter.",
        _make_plots,
    ),
    "6": JobSpec(
        "6",
        "check-outputs",
        "Check the outputs from condor jobs to see which samples are missing from the results directory.",
        _check_outputs,
        min_params=1,
        max_params=1,
        parameter_help="Path to the .root results",
    ),
    "7": JobSpec("7", "hyper-b", "Produce the per flavour plots for HyPER B regions.", _per_flavour_hyper_b),
}

TASK_ALIASES = {
    "merge": ("1", []),
    "flavour-fractions": ("2", []),
    "flavor-fractions": ("2", []),
    "pt-split": ("3", None),
    "sv-mass": ("4", []),
    "plots": ("5", []),
    "check-outputs": ("6", None),
    "hyper-b": ("7", []),
    "per-flavour": ("7", []),
}


def _jobs_from_task(task, write_new_files, check_path):
    if task not in TASK_ALIASES:
        raise SystemExit(ERROR(f"Unknown task {task!r}."))
    job_id, params = TASK_ALIASES[task]
    if params is None:
        if job_id == "3":
            params = [str(write_new_files).lower()]
        elif job_id == "6":
            if not check_path:
                raise SystemExit(ERROR("--task check-outputs requires --check-path"))
            params = [check_path]
    return {job_id: params}


def main():
    parser = ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--jobs",
        help=(
            "Comma-separated job numbers. Pass job parameters with hyphens, "
            "for example: 1,3-true,7"
        ),
        type=str,
    )
    group.add_argument("--task", choices=sorted(TASK_ALIASES), help="Named task alias; additive to --jobs.")
    group.add_argument("--print-jobs", help="Print available job numbers.", action="store_true")
    parser.add_argument("--write-new-files", default="true", choices=("true", "false"))
    parser.add_argument("--check-path", default="")
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing them.")
    parser.add_argument("--compile-only", action="store_true", help="Compile C++ ROOT helpers without running macros.")
    args = parser.parse_args()

    if args.print_jobs:
        print_jobs(JOB_SPECS)
        return

    if args.jobs:
        jobs_to_run = parse_jobs(args.jobs)
    elif args.task:
        jobs_to_run = _jobs_from_task(args.task, args.write_new_files, args.check_path)
    else:
        print(ERROR("No jobs to run."))
        print_jobs(JOB_SPECS)
        raise SystemExit(1)

    run_job_specs(JOB_SPECS, jobs_to_run, dry_run=args.dry_run, compile_only=args.compile_only)


if __name__ == "__main__":
    main()
