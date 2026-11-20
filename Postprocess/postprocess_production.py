from __future__ import annotations

import json
from pathlib import Path
import subprocess

from postprocess_context import PostprocessContext
from postprocess_split import describe_split, run_split


BASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parent
CPP_DIR = BASE_DIR / "PostprocessingCpp"


def _run(command: list[str], *, cwd: Path | None = None, dry_run: bool = False) -> None:
    rendered = " ".join(repr(part) if " " in part else part for part in command)
    print(f"COMMAND: {rendered}")
    if not dry_run:
        subprocess.run(command, cwd=cwd, check=True)


def _compile_cpp(*, compile_only: bool = False) -> None:
    if compile_only:
        _run(["root", "-l", "-b", "-q", "Postprocessing.cpp+"], cwd=CPP_DIR)


def _merge(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    from merge_planner import build_merge_plan, execute_merge_plan, print_merge_plan

    execution = context.execution
    mode = "local" if options.local else "condor"
    jobs_dir = context.resolve_output_path(execution["condor_jobs_dir"]) / topology
    logs_dir = context.resolve_output_path(execution["condor_logs_dir"]) / topology
    setup = context.resolve_config_path(execution["hadd_setup"])
    # Dry-run is a real preflight: inventories, sizes, and ROOT headers are
    # checked exactly as they are for execution.
    plans = build_merge_plan(
        context, topology, options.only, validate_root=True,
        resume=options.resume, force=options.force,
    )
    print_merge_plan(
        plans,
        mode=mode,
        hadd_jobs=execution["hadd_jobs"],
        jobs_dir=jobs_dir,
        logs_dir=logs_dir,
        verbose=options.verbose,
    )
    if options.dry_run or options.compile_only:
        if any(plan.state.value == "ERROR" for plan in plans) and not options.ready_only:
            raise RuntimeError("merge preflight failed; no jobs were submitted")
        return
    if options.ready_only:
        incomplete = tuple(plan for plan in plans if plan.state.value == "ERROR")
        ready = tuple(plan for plan in plans if plan.state.value != "ERROR")
        if incomplete:
            print(
                "READY-ONLY: not submitting incomplete output(s): "
                + ", ".join(plan.output for plan in incomplete)
            )
        if not ready:
            print("READY-ONLY: no complete configured outputs are ready")
            return
        plans = ready
    execute_merge_plan(
        plans,
        mode=mode,
        hadd_jobs=execution["hadd_jobs"],
        jobs_dir=jobs_dir,
        logs_dir=logs_dir,
        setup=setup,
        request_memory=execution["request_memory"],
    )


def _pt_split(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    plan = describe_split(
        context,
        topology,
        options.only,
        resume=options.resume,
        force=options.force,
        inspect_existing=options.dry_run and options.resume,
        validation=options.validation,
    )
    print(json.dumps(plan, indent=2, sort_keys=True))
    if plan["missing_inputs"]:
        raise FileNotFoundError(
            "Configured make-inputs sources are missing: "
            + ", ".join(plan["missing_inputs"])
        )
    if plan["existing_outputs"] and not (options.resume or options.force):
        raise FileExistsError(
            "Configured make-inputs outputs already exist: "
            + ", ".join(plan["existing_outputs"])
            + "; use --resume to inspect/skip complete outputs or --force to rebuild"
        )
    if options.dry_run:
        return
    if options.compile_only:
        _compile_cpp(compile_only=True)
        return
    run_split(
        context,
        topology,
        options.only,
        resume=options.resume,
        force=options.force,
        workers=options.workers,
        validation=options.validation,
    )
    if topology == "zll" and options.only is None:
        from zll_shape_binning import rebin_zll_files

        split_directory = context.split_output_dir("zll")
        files = tuple(
            split_directory / name for name in context.split_files("zll")
        )
        report = rebin_zll_files(files)
        print(
            "Zll shared non-negative SV binning: "
            f"{report['parent_count']} parents, "
            f"{report['negative_input_bins']} negative source bins, "
            f"status={report['status']}"
        )
