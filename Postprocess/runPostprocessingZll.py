from argparse import ArgumentParser
from pathlib import Path

from postprocess_config import list_configured_jobs, run_configured_postprocessing
from postprocess_jobs import (
    BASE_DIR,
    JobSpec,
    ERROR,
    print_jobs,
    parse_jobs,
    run_job_specs,
    run_python_action,
    run_python_script,
    run_root_macro,
)


def _zll_split_args(params):
    call_args = f"({params[0]}"
    if len(params) > 1:
        edges = params[1].replace(";", ",").replace(":", ",")
        call_args += f',"{edges}"'
    return call_args + ")"


def _zll_bool_args(params):
    return f"({params[0]})"


def _merge_files(_params, dry_run, compile_only):
    def action():
        from PostprocessingPython import mergeFilesZll

        mergeFilesZll.main()

    run_python_action("PostprocessingPython.mergeFilesZll.main()", action, dry_run=dry_run, compile_only=compile_only)


def _flavour_fractions(_params, dry_run, compile_only):
    run_root_macro("RunFlavourFractionsZll.cpp", dry_run=dry_run, compile_only=compile_only)


def _pt_splits(params, dry_run, compile_only):
    run_root_macro("RunPtSplitZll.cpp", _zll_bool_args(params), dry_run=dry_run, compile_only=compile_only)


def _pt_eta_splits(params, dry_run, compile_only):
    run_root_macro("RunPtEtaSplitZll.cpp", _zll_split_args(params), dry_run=dry_run, compile_only=compile_only)


def _sv_mass_per_flavour(_params, dry_run, compile_only):
    run_root_macro("RunSVMassPerFlavourZll.cpp", dry_run=dry_run, compile_only=compile_only)


def _per_flavour(_params, dry_run, compile_only):
    run_root_macro("RunPerFlavourZll.cpp", dry_run=dry_run, compile_only=compile_only)


def _make_plots(_params, dry_run, compile_only):
    def action():
        import os
        from PostprocessingPython.PlotterZll import createConfigZll

        cwd = Path.cwd()
        try:
            os.chdir(BASE_DIR / "PostprocessingPython" / "PlotterZll")
            createConfigZll.main()
            os.system("trex-fitter hwd pre_fit_variables.yaml")
        finally:
            os.chdir(cwd)

    run_python_action(
        "create PlotterZll config and run: trex-fitter hwd pre_fit_variables.yaml",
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


def _alt_nom_plots(params, dry_run, compile_only):
    nominal, alt, hist, output = params
    run_python_script(
        "PostprocessingPython/plot_alt_nom.py",
        ["--nominal", nominal, "--alt", alt, "--hist", hist, "--output", output],
        dry_run=dry_run,
        compile_only=compile_only,
    )


def _flavour_yields_by_pt_variable(params, dry_run, compile_only):
    nominal, alt, outdir, yvar, channel = params
    run_python_script(
        "PostprocessingPython/plot_flavour_yields_by_pt_and_variable.py",
        ["--nominal", nominal, "--alt", alt, "--outdir", outdir, "--yvar", yvar, "--channel", channel],
        dry_run=dry_run,
        compile_only=compile_only,
    )


JOB_SPECS = {
    "1": JobSpec("1", "merge", "Merge output files.", _merge_files, kind="python", scope="Zll"),
    "2": JobSpec("2", "flavour-fractions", "Produce the flavour fractions histograms.", _flavour_fractions, kind="root", scope="Zll"),
    "3": JobSpec(
        "3",
        "pt-split",
        "Run the existing non-configurable Zll pT split.",
        _pt_splits,
        min_params=1,
        max_params=1,
        parameter_help="CreateNewFiles->true/false",
        kind="root",
        scope="Zll",
    ),
    "4": JobSpec(
        "4",
        "sv-mass",
        "Produce the plots showing SV mass split by flavour for final selection.",
        _sv_mass_per_flavour,
        kind="root",
        scope="Zll",
    ),
    "5": JobSpec(
        "5",
        "plots",
        "Make plots (using TRexFitter) with the settings defined under PostprocessingPython/PlotterZll.",
        _make_plots,
        kind="python",
        scope="Zll",
    ),
    "6": JobSpec(
        "6",
        "check-outputs",
        "Check the outputs from condor jobs to see which samples are missing from the results directory.",
        _check_outputs,
        min_params=1,
        max_params=1,
        parameter_help="Path to the .root results",
        kind="python",
        scope="shared",
    ),
    "7": JobSpec(
        "7",
        "pt-eta-split",
        "Split output files in pT x eta bins.",
        _pt_eta_splits,
        min_params=1,
        max_params=2,
        parameter_help="CreateNewFiles->true/false, optional PtEdges using ':' or ';'",
        kind="root",
        scope="Zll",
    ),
    "8": JobSpec(
        "8",
        "zll-per-flavour-variable-vs-svmass",
        "Produce per-flavour Zll variable plots, including SV mass.",
        _per_flavour,
        aliases=("zll-per-flavour-var-svmass", "zll-per-flavour", "per-flavour"),
        kind="root",
        scope="Zll",
    ),
    "10": JobSpec(
        "10",
        "zll-alt-nom-plots",
        "Compare one nominal Zll histogram with one alternative histogram.",
        _alt_nom_plots,
        min_params=4,
        max_params=4,
        parameter_help="nominal.root-alt.root-histogram_path-output.png",
        aliases=("plot-alt-nom-zll", "alt-nom-plots"),
        kind="python",
        scope="Zll",
    ),
    "11": JobSpec(
        "11",
        "zll-flavour-yields-by-pt-and-variable",
        "Plot Zll flavour yields in leading-jet pT, optionally sliced by another variable.",
        _flavour_yields_by_pt_variable,
        min_params=5,
        max_params=5,
        parameter_help="nominal.root-alt.root-output_dir-yvar-channel",
        aliases=("flavour-yields-by-variable", "flavour-yield-plots"),
        kind="python",
        scope="Zll",
    ),
}

TASK_ALIASES = {
    "merge": ("1", []),
    "flavour-fractions": ("2", []),
    "flavor-fractions": ("2", []),
    "pt-split": ("3", None),
    "sv-mass": ("4", []),
    "plots": ("5", []),
    "check-outputs": ("6", None),
    "pt-eta-split": ("7", None),
    "zll-per-flavour-variable-vs-svmass": ("8", []),
    "zll-per-flavour-var-svmass": ("8", []),
    "zll-per-flavour": ("8", []),
    "per-flavour": ("8", []),
    "zll-alt-nom-plots": ("10", None),
    "plot-alt-nom-zll": ("10", None),
    "alt-nom-plots": ("10", None),
    "zll-flavour-yields-by-pt-and-variable": ("11", None),
    "flavour-yields-by-variable": ("11", None),
    "flavour-yield-plots": ("11", None),
}


def _alt_nom_params(args):
    return [args.plot_nominal, args.plot_alt, args.plot_hist, args.plot_output]


def _flavour_yield_params(args):
    return [args.plot_nominal, args.plot_alt, args.plot_outdir, args.plot_yvar, args.plot_channel]


def _jobs_from_task(task, write_new_files, pt_edges, check_path, args):
    if task not in TASK_ALIASES:
        raise SystemExit(ERROR(f"Unknown task {task!r}."))
    job_id, params = TASK_ALIASES[task]
    if params is None:
        if job_id in {"3", "7"}:
            params = [str(write_new_files).lower()]
            if pt_edges and job_id == "7":
                params.append(pt_edges)
        elif job_id == "6":
            if not check_path:
                raise SystemExit(ERROR("--task check-outputs requires --check-path"))
            params = [check_path]
        elif job_id == "10":
            params = _alt_nom_params(args)
            if any(not value for value in params) and not args.dry_run:
                raise SystemExit(
                    ERROR("--task zll-alt-nom-plots requires --plot-nominal, --plot-alt, --plot-hist, and --plot-output")
                )
            params = [value or placeholder for value, placeholder in zip(
                params,
                ["NOMINAL.root", "ALTERNATIVE.root", "NOSYS/region/hist", "zll_alt_nom.png"],
            )]
        elif job_id == "11":
            params = _flavour_yield_params(args)
            if any(not value for value in params[:3]) and not args.dry_run:
                raise SystemExit(
                    ERROR("--task zll-flavour-yields-by-pt-and-variable requires --plot-nominal, --plot-alt, and --plot-outdir")
                )
            params = [value or placeholder for value, placeholder in zip(
                params,
                ["NOMINAL.root", "ALTERNATIVE.root", "zll_flavour_yields", "jet1_eta", "inclusive"],
            )]
    return {job_id: params}


def main():
    parser = ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--jobs",
        help=(
            "Comma-separated job numbers. Pass job parameters with hyphens, "
            "for example: 1,3-true,7-true-20:40:60"
        ),
        type=str,
    )
    group.add_argument("--task", choices=sorted(TASK_ALIASES), help="Named task alias for one wrapper job.")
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
    parser.add_argument("--plot-output", default="", help="Output image path for alt/nom plotting tasks.")
    parser.add_argument("--plot-outdir", default="", help="Output directory for multi-plot tasks.")
    parser.add_argument("--plot-yvar", default="jet1_eta", choices=["jet1_eta", "pTZ", "mll", "deltaR_ll", "nJets", "none"])
    parser.add_argument("--plot-channel", default="inclusive", choices=["inclusive", "ee", "mumu"])
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing them.")
    parser.add_argument("--compile-only", action="store_true", help="Compile C++ ROOT helpers without running macros.")
    args = parser.parse_args()

    if args.config:
        if args.list:
            list_configured_jobs(args.config, __file__)
            return
        run_configured_postprocessing(
            args.config,
            __file__,
            dry_run=args.dry_run,
            job_name=args.job or None,
        )
        return

    if args.print_jobs:
        print_jobs(JOB_SPECS)
        return

    if args.jobs:
        jobs_to_run = parse_jobs(args.jobs)
    elif args.task:
        jobs_to_run = _jobs_from_task(args.task, args.write_new_files, args.pt_edges, args.check_path, args)
    else:
        print(ERROR("No jobs to run."))
        print_jobs(JOB_SPECS)
        raise SystemExit(1)

    run_job_specs(JOB_SPECS, jobs_to_run, dry_run=args.dry_run, compile_only=args.compile_only)


if __name__ == "__main__":
    main()
