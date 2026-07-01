from pathlib import Path

from postprocess_jobs import (
    BASE_DIR,
    JobSpec,
    ERROR,
    run_python_action,
    run_python_script,
    run_root_macro,
)
from postprocess_wrapper import WrapperDefinition, run_wrapper_main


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


def _per_flavour_variable_vs_svmass(_params, dry_run, compile_only):
    run_root_macro("RunPerFlavourHyPERB.cpp", dry_run=dry_run, compile_only=compile_only)


def _alt_nom_plots(params, dry_run, compile_only):
    nominal, alt, hist, output = params
    run_python_script(
        "PostprocessingPython/plot_alt_nom.py",
        ["--nominal", nominal, "--alt", alt, "--hist", hist, "--output", output],
        dry_run=dry_run,
        compile_only=compile_only,
    )


JOB_SPECS = {
    "1": JobSpec("1", "merge", "Merge output files.", _merge_files, kind="python", scope="ttbarSL"),
    "2": JobSpec("2", "flavour-fractions", "Produce the flavour fractions histograms.", _flavour_fractions, kind="root", scope="ttbarSL"),
    "3": JobSpec(
        "3",
        "pt-split",
        "Split output files in pT bins.",
        _pt_splits,
        min_params=1,
        max_params=1,
        parameter_help="CreateNewFiles->true/false",
        kind="root",
        scope="ttbarSL",
    ),
    "4": JobSpec(
        "4",
        "sv-mass",
        "Produce the plots showing SV mass split by flavour for final selection.",
        _sv_mass_per_flavour,
        kind="root",
        scope="ttbarSL",
    ),
    "5": JobSpec(
        "5",
        "plots",
        "Make plots (using TRexFitter) with the settings defined under PostprocessingPython/Plotter.",
        _make_plots,
        kind="python",
        scope="ttbarSL",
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
        "per-flavour-variable-vs-svmass",
        "Plot per-flavour variables, including SV mass, in the ttbarSL HyPER B regions.",
        _per_flavour_variable_vs_svmass,
        aliases=("per-flavour-var-svmass", "hyper-b", "per-flavour"),
        kind="root",
        scope="ttbarSL",
    ),
    "8": JobSpec(
        "8",
        "alt-nom-plots",
        "Compare one nominal ttbarSL histogram with one alternative histogram.",
        _alt_nom_plots,
        min_params=4,
        max_params=4,
        parameter_help="nominal.root-alt.root-histogram_path-output.png",
        aliases=("plot-alt-nom", "ttbar-alt-nom-plots"),
        kind="python",
        scope="ttbarSL",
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
    "per-flavour-variable-vs-svmass": ("7", []),
    "per-flavour-var-svmass": ("7", []),
    "hyper-b": ("7", []),
    "per-flavour": ("7", []),
    "alt-nom-plots": ("8", None),
    "plot-alt-nom": ("8", None),
    "ttbar-alt-nom-plots": ("8", None),
}


def _plot_params(args):
    return [args.plot_nominal, args.plot_alt, args.plot_hist, args.plot_output]


def _jobs_from_task(args):
    task = args.task
    if task not in TASK_ALIASES:
        raise SystemExit(ERROR(f"Unknown task {task!r}."))
    job_id, params = TASK_ALIASES[task]
    if params is None:
        if job_id == "3":
            params = [str(args.write_new_files).lower()]
        elif job_id == "6":
            if not args.check_path:
                raise SystemExit(ERROR("--task check-outputs requires --check-path"))
            params = [args.check_path]
        elif job_id == "8":
            params = _plot_params(args)
            if any(not value for value in params) and not args.dry_run:
                raise SystemExit(
                    ERROR("--task alt-nom-plots requires --plot-nominal, --plot-alt, --plot-hist, and --plot-output")
                )
            params = [value or placeholder for value, placeholder in zip(
                params,
                ["NOMINAL.root", "ALTERNATIVE.root", "NOSYS/region/hist", "alt_nom.png"],
            )]
    return {job_id: params}


def main():
    run_wrapper_main(
        __file__,
        WrapperDefinition(
            job_specs=JOB_SPECS,
            task_aliases=TASK_ALIASES,
            task_resolver=_jobs_from_task,
            jobs_help_example="1,3-true,7",
        ),
    )


if __name__ == "__main__":
    main()
