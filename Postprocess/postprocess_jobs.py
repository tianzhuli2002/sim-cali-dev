from __future__ import annotations

from dataclasses import dataclass
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Callable

from postprocess_context import ConfigError, PostprocessContext
from postprocess_split import describe_split, run_split


BASE_DIR = Path(__file__).resolve().parent
CPP_DIR = BASE_DIR / "PostprocessingCpp"


@dataclass(frozen=True)
class JobSpec:
    number: str
    name: str
    description: str
    topologies: frozenset[str]
    handler: Callable[[PostprocessContext, str, "RunOptions"], None]


@dataclass(frozen=True)
class RunOptions:
    dry_run: bool = False
    compile_only: bool = False
    profile: str | None = None
    local: bool = False
    force: bool = False


def _require_file(path: Path, label: str) -> None:
    if not path.is_file():
        raise FileNotFoundError(f"Configured {label} does not exist: {path}")


def _run(command: list[str], *, cwd: Path | None = None, dry_run: bool = False) -> None:
    rendered = " ".join(repr(part) if " " in part else part for part in command)
    print(f"COMMAND: {rendered}")
    if not dry_run:
        subprocess.run(command, cwd=cwd, check=True)


def _root() -> object:
    try:
        import ROOT  # type: ignore
    except ImportError as exc:
        raise RuntimeError("PyROOT is required for this Postprocess job") from exc
    return ROOT


def _compile_cpp(*, compile_only: bool = False) -> None:
    if compile_only:
        _run(["root", "-l", "-b", "-q", "Postprocessing.cpp+"], cwd=CPP_DIR)


def _postprocess(ROOT: object, context: PostprocessContext, output_subdir: str = "plots") -> object:
    source = CPP_DIR / "Postprocessing.cpp"
    if ROOT.gSystem.CompileMacro(str(source), "k") == 0:
        raise RuntimeError(f"Failed to compile {source}")
    return ROOT.Postprocess(str(context.results_dir), "all", output_subdir)


def _string_vector(ROOT: object, values: list[str]) -> object:
    vector = ROOT.std.vector("string")()
    for value in values:
        vector.push_back(value)
    return vector


def _merge(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    mode = "local" if options.local else "condor"
    raw = context.raw_input(topology)
    target = context.results_dir
    plan = {
        "mode": mode,
        "source_dir": str(raw),
        "target_dir": str(target),
        "jobs_dir": str(context.path_setting("condor_jobs_dir") / topology),
        "logs_dir": str(context.path_setting("condor_logs_dir") / topology),
    }
    print(json.dumps(plan, indent=2, sort_keys=True))
    if options.dry_run or options.compile_only:
        return
    _require_file(context.path_setting("hadd_setup"), "hadd setup script")
    if topology == "ttbar":
        from PostprocessingPython import mergeFiles as module
    else:
        from PostprocessingPython import mergeFilesZll as module
    common = {
        "source_dir": str(raw),
        "target_dir": str(target),
        "jobs_dir": str(context.path_setting("condor_jobs_dir") / topology),
        "logs_dir": str(context.path_setting("condor_logs_dir") / topology),
        "setup_src": str(context.path_setting("hadd_setup")),
        "hadd_j": context.data["execution"]["hadd_jobs"],
        "dry_run": False,
        "merge_mode": mode,
    }
    if topology == "ttbar":
        module.main(skip_missing=False, **common)
    else:
        module.main(**common)


def _flavour_fractions(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("flavour_fractions", topology)
    source = context.resolve_merged_file(settings["input_file"])
    output = context.resolve_result_path(settings["output_root"])
    plot_dir = context.resolve_result_path(settings["output_dir"])
    print(json.dumps({"input": str(source), "output_root": str(output), "output_dir": str(plot_dir)}, indent=2))
    if options.dry_run or options.compile_only:
        return
    _require_file(source, "flavour-fraction input")
    output.parent.mkdir(parents=True, exist_ok=True)
    ROOT = _root()
    process = _postprocess(ROOT, context)
    # The calculation writes FlavourFractions.root by design. Move only after a successful calculation.
    work_dir = output.parent / f".{output.stem}.tmp-{os.getpid()}"
    work_dir.mkdir(exist_ok=False)
    try:
        work_output = work_dir / "FlavourFractions.root"
        previous = Path.cwd()
        os.chdir(work_dir)
        try:
            if topology == "ttbar":
                for channel in ("Electron_basic_final_HyPER_B", "Muon_basic_final_HyPER_B"):
                    if not process.calculateTtbarCategoryFlavourFractions(str(source.name), channel):
                        raise RuntimeError(
                            f"ttbar flavour-fraction calculation failed for {channel} in {source}"
                        )
            else:
                process.calculateFlavourFractionsZll(
                    str(source.name), "Zll_basic_final", _string_vector(ROOT, ["jet1"])
                )
        finally:
            os.chdir(previous)
        _require_file(work_output, "flavour-fraction output")
        os.replace(work_output, output)
    finally:
        if work_dir.exists():
            shutil.rmtree(work_dir)
    _run([sys.executable, str(BASE_DIR / "PostprocessingPython" / "plot_flavour_fractions.py"),
          "--input", str(output), "--output-dir", str(plot_dir), "--all"], dry_run=False)


def _pt_split(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    plan = describe_split(context, topology)
    print(json.dumps(plan, indent=2, sort_keys=True))
    if options.dry_run:
        return
    if options.compile_only:
        _compile_cpp(compile_only=True)
        return
    run_split(context, topology)


def _sv_mass(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("sv_mass", topology)
    source = context.resolve_merged_file(settings["input_file"])
    output = context.resolve_result_path(settings["output_dir"])
    print(json.dumps({"input": str(source), "output_dir": str(output)}, indent=2))
    if options.dry_run:
        return
    _require_file(source, "SV-mass input")
    if options.compile_only:
        _compile_cpp(compile_only=True)
        return
    output.mkdir(parents=True, exist_ok=True)
    before = _output_snapshot(output)
    ROOT = _root()
    process = _postprocess(ROOT, context)
    previous = Path.cwd()
    try:
        # The maintained ttbar implementation writes relative image names.  The
        # Zll implementation likewise uses its documented relative plot tree
        # when no output-subdirectory environment override is present.
        os.chdir(output)
        if topology == "ttbar":
            process.produceSVMassPerFlavourPlots(source.name)
            process.produceSVMassPerFlavourSuperPlot(source.name)
        else:
            process.produceSVMassPerFlavourPlotsZll(source.name, True, 1, 0, 10)
    finally:
        os.chdir(previous)
    produced = _new_output_files(output, before, {".png"})
    if not produced:
        raise RuntimeError(f"SV-mass job produced no new maintained PNG output under {output}")


def _plots(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("plots", topology)
    input_dir = context.resolve_result_path(settings["input_dir"])
    work_dir = context.resolve_result_path(settings["working_dir"])
    template = context.repo_root / settings["config_template"]
    output_dir = context.resolve_result_path(settings["output_dir"])
    plan = {"input_dir": str(input_dir), "working_dir": str(work_dir), "template": str(template), "output_dir": str(output_dir)}
    if topology == "zll":
        plan["required_extracted_files"] = [str(input_dir / value) for value in settings["extracted_flavour_files"].values()]
    print(json.dumps(plan, indent=2))
    if options.dry_run or options.compile_only:
        return
    _require_file(template, "TREx plotting template")
    if topology == "zll":
        missing = [str(input_dir / value) for value in settings["extracted_flavour_files"].values() if not (input_dir / value).is_file()]
        if missing:
            command = settings["extract_command"]
            raise FileNotFoundError("Missing Zll extracted l/c/b files:\n  " + "\n  ".join(missing) + f"\nCreate them manually with: {command}")
    work_dir.mkdir(parents=True, exist_ok=True)
    generated = work_dir / template.name
    shutil.copy2(template, generated)
    if topology == "ttbar":
        from PostprocessingPython.Plotter import createConfig as config_creator
    else:
        from PostprocessingPython.PlotterZll import createConfigZll as config_creator

    previous = Path.cwd()
    try:
        os.chdir(work_dir)
        config_creator.main()
    finally:
        os.chdir(previous)

    for filename in ("Regions.txt", "Variables.txt", "NormFactors.txt"):
        _require_file(work_dir / filename, f"generated TREx {filename}")

    _run(
        [*context.data["execution"]["trex_command"], str(generated)],
        cwd=work_dir,
    )


def _check_outputs(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("check_outputs", topology)
    directory = context.resolve_result_path(settings["directory"])
    expected = context.sample_files(topology)
    optional = context.sample_files(topology, optional=True)
    print(json.dumps({"directory": str(directory), "required": list(expected), "optional": list(optional)}, indent=2))
    if options.dry_run or options.compile_only:
        return
    from PostprocessingPython.check_outputs import check_outputs
    check_outputs(directory, expected, optional)


def _per_flavour(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("per_flavour", topology)
    source = context.resolve_merged_file(settings["input_file"])
    output = context.resolve_result_path(settings["output_dir"])
    print(json.dumps({"input": str(source), "output_dir": str(output)}, indent=2))
    if options.dry_run:
        return
    _require_file(source, "per-flavour input")
    if options.compile_only:
        _compile_cpp(compile_only=True)
        return
    output.mkdir(parents=True, exist_ok=True)
    before = _output_snapshot(output)
    if topology == "ttbar":
        # Keep the established HyPER-B suite. The exact source is validated above.
        macro = CPP_DIR / "RunPerFlavourHyPERB.cpp"
        function_name = "RunPerFlavourHyPERB"
    else:
        macro = CPP_DIR / "RunPerFlavourZll.cpp"
        function_name = "RunPerFlavourZll"
    ROOT = _root()
    _postprocess(ROOT, context)
    if ROOT.gSystem.CompileMacro(str(macro), "k") == 0:
        raise RuntimeError(f"Failed to compile {macro}")
    function = getattr(ROOT, function_name)
    previous = Path.cwd()
    os.chdir(output)
    try:
        status = int(function(str(context.results_dir), source.name))
    finally:
        os.chdir(previous)
    if status != 0:
        raise RuntimeError(f"{function_name} failed with status {status} for {source}")
    produced = _new_output_files(output, before, {".png", ".pdf", ".csv"})
    if not any(path.suffix.lower() in {".png", ".pdf"} for path in produced):
        raise RuntimeError(f"Per-flavour job produced no new image output under {output}")


def _output_snapshot(directory: Path) -> dict[Path, tuple[int, int]]:
    """Return size/mtime metadata so pre-existing output cannot satisfy a job."""
    return {
        path.relative_to(directory): (stat.st_size, stat.st_mtime_ns)
        for path in directory.rglob("*")
        if path.is_file()
        for stat in (path.stat(),)
    }


def _new_output_files(
    directory: Path, before: dict[Path, tuple[int, int]], extensions: set[str]
) -> list[Path]:
    produced = []
    for path in directory.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in extensions:
            continue
        relative = path.relative_to(directory)
        metadata = (path.stat().st_size, path.stat().st_mtime_ns)
        if before.get(relative) != metadata:
            produced.append(path)
    return produced


def _alt_nom(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    profiles = context.job_settings("alt_nom_plots", topology)
    profile = options.profile or "default"
    if profile not in profiles:
        raise ConfigError(f"jobs.alt_nom_plots.{topology}.{profile}: unknown profile")
    settings = profiles[profile]
    nominal = context.resolve_result_path(settings["nominal"])
    alternative = context.resolve_result_path(settings["alternative"])
    output = context.resolve_result_path(settings["output"])
    print(json.dumps({"profile": profile, "nominal": str(nominal), "alternative": str(alternative), "histogram": settings["histogram"], "output": str(output)}, indent=2))
    if options.dry_run or options.compile_only:
        return
    _require_file(nominal, "nominal comparison input")
    _require_file(alternative, "alternative comparison input")
    _run([sys.executable, str(BASE_DIR / "PostprocessingPython" / "plot_alt_nom.py"), "--nominal", str(nominal), "--alt", str(alternative), "--hist", settings["histogram"], "--output", str(output), *( ["--title", settings["title"]] if settings.get("title") else [])])
    _require_file(output, "alternative/nominal plot")


def _flavour_yields(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("flavour_yields", topology)
    nominal = context.resolve_merged_file(settings["nominal"])
    alternative = context.resolve_merged_file(settings["alternative"])
    output = context.resolve_result_path(settings["output_dir"])
    print(json.dumps({"nominal": str(nominal), "alternative": str(alternative), "output_dir": str(output)}, indent=2))
    if options.dry_run or options.compile_only:
        return
    _require_file(nominal, "nominal flavour-yield input")
    _require_file(alternative, "alternative flavour-yield input")
    _run([sys.executable, str(BASE_DIR / "PostprocessingPython" / "plot_flavour_yields_by_pt_and_variable.py"), "--nominal", str(nominal), "--alt", str(alternative), "--outdir", str(output), "--yvar", settings["yvar"], "--channel", settings["channel"]])


JOBS = {
    "1": JobSpec("1", "merge", "Merge FastFrames outputs (Condor by default).", frozenset({"ttbar", "zll"}), _merge),
    "2": JobSpec("2", "flavour-fractions", "Create and plot flavour fractions.", frozenset({"ttbar", "zll"}), _flavour_fractions),
    "3": JobSpec("3", "pt-split", "Create validated fit-input pT templates.", frozenset({"ttbar", "zll"}), _pt_split),
    "4": JobSpec("4", "sv-mass", "Create focused SV-mass flavour plots.", frozenset({"ttbar", "zll"}), _sv_mass),
    "5": JobSpec("5", "plots", "Create TRExFitter pre-fit plots.", frozenset({"ttbar", "zll"}), _plots),
    "6": JobSpec("6", "check-outputs", "Check configured merged output files.", frozenset({"ttbar", "zll"}), _check_outputs),
    "7": JobSpec("7", "per-flavour", "Create broad per-flavour diagnostics.", frozenset({"ttbar", "zll"}), _per_flavour),
    "8": JobSpec("8", "alt-nom-plots", "Plot configured nominal/alternative comparison.", frozenset({"ttbar", "zll"}), _alt_nom),
    "10": JobSpec("10", "flavour-yields", "Plot Zll nominal/alternative flavour yields.", frozenset({"zll"}), _flavour_yields),
}

JOB_ALIASES = {spec.name: number for number, spec in JOBS.items()}
TOPOLOGIES = {"ttbar", "zll"}


def resolve_job(value: str) -> JobSpec:
    key = JOB_ALIASES.get(value, value)
    if key not in JOBS:
        raise ConfigError(f"unknown Postprocess job {value!r}; use --list-jobs")
    return JOBS[key]


def resolve_topology(value: str) -> str:
    key = value.lower()
    if key not in TOPOLOGIES:
        raise ConfigError(f"unknown topology {value!r}; expected ttbar or zll")
    return key


def print_jobs(context: PostprocessContext) -> None:
    print("Job  Name                Topologies  Description / profiles")
    for number in sorted(JOBS, key=int):
        job = JOBS[number]
        profiles = ""
        if job.name == "alt-nom-plots":
            profiles = "; profiles=" + ", ".join(
                f"{topology}:" + ",".join(context.job_settings("alt_nom_plots", topology))
                for topology in sorted(job.topologies)
            )
        print(f"{job.number:>3}  {job.name:<19} {','.join(sorted(job.topologies)):<11} {job.description}{profiles}")
