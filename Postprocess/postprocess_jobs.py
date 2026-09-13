from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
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
REPO_ROOT = BASE_DIR.parent
CPP_DIR = BASE_DIR / "PostprocessingCpp"


@dataclass(frozen=True)
class JobSpec:
    name: str
    config_section: str | None
    description: str
    topologies: frozenset[str]
    handler: Callable[[PostprocessContext, str, "RunOptions"], None]


@dataclass(frozen=True)
class RunOptions:
    dry_run: bool = False
    compile_only: bool = False
    profile: str | None = None
    local: bool = False
    only: str | None = None
    resume: bool = False
    force: bool = False
    verbose: bool = False
    ready_only: bool = False
    tables_only: bool = False
    plots_only: bool = False
    named_only: bool = False
    workers: int = 1
    validation: str = "full"
    rebuild_cache: bool = False
    stage: str | None = None
    selections: tuple[str, ...] = ()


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
    merged = context.merged_dir
    return ROOT.Postprocess(str(merged.parent), merged.name, output_subdir)


def _string_vector(ROOT: object, values: list[str]) -> object:
    vector = ROOT.std.vector("string")()
    for value in values:
        vector.push_back(value)
    return vector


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


def _flavour_fractions(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("flavour_fractions", topology)
    source = context.resolve_merged_file(settings["input_file"])
    output = context.resolve_output_path(settings["output_root"])
    plot_dir = context.resolve_output_path(settings["output_dir"])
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


def _sv_mass(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("sv_mass", topology)
    source = context.resolve_merged_file(settings["input_file"])
    output = context.resolve_output_path(settings["output_dir"])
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


def _ttbar_variation_directories(root_file) -> set[str]:
    """Return variations containing the maintained ttbar compact parents."""
    variations = set()
    for key in root_file.GetListOfKeys() or []:
        if str(key.GetClassName()) not in {"TDirectory", "TDirectoryFile"}:
            continue
        name = str(key.GetName())
        directory = root_file.GetDirectory(name)
        if (
            directory
            and directory.GetDirectory("ElectronCalibrationParent")
            and directory.GetDirectory("MuonCalibrationParent")
        ):
            variations.add(name)
    return variations


def _check_outputs(
    context: PostprocessContext, topology: str, options: RunOptions
) -> dict:
    stage = options.stage or "inputs"
    directory = (
        context.merged_dir_for(topology)
        if stage == "merged"
        else context.split_output_dir(topology)
    )
    expected = context.merge_output_names(topology)
    temporary = sorted(directory.glob(".*.tmp*")) if directory.is_dir() else []
    plan = {
        "stage": stage,
        "directory": str(directory),
        "required": list(expected),
        "temporary_files": [str(path) for path in temporary],
    }
    print(json.dumps(plan, indent=2))
    # ``check`` is read-only, so --dry-run still performs the complete audit.
    # This keeps status reports truthful instead of returning a filename-only plan.
    if options.compile_only:
        return plan
    if temporary:
        raise RuntimeError(
            f"Stale or active temporary files found under {directory}: "
            f"{[path.name for path in temporary]}; verify no worker is active, "
            "then remove stale files before continuing"
        )
    missing = [directory / name for name in expected if not (directory / name).is_file()]
    if missing:
        raise FileNotFoundError(
            f"{stage} {topology}: missing configured files: "
            f"{[str(path) for path in missing]}"
        )

    import ROOT

    variations: set[str] = set()
    checked = 0
    validation_reports: dict[str, dict] = {}
    if stage == "merged":
        from b_enh_projection import RANK_PREFIX, SINGLE_PREFIX

        study = (
            context.job_settings("b_enhanced_diagnostics", "ttbar")
            if topology == "ttbar" else None
        )
        truth_files = (
            {study["nominal"], study["alternative"]}
            if study is not None else set()
        )
        reco_files = (
            truth_files | {study["data"], *study["backgrounds"]}
            if study is not None else set()
        )

        for name in expected:
            path = directory / name
            root_file = ROOT.TFile.Open(str(path), "READ")
            if not root_file or root_file.IsZombie():
                raise RuntimeError(f"Unreadable ROOT file: {path}")
            try:
                variations.update(_ttbar_variation_directories(root_file))
                if topology == "ttbar":
                    from diagnostics.b_enh_metrics import (
                        MULT3_AXES, RECO_AXES, RECO_REGION,
                        TRUTH_AXES, TRUTH_REGION, _parent_name,
                    )
                    from diagnostics.wp_antitag_reference import (
                        PARENT as WP_PARENT, REGION as WP_REGION,
                    )

                    region = "Electron_basic_final_HyPER_B"
                    required_parents = [
                        (f"NOSYS/{region}/{SINGLE_PREFIX}{region}", 6),
                        (f"NOSYS/{region}/{RANK_PREFIX}{region}", 4),
                    ]
                    if name in reco_files:
                        required_parents.append((
                            f"NOSYS/{RECO_REGION}/{_parent_name(RECO_AXES, RECO_REGION)}",
                            len(RECO_AXES),
                        ))
                    if name in truth_files:
                        required_parents.extend((
                            (
                                f"NOSYS/{TRUTH_REGION}/"
                                f"{_parent_name(TRUTH_AXES, TRUTH_REGION)}",
                                len(TRUTH_AXES),
                            ),
                            (
                                f"NOSYS/{TRUTH_REGION}/"
                                f"{_parent_name(MULT3_AXES, TRUTH_REGION)}",
                                len(MULT3_AXES),
                            ),
                            (f"NOSYS/{WP_REGION}/{WP_PARENT}", 5),
                        ))
                    for key, dimensions in required_parents:
                        parent = root_file.Get(key)
                        if (
                            not parent
                            or not parent.InheritsFrom("THnBase")
                            or parent.GetNdimensions() != dimensions
                        ):
                            raise RuntimeError(
                                "Missing or incompatible b-enhanced parent "
                                f"in {path}: {key}; expected {dimensions}D THnBase"
                            )
                checked += 1
            finally:
                root_file.Close()
    else:
        from postprocess_split import validate_split_output

        source_directory = context.merged_dir_for(topology)
        schemes = context.split_schemes(topology)

        actual_workers = min(options.workers, len(expected))
        print(
            f"check inputs {topology}: workers requested={options.workers} "
            f"actual={actual_workers} sources={len(expected)}"
        )

        def validate_one(name):
            source = source_directory / name
            output = directory / name
            if not source.is_file():
                raise FileNotFoundError(
                    f"Cannot validate {output}: merged source is missing: {source}"
                )
            report = validate_split_output(
                source,
                output,
                topology,
                schemes,
                context.split_is_data(topology, name),
                context.split_selections(topology),
                context.split_raw_gn2_pairs(topology),
                context.split_score_projections(topology),
                context.split_wprobe_score_splits(topology),
            )
            return name, report

        if actual_workers == 1:
            validated = [
                validate_one(name)
                for name in expected
            ]
        else:
            completed = {}
            with ThreadPoolExecutor(
                max_workers=actual_workers,
                thread_name_prefix="simcali-check",
            ) as executor:
                futures = {
                    executor.submit(validate_one, name): name
                    for name in expected
                }
                for future in as_completed(futures):
                    name, report = future.result()
                    completed[name] = report

            validated = [
                (name, completed[name])
                for name in expected
            ]

        for name, report in validated:
            validation_reports[name] = report
            checked += 1

        if topology == "ttbar":
            for name in expected:
                source = source_directory / name
                root_file = ROOT.TFile.Open(str(source), "READ")
                if not root_file or root_file.IsZombie():
                    raise RuntimeError(f"Unreadable merged ROOT file: {source}")
                try:
                    variations.update(_ttbar_variation_directories(root_file))
                finally:
                    root_file.Close()

    print(f"{stage.capitalize()} samples: {checked}/{len(expected)} PASS")
    systematic_status = "not_applicable"
    if topology == "ttbar":
        if variations == {"NOSYS"}:
            systematic_status = "nominal_only"
            print(
                "Systematic coverage: NOMINAL/REDUCED VALIDATION ONLY - "
                "selection parents are available only under NOSYS"
            )
        elif variations:
            systematic_status = "unsupported_variations"
            raise RuntimeError(
                "Full-systematic WAnti inputs are unsupported by the current "
                f"nominal-only projection; merged variations={sorted(variations)}"
            )
        else:
            raise RuntimeError("No ROOT variation directories were found")
    return {
        **plan,
        "checked": checked,
        "variations": sorted(variations),
        "systematic_status": systematic_status,
        "validation_reports": validation_reports,
    }


def _per_flavour(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("per_flavour", topology)
    source = context.resolve_merged_file(settings["input_file"])
    output = context.resolve_output_path(settings["output_dir"])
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
        status = int(function(str(context.output_root), source.name))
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
    nominal = context.resolve_output_path(settings["nominal"])
    alternative = context.resolve_output_path(settings["alternative"])
    backgrounds = [
        context.resolve_output_path(path) for path in settings.get("backgrounds", [])
    ]
    output = context.resolve_output_path(settings["output"])
    print(json.dumps({"profile": profile, "nominal": str(nominal), "alternative": str(alternative), "backgrounds": [str(path) for path in backgrounds], "histogram": settings["histogram"], "output": str(output)}, indent=2))
    if options.dry_run or options.compile_only:
        return
    _require_file(nominal, "nominal comparison input")
    _require_file(alternative, "alternative comparison input")
    for background in backgrounds:
        _require_file(background, "alternative/nominal background input")
    _run([sys.executable, str(BASE_DIR / "PostprocessingPython" / "plot_alt_nom.py"), "--nominal", str(nominal), "--alt", str(alternative), *(argument for background in backgrounds for argument in ("--background", str(background))), "--hist", settings["histogram"], "--output", str(output), *( ["--title", settings["title"]] if settings.get("title") else [])])
    _require_file(output, "alternative/nominal plot")


def _flavour_yields(context: PostprocessContext, topology: str, options: RunOptions) -> None:
    settings = context.job_settings("flavour_yields", topology)
    nominal = context.resolve_merged_file(settings["nominal"])
    alternative = context.resolve_merged_file(settings["alternative"])
    output = context.resolve_output_path(settings["output_dir"])
    print(json.dumps({"nominal": str(nominal), "alternative": str(alternative), "output_dir": str(output)}, indent=2))
    if options.dry_run or options.compile_only:
        return
    _require_file(nominal, "nominal flavour-yield input")
    _require_file(alternative, "alternative flavour-yield input")
    _run([sys.executable, str(BASE_DIR / "PostprocessingPython" / "plot_flavour_yields_by_pt_and_variable.py"), "--nominal", str(nominal), "--alt", str(alternative), "--outdir", str(output), "--yvar", settings["yvar"], "--channel", settings["channel"]])


def _b_enhanced_diagnostics(
    context: PostprocessContext, topology: str, options: RunOptions
) -> None:
    settings = context.job_settings("b_enhanced_diagnostics", topology)
    input_dir = context.resolve_output_path(settings["input_dir"])
    sources = {
        "nominal": input_dir / settings["nominal"],
        "alternative": input_dir / settings["alternative"],
        "data": input_dir / settings["data"],
        "W_jets": input_dir / settings["backgrounds"][0],
        "Z_jets": input_dir / settings["backgrounds"][1],
        "single_top": input_dir / settings["backgrounds"][2],
        "diboson": input_dir / settings["backgrounds"][3],
    }
    backgrounds = tuple(sources[key] for key in ("W_jets", "Z_jets", "single_top", "diboson"))
    from sample_naming import TTBAR_FIT_BACKGROUND_STEMS

    configured_backgrounds = tuple(
        Path(path).stem.rsplit("_run", 1)[0] for path in settings["backgrounds"]
    )
    if configured_backgrounds != TTBAR_FIT_BACKGROUND_STEMS:
        raise ConfigError(
            "b-enhanced data/MC backgrounds must match the maintained ttbar fit: "
            f"expected {TTBAR_FIT_BACKGROUND_STEMS}, got {configured_backgrounds}"
        )
    from b_enh_selections import all_selections

    selections = all_selections()
    pt_edges = context.binning(settings["pt_binning"])
    output = context.resolve_output_path(settings["output_dir"])
    scans = {
        key: tuple(float(value) for value in values)
        for key, values in settings["scans"].items()
    }
    plan = {
        "sources": {key: str(value) for key, value in sources.items()},
        "backgrounds": [str(path) for path in backgrounds],
        "output": str(output),
        "pt_edges": list(pt_edges),
        "scans": {key: list(value) for key, value in scans.items()},
        "selections": {
            name: {
                "label": selection.label,
                "wp_rank": selection.wp_rank,
                "bhad_gt": selection.bhad_gt,
                "w_min_lt": selection.w_min_lt,
                "w_max_lt": selection.w_max_lt,
            }
            for name, selection in selections.items()
        },
    }
    print(json.dumps(plan, indent=2, sort_keys=True))
    if options.dry_run or options.compile_only:
        return
    for role, path in sources.items():
        _require_file(path, f"{role} b-enhanced study input")
    for path in backgrounds:
        _require_file(path, "background b-enhanced study input")
    from diagnostics.b_enhanced import run

    report = run(
        sources=sources,
        pt_edges=pt_edges,
        scans=scans,
        output=output,
        tables_only=options.tables_only,
        plots_only=options.plots_only,
        named_only=options.named_only,
        workers=options.workers,
        rebuild_cache=options.rebuild_cache,
    )
    print(json.dumps(report, indent=2, sort_keys=True))


def _probe_diagnostics(
    context: PostprocessContext, topology: str, options: RunOptions
) -> None:
    settings = context.job_settings("probe_diagnostics", topology)
    input_dir = context.resolve_output_path(settings["input_dir"])
    nominal = input_dir / settings["nominal"]
    alternative = input_dir / settings["alternative"]
    data = input_dir / settings["data"]
    backgrounds = tuple(input_dir / value for value in settings["backgrounds"])
    requested = options.selections or tuple(settings["diagnostic_selections"])
    selections = list(requested)
    if "WAnti90" in selections and "WAnti90Complement" not in selections:
        selections.append("WAnti90Complement")
    output = context.resolve_output_path(settings["output_dir"])
    plan = {
        "nominal": str(nominal), "alternative": str(alternative),
        "data": str(data), "backgrounds": [str(path) for path in backgrounds],
        "selections": selections, "scores": settings["scores"],
        "output": str(output),
    }
    print(json.dumps(plan, indent=2, sort_keys=True))
    if options.dry_run or options.compile_only:
        return
    for role, path in (
        ("nominal", nominal), ("alternative", alternative), ("data", data),
        *(("background", path) for path in backgrounds),
    ):
        _require_file(path, f"{role} probe-diagnostic input")
    if topology == "zll":
        from diagnostics.zll_probe_diagnostics import build as build_zll
        thresholds = {
            score: tuple(float(value) for value in settings["thresholds"][score])
            for score in settings["scores"]
        }
        report = build_zll(
            nominal=nominal, alternative=alternative, data=data,
            backgrounds=backgrounds, output=output,
            selections=tuple(selections), scores=tuple(settings["scores"]),
            thresholds=thresholds,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return

    from diagnostics.blep_score_diagnostics import build_diagnostics
    from diagnostics.blep_candidate_ranking import build_candidate_ranking
    from diagnostics.wprobe_origin_diagnostics import build as build_origin

    output.mkdir(parents=True, exist_ok=True)
    reports = {
        "blep_gn2": build_diagnostics(
            nominal, alternative, output / "BlepGN2", tuple(selections),
            data=data, backgrounds=backgrounds,
            scores=tuple(settings["scores"]),
        ),
        "blep_ranking": build_candidate_ranking(
            nominal, alternative, output / "BlepGN2" / "ranking",
            tuple(selection for selection in requested if selection in {"Base", "WAnti90"}),
            scores=tuple(settings["scores"]),
        ),
        "wprobe_origin": build_origin(nominal, alternative, output / "WProbeOrigin"),
    }
    print(json.dumps(reports, indent=2, sort_keys=True))


def _probe_score_plots(
    context: PostprocessContext, topology: str, options: RunOptions
) -> None:
    """Render the small human-facing score/cut diagnostic suite."""
    settings = context.job_settings("probe_diagnostics", topology)
    input_dir = context.resolve_output_path(settings["input_dir"])
    nominal = input_dir / settings["nominal"]
    alternative = input_dir / settings["alternative"]
    data = input_dir / settings["data"]
    backgrounds = tuple(input_dir / value for value in settings["backgrounds"])
    output = context.resolve_output_path(settings["output_dir"]) / "SimpleScorePlots"

    plan = {
        "nominal": str(nominal),
        "alternative": str(alternative),
        "data": str(data),
        "backgrounds": [str(path) for path in backgrounds],
        "output": str(output),
    }
    print(json.dumps(plan, indent=2, sort_keys=True))
    if options.dry_run or options.compile_only:
        return

    for role, path in (
        ("nominal", nominal), ("alternative", alternative), ("data", data),
        *(("background", path) for path in backgrounds),
    ):
        _require_file(path, f"{role} probe-score input")

    from diagnostics.simple_probe_score_plots import build_ttbar, build_zll

    if topology == "ttbar":
        report = build_ttbar(
            nominal=nominal, alternative=alternative, data=data,
            backgrounds=backgrounds, output=output,
            d1c_splits=context.split_wprobe_score_splits("ttbar"),
        )
    else:
        report = build_zll(
            nominal=nominal, alternative=alternative, data=data,
            backgrounds=backgrounds, output=output,
            score_projections=context.split_score_projections("zll"),
        )
    print(json.dumps(report, indent=2, sort_keys=True))


def _score_study(
    context: PostprocessContext, topology: str, options: RunOptions
) -> None:
    """Run the maintained read-only charm/light score study."""
    settings = context.job_settings("probe_diagnostics", topology)
    input_dir = context.resolve_output_path(settings["input_dir"])
    nominal = input_dir / settings["nominal"]
    alternative = input_dir / settings["alternative"]
    output = context.output_root / "ScoreStudy" / topology
    plan = {
        "nominal": str(nominal), "alternative": str(alternative),
        "output": str(output), "read_only_inputs": True,
    }
    print(json.dumps(plan, indent=2, sort_keys=True))
    if options.dry_run or options.compile_only:
        return
    _require_file(nominal, "nominal score-study input")
    _require_file(alternative, "alternative score-study input")
    from diagnostics.fullstat_charm_study import build_wprobe_scores, build_raw, build_zll

    output.mkdir(parents=True, exist_ok=True)
    if topology == "ttbar":
        report = {
            "scalar_scores": build_wprobe_scores(nominal, alternative, output),
            "raw_gn2_baseline": build_raw(nominal, alternative, output),
        }
    else:
        report = {"c_vs_light": build_zll(nominal, alternative, output)}
    summary = context.output_root / "ScoreStudy" / "score_summary.json"
    existing = json.loads(summary.read_text()) if summary.is_file() else {}
    existing[topology] = report
    summary.write_text(json.dumps(existing, indent=2) + "\n")
    if topology == "ttbar":
        concise = {
            "scalar_scores": report["scalar_scores"].get("best", {}),
            "raw_gn2_pairs": len(report["raw_gn2_baseline"].get("ranking", ())),
        }
    else:
        concise = {
            "best_fit_supported": report["c_vs_light"].get("best_fit_supported")
        }
    print(json.dumps(concise, indent=2, sort_keys=True))


PRODUCTION_JOBS = {spec.name: spec for spec in (
    JobSpec("merge", "merge", "Read configured FastFrames shards; write all/ ROOT files; modifies ROOT; no truth required.", frozenset({"ttbar", "zll"}), _merge),
    JobSpec("make-inputs", "split", "Read all/; atomically write splitByPt/ ROOT files; modifies ROOT; no truth required.", frozenset({"ttbar", "zll"}), _pt_split),
    JobSpec("check", None, "Read all/ or splitByPt/; validate only; no ROOT modification; truth not required.", frozenset({"ttbar", "zll"}), _check_outputs),
) }

DIAGNOSTIC_JOBS = {spec.name: spec for spec in (
    JobSpec("flavour-fractions", "flavour_fractions", "Read all/; write diagnostics tables/plots; no ROOT modification; truth required.", frozenset({"ttbar", "zll"}), _flavour_fractions),
    JobSpec("sv-mass", "sv_mass", "Read all/; write diagnostics plots; no ROOT modification; truth required.", frozenset({"ttbar", "zll"}), _sv_mass),
    JobSpec("per-flavour-plots", "per_flavour", "Read all/; write per-flavour plots; no ROOT modification; truth required.", frozenset({"ttbar", "zll"}), _per_flavour),
    JobSpec("alt-nom", "alt_nom_plots", "Read all/; write nominal/alternative plots; no ROOT modification; truth required.", frozenset({"ttbar", "zll"}), _alt_nom),
    JobSpec("flavour-yields", "flavour_yields", "Read all/; write Zll flavour-yield plots; no ROOT modification; truth required.", frozenset({"zll"}), _flavour_yields),
    JobSpec("b-enh-diagnostics", "b_enhanced_diagnostics", "Produce b-enhanced selection, flavour-composition, generator-modelling and continuous W anti-tag score diagnostics.", frozenset({"ttbar"}), _b_enhanced_diagnostics),
    JobSpec("probe-diagnostics", "probe_diagnostics", "Project compact GN2 diagnostic parents and exact selection/score partitions.", frozenset({"ttbar", "zll"}), _probe_diagnostics),
    JobSpec("probe-score-plots", "probe_diagnostics", "Render compact TREx-like probe score composition and threshold-selection plots.", frozenset({"ttbar", "zll"}), _probe_score_plots),
    JobSpec("score-study", "probe_diagnostics", "Read compact parents once per sample and write charm/light score-study plots and tables; never modifies ROOT inputs.", frozenset({"ttbar", "zll"}), _score_study),
)}
TOPOLOGIES = {"ttbar", "zll"}


def _resolve_job(value: str, jobs: dict[str, JobSpec], interface: str) -> JobSpec:
    if value not in jobs:
        raise ConfigError(f"unknown {interface} job {value!r}; use --list-jobs")
    return jobs[value]


def resolve_production_job(value: str) -> JobSpec:
    return _resolve_job(value, PRODUCTION_JOBS, "Postprocess production")


def resolve_diagnostic_job(value: str) -> JobSpec:
    return _resolve_job(value, DIAGNOSTIC_JOBS, "Postprocess diagnostic")


def resolve_topology(value: str) -> str:
    key = value.lower()
    if key not in TOPOLOGIES:
        raise ConfigError(f"unknown topology {value!r}; expected ttbar or zll")
    return key


def print_jobs(jobs: dict[str, JobSpec]) -> None:
    for job in jobs.values():
        print(
            f"{job.name:<20} [{','.join(sorted(job.topologies))}] "
            f"{job.description}"
        )
