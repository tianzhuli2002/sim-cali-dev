from __future__ import annotations

from pathlib import Path
import json
import os
import shutil
import subprocess
import sys

from postprocess_context import ConfigError, PostprocessContext


BASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parent
CPP_DIR = BASE_DIR / "PostprocessingCpp"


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
    physical_tagger = options.physical_tagger or settings.get("physical_tagger", "GN2Flip")
    requested = options.selections or tuple(settings["diagnostic_selections"])
    selections = list(requested)
    if "WAnti90" in selections and "WAnti90Complement" not in selections:
        selections.append("WAnti90Complement")
    output = context.resolve_output_path(settings["output_dir"])
    plan = {
        "nominal": str(nominal), "alternative": str(alternative),
        "data": str(data), "backgrounds": [str(path) for path in backgrounds],
        "selections": selections, "scores": settings["scores"],
        "physical_tagger": physical_tagger,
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
            physical_tagger=physical_tagger,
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
    physical_tagger = options.physical_tagger or settings.get("physical_tagger", "GN2Flip")
    output = context.resolve_output_path(settings["output_dir"]) / "SimpleScorePlots"

    plan = {
        "nominal": str(nominal),
        "alternative": str(alternative),
        "data": str(data),
        "backgrounds": [str(path) for path in backgrounds],
        "physical_tagger": physical_tagger,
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
            wprobe_score_splits=context.split_wprobe_score_splits("ttbar"),
        )
        # The compact presentation W-probe raw-GN2 figures are maintained by
        # the full-stat study implementation.  Include them in the standard
        # human-facing command rather than maintaining a second plotter.
        from diagnostics.fullstat_charm_study import build_raw_presentation
        report["wprobe_raw_gn2_presentation"] = build_raw_presentation(
            nominal=nominal,
            alternative=alternative,
            data=data,
            backgrounds=backgrounds,
            output=output / "wprobe",
        )
    else:
        report = build_zll(
            nominal=nominal, alternative=alternative, data=data,
            backgrounds=backgrounds, output=output,
            score_projections=context.split_score_projections("zll"),
            physical_tagger=physical_tagger,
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
    output = (
        context.output_root / "diagnostics" / "score_selection"
        if topology == "ttbar"
        else context.output_root / "ScoreStudy" / topology
    )
    physical_tagger = options.physical_tagger or settings.get("physical_tagger", "GN2Flip")
    plan = {
        "nominal": str(nominal), "alternative": str(alternative),
        "output": str(output), "read_only_inputs": True,
        "physical_tagger": physical_tagger,
    }
    print(json.dumps(plan, indent=2, sort_keys=True))
    if options.dry_run or options.compile_only:
        return
    _require_file(nominal, "nominal score-study input")
    _require_file(alternative, "alternative score-study input")
    from diagnostics.fullstat_charm_study import build_raw, build_zll
    from diagnostics.score_selection import build_score_selection

    output.mkdir(parents=True, exist_ok=True)
    if topology == "ttbar":
        report = {
            "score_selection": build_score_selection(nominal, alternative, output),
            # Preserve the existing raw-GN2 control diagnostics in their
            # established ScoreStudy tree; the candidate decision layer above
            # is the maintained Phase-A output.
            "raw_gn2_baseline": build_raw(
                nominal, alternative,
                context.output_root / "ScoreStudy" / topology,
            ),
        }
    else:
        report = {"c_vs_light": build_zll(
            nominal, alternative, output, physical_tagger=physical_tagger,
        )}
    summary = context.output_root / "ScoreStudy" / "score_summary.json"
    existing = json.loads(summary.read_text()) if summary.is_file() else {}
    existing[topology] = report
    summary.write_text(json.dumps(existing, indent=2) + "\n")
    if topology == "ttbar":
        concise = {
            "score_selection": report["score_selection"].get("wprobe", {}).get("shortlist_single_parent", ()),
            "raw_gn2_pairs": len(report["raw_gn2_baseline"].get("ranking", ())),
        }
    else:
        concise = {
            "best_fit_supported": report["c_vs_light"].get("best_fit_supported")
        }
    print(json.dumps(concise, indent=2, sort_keys=True))
