"""The studies of the `studies` section of diagnostics.yml, run by `runDiagnostics.py <study> <topology>` on the
merged files: continuous GN2 scores of the probes (probe-diagnostics) and the b-enhanced selection scans
(b-enh-diagnostics)."""
from __future__ import annotations

import json
from pathlib import Path

from production.context import ConfigError, PostprocessContext
from production.jobs import JobSpec, RunOptions
from selection_catalogue import SELECTIONS


def _require_file(path: Path, label: str) -> None:
    if not path.is_file():
        raise FileNotFoundError(f"Configured {label} does not exist: {path}")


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
    selections = dict(SELECTIONS)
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
    if options.dry_run:
        return
    for role, path in sources.items():
        _require_file(path, f"{role} b-enhanced study input")
    for path in backgrounds:
        _require_file(path, "background b-enhanced study input")
    from diagnostics.b_enhanced_fast import run_fast

    report = run_fast(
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
    if options.dry_run:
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


STUDIES = {spec.name: spec for spec in (
    JobSpec("b-enh-diagnostics", "b_enhanced_diagnostics", "Produce b-enhanced selection, flavour-composition, generator-modelling and continuous W anti-tag score diagnostics.", frozenset({"ttbar"}), _b_enhanced_diagnostics),
    JobSpec("probe-diagnostics", "probe_diagnostics", "Project compact GN2 diagnostic parents and exact selection/score partitions.", frozenset({"ttbar", "zll"}), _probe_diagnostics),
)}


def resolve_study(value: str) -> JobSpec:
    if value not in STUDIES:
        raise ConfigError(f"unknown study {value!r}; use --list-jobs")
    return STUDIES[value]
