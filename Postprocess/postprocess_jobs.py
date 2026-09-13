from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
import json
from typing import Callable

from postprocess_context import ConfigError, PostprocessContext
from postprocess_diagnostics import (
    _alt_nom,
    _b_enhanced_diagnostics,
    _flavour_fractions,
    _flavour_yields,
    _per_flavour,
    _probe_diagnostics,
    _probe_score_plots,
    _score_study,
    _sv_mass,
)
from postprocess_production import (
    _merge,
    _pt_split,
)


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
