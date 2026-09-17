from __future__ import annotations

from dataclasses import dataclass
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
from postprocess_validation import _check_outputs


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
    physical_tagger: str | None = None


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
