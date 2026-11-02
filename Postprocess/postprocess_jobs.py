from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

from postprocess_context import ConfigError, PostprocessContext
from postprocess_production import (
    _merge,
    _pt_split,
)
from postprocess_validation import _check_outputs
from mapped_templates import run_mapping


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
    JobSpec("map-templates", None, "Preserve explicit Zll flavour/pT/PCBT yields and conditional templates; atomic output.", frozenset({"zll"}), run_mapping),
    JobSpec("merge", "merge", "Read configured FastFrames shards; write all/ ROOT files; modifies ROOT; no truth required.", frozenset({"ttbar", "zll"}), _merge),
    JobSpec("make-inputs", "split", "Read all/; atomically write splitByPt/ ROOT files; modifies ROOT; no truth required.", frozenset({"ttbar", "zll"}), _pt_split),
    JobSpec("check", None, "Read all/ or splitByPt/; validate only; no ROOT modification; truth not required.", frozenset({"ttbar", "zll"}), _check_outputs),
) }

TOPOLOGIES = {"ttbar", "zll"}


def _resolve_job(value: str, jobs: dict[str, JobSpec], interface: str) -> JobSpec:
    if value not in jobs:
        raise ConfigError(f"unknown {interface} job {value!r}; use --list-jobs")
    return jobs[value]


def resolve_production_job(value: str) -> JobSpec:
    return _resolve_job(value, PRODUCTION_JOBS, "Postprocess production")


def resolve_diagnostic_job(value: str) -> JobSpec:
    from postprocess_diagnostic_jobs import DIAGNOSTIC_JOBS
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
