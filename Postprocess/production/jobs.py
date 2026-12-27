"""The production jobs of runPostprocessing.py and the options shared with the studies of runDiagnostics.py."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

from production.context import ConfigError, PostprocessContext
from production.mapping import run_mapping
from production.merge import run_merge
from production.split import run_make_inputs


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
    rebuild_cache: bool = False
    yields: str | None = None
    templates: str | None = None
    period: str | None = None             # None: every period (map-templates: run3)
    fallback: str = "strict"
    selections: tuple[str, ...] = ()


PRODUCTION_JOBS = {spec.name: spec for spec in (
    JobSpec("map-templates", None, "Preserve topology-specific physical parent yields and conditional templates; atomic output.", frozenset({"ttbar", "zll"}), run_mapping),
    JobSpec("merge", "merge", "Read configured FastFrames shards; write all/ ROOT files; modifies ROOT; no truth required.", frozenset({"ttbar", "zll", "dilepton", "wc"}), run_merge),
    JobSpec("make-inputs", "split", "Read all/; atomically write splitByPt/ ROOT files; modifies ROOT; no truth required.", frozenset({"ttbar", "zll", "dilepton", "wc"}), run_make_inputs),
) }

TOPOLOGIES = {"ttbar", "zll", "dilepton", "wc"}


def resolve_production_job(value: str) -> JobSpec:
    if value not in PRODUCTION_JOBS:
        raise ConfigError(f"unknown Postprocess production job {value!r}; use --list-jobs")
    return PRODUCTION_JOBS[value]


def resolve_topology(value: str) -> str:
    key = value.lower()
    if key not in TOPOLOGIES:
        raise ConfigError(f"unknown topology {value!r}; expected ttbar, zll, dilepton or wc")
    return key


def print_jobs(jobs: dict[str, JobSpec]) -> None:
    for job in jobs.values():
        print(
            f"{job.name:<20} [{','.join(sorted(job.topologies))}] "
            f"{job.description}"
        )
