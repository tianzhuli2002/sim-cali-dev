"""Explicit, indexed ROOT merge planning shared by ttbar and Zll."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
import re
import shlex
import subprocess

from production.hadd import atomic_hadd_shell_lines, run_hadd_atomic
from production.context import ConfigError, PostprocessContext


class MergeState(str, Enum):
    READY = "READY"
    SKIP = "SKIP"
    ERROR = "ERROR"


@dataclass(frozen=True)
class LogicalInput:
    name: str
    paths: tuple[Path, ...]


@dataclass(frozen=True)
class MergePlan:
    output: str
    source_dir: Path
    target: Path
    state: MergeState
    logical_inputs: tuple[str, ...]
    resolved_inputs: tuple[LogicalInput, ...]
    errors: tuple[str, ...] = ()

    @property
    def physical_inputs(self) -> tuple[Path, ...]:
        return tuple(path for item in self.resolved_inputs for path in item.paths)


@dataclass(frozen=True)
class _FamilyEntry:
    path: Path
    jobs: int
    index: int


@dataclass(frozen=True)
class SourceInventory:
    directory: Path
    exact: dict[str, Path]
    families: dict[str, tuple[_FamilyEntry, ...]]


_FAMILY_PATTERN = re.compile(r"^(?P<stem>.+)_Njobs_(?P<jobs>\d+)_jobIndex_(?P<index>\d+)\.root$")


def build_source_inventory(source_dir: Path) -> SourceInventory:
    """Index a source directory once instead of rescanning it per logical input."""
    exact: dict[str, Path] = {}
    families: dict[str, list[_FamilyEntry]] = {}
    for candidate in source_dir.iterdir():
        if not candidate.is_file():
            continue
        exact[candidate.name] = candidate
        match = _FAMILY_PATTERN.fullmatch(candidate.name)
        if match:
            logical = f"{match.group('stem')}.root"
            families.setdefault(logical, []).append(
                _FamilyEntry(
                    candidate,
                    int(match.group("jobs")),
                    int(match.group("index")),
                )
            )
    return SourceInventory(
        source_dir,
        exact,
        {name: tuple(entries) for name, entries in families.items()},
    )


def _check_root_file(path: Path, *, validate_header: bool) -> None:
    try:
        stat = path.stat()
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"missing ROOT input: {path}") from exc
    if not path.is_file() or stat.st_size == 0:
        raise FileNotFoundError(f"missing or empty ROOT input: {path}")
    if not validate_header:
        return
    with path.open("rb") as handle:
        if handle.read(4) != b"root":
            raise FileNotFoundError(f"not a ROOT file: {path}")


def _resolve_from_inventory(inventory: SourceInventory, logical_name: str) -> LogicalInput | None:
    if Path(logical_name).suffix != ".root":
        raise ConfigError(f"logical merge input must end in .root: {logical_name}")
    exact = inventory.exact.get(logical_name)
    matches = inventory.families.get(logical_name, ())
    if exact is not None and matches:
        raise FileNotFoundError(
            f"{logical_name}: ambiguous source inventory in {inventory.directory}; "
            f"both exact file {exact.name} and an Njobs family are present"
        )
    if exact is not None:
        return LogicalInput(logical_name, (exact,))
    if not matches:
        return None
    job_counts = {entry.jobs for entry in matches}
    if len(job_counts) != 1:
        raise FileNotFoundError(
            f"{logical_name}: inconsistent Njobs values in {inventory.directory}: "
            f"{sorted(job_counts)}"
        )
    jobs = job_counts.pop()
    by_index: dict[int, Path] = {}
    duplicates: list[int] = []
    outside: list[int] = []
    for entry in matches:
        if entry.index >= jobs:
            outside.append(entry.index)
        elif entry.index in by_index:
            duplicates.append(entry.index)
        else:
            by_index[entry.index] = entry.path
    missing = [index for index in range(jobs) if index not in by_index]
    if missing or duplicates or outside:
        details = []
        if missing:
            details.append(f"missing={missing}")
        if duplicates:
            details.append(f"duplicate={sorted(set(duplicates))}")
        if outside:
            details.append(f"outside={sorted(set(outside))}")
        raise FileNotFoundError(
            f"{logical_name}: incomplete Njobs={jobs} family in {inventory.directory}; "
            + ", ".join(details)
        )
    return LogicalInput(logical_name, tuple(by_index[index] for index in range(jobs)))


def resolve_logical_input(
    source_dir: Path,
    logical_name: str,
    candidates: tuple[Path, ...] | None = None,
    *,
    validate_root: bool = True,
) -> LogicalInput | None:
    """Resolve one exact file or one complete exact ``Njobs/jobIndex`` family."""
    if candidates is None:
        inventory = build_source_inventory(source_dir)
    else:
        exact = {path.name: path for path in candidates if path.is_file()}
        families: dict[str, list[_FamilyEntry]] = {}
        for path in candidates:
            match = _FAMILY_PATTERN.fullmatch(path.name)
            if match:
                logical = f"{match.group('stem')}.root"
                families.setdefault(logical, []).append(
                    _FamilyEntry(path, int(match.group("jobs")), int(match.group("index")))
                )
        inventory = SourceInventory(
            source_dir,
            exact,
            {name: tuple(entries) for name, entries in families.items()},
        )
    resolved = _resolve_from_inventory(inventory, logical_name)
    if resolved is not None:
        for path in resolved.paths:
            _check_root_file(path, validate_header=validate_root)
    return resolved


def _logical_names(settings: dict) -> tuple[str, ...]:
    if "inputs" in settings:
        return tuple(settings["inputs"])
    datasets = settings["datasets"]
    return tuple(
        f"{datasets['prefix']}.{dsid}.{period}.root"
        for dsid in datasets["dsids"]
        for period in datasets["periods"]
    )


def _validate_paths_concurrently(paths: set[Path], workers: int = 12) -> dict[Path, str]:
    errors: dict[Path, str] = {}
    with ThreadPoolExecutor(max_workers=min(workers, max(len(paths), 1))) as pool:
        future_to_path = {
            pool.submit(_check_root_file, path, validate_header=True): path
            for path in paths
        }
        for future in as_completed(future_to_path):
            path = future_to_path[future]
            try:
                future.result()
            except (FileNotFoundError, OSError) as exc:
                errors[path] = str(exc)
    return errors


def build_merge_plan(
    context: PostprocessContext,
    topology: str,
    only: str | None = None,
    *,
    validate_root: bool = True,
    resume: bool = False,
    force: bool = False,
) -> tuple[MergePlan, ...]:
    if resume and force:
        raise ConfigError("--resume and --force are mutually exclusive")
    settings = context.merge_settings(topology)
    outputs = settings["outputs"]
    if only is not None:
        if only not in outputs:
            raise ConfigError(
                f"--only {only!r} is not an exact configured merge output for {topology}"
            )
        outputs = {only: outputs[only]}

    inventories: dict[Path, SourceInventory] = {}
    provisional: list[MergePlan] = []
    for output, output_settings in outputs.items():
        source_dir = Path(
            output_settings.get("source_dir", settings["source_dir"])
        ).expanduser()
        output_dir = output_settings.get("output_dir", settings["output_dir"])
        target = context.resolve_output_path(output_dir) / output
        names = _logical_names(output_settings)
        resolved: list[LogicalInput] = []
        errors: list[str] = []
        if not source_dir.is_dir():
            errors.append(f"configured source directory does not exist: {source_dir}")
        else:
            inventory = inventories.setdefault(source_dir, build_source_inventory(source_dir))
            for name in names:
                try:
                    item = _resolve_from_inventory(inventory, name)
                except (FileNotFoundError, OSError) as exc:
                    errors.append(str(exc))
                    continue
                if item is None:
                    errors.append(
                        f"configured logical input is absent from {source_dir}: {name}"
                    )
                else:
                    resolved.append(item)
        if errors:
            state = MergeState.ERROR
        else:
            physical = [path for item in resolved for path in item.paths]
            duplicates = sorted(
                {str(path) for path in physical if physical.count(path) > 1}
            )
            if duplicates:
                state = MergeState.ERROR
                errors.append(f"duplicate resolved physical input path(s): {duplicates}")
            elif target in physical:
                state = MergeState.ERROR
                errors.append(f"output is also an input: {target}")
            elif target.exists():
                if force:
                    state = MergeState.READY
                elif not resume:
                    state = MergeState.ERROR
                    errors.append(
                        f"merge target already exists: {target}; use --resume to "
                        "skip a current valid target or --force to rebuild"
                    )
                else:
                    try:
                        _check_root_file(target, validate_header=validate_root)
                    except (FileNotFoundError, OSError) as exc:
                        print(f"Rebuilding invalid merge target {target}: {exc}")
                        state = MergeState.READY
                    else:
                        newest_input = max(path.stat().st_mtime_ns for path in physical)
                        if target.stat().st_mtime_ns >= newest_input:
                            state = MergeState.SKIP
                        else:
                            print(
                                f"Rebuilding stale merge target {target}: "
                                "it is older than at least one physical input"
                            )
                            state = MergeState.READY
            else:
                state = MergeState.READY
        provisional.append(
            MergePlan(output, source_dir, target, state, names, tuple(resolved), tuple(errors))
        )

    if validate_root:
        paths = {
            path
            for plan in provisional
            if plan.state is not MergeState.ERROR
            for path in plan.physical_inputs
        }
        file_errors = _validate_paths_concurrently(paths)
        if file_errors:
            updated = []
            for plan in provisional:
                errors = list(plan.errors)
                errors.extend(file_errors[path] for path in plan.physical_inputs if path in file_errors)
                updated.append(
                    MergePlan(
                        plan.output,
                        plan.source_dir,
                        plan.target,
                        MergeState.ERROR if errors else plan.state,
                        plan.logical_inputs,
                        plan.resolved_inputs,
                        tuple(errors),
                    )
                )
            provisional = updated
    return tuple(provisional)


def print_merge_plan(
    plans: tuple[MergePlan, ...],
    *,
    mode: str,
    hadd_jobs: int,
    jobs_dir: Path,
    logs_dir: Path,
    verbose: bool = False,
) -> None:
    for plan in plans:
        total_bytes = sum(path.stat().st_size for path in plan.physical_inputs if path.exists())
        print(f"{plan.state.value} {plan.output}")
        print(f"  source: {plan.source_dir}")
        print(f"  target: {plan.target}")
        print(
            f"  inputs: {len(plan.resolved_inputs)} logical, "
            f"{len(plan.physical_inputs)} physical, {total_bytes / 1e9:.3f} GB"
        )
        print(f"  execution: {mode}; hadd -j {hadd_jobs}")
        if mode == "condor":
            print(f"  Condor files: {jobs_dir / plan.target.stem}.[sh,sub]")
            print(f"  Condor logs: {logs_dir / plan.target.stem}.[out,err,log]")
        for name in plan.logical_inputs:
            item = next((value for value in plan.resolved_inputs if value.name == name), None)
            print(f"    {name}: {len(item.paths)} file(s)" if item else f"    {name}: ABSENT")
        if verbose:
            for path in plan.physical_inputs:
                print(f"      {path}")
        for error in plan.errors:
            print(f"  ERROR: {error}")


def _write_condor_files(
    plan: MergePlan,
    jobs_dir: Path,
    logs_dir: Path,
    setup: Path,
    hadd_jobs: int,
    request_memory: str = "16GB",
) -> tuple[Path, Path]:
    jobs_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)
    script = jobs_dir / f"{plan.target.stem}.sh"
    submit = jobs_dir / f"{plan.target.stem}.sub"
    script.write_text(
        "#!/usr/bin/env bash\n"
        # ATLASLocalRootBase setup probes optional shell variables and rejects
        # errexit/nounset.  Enable strict mode only after the configured
        # environment has been sourced; the actual merge remains fully strict.
        + "set -o pipefail\n"
        + "set +eu\n"
        + f"source {shlex.quote(str(setup))}\n"
        + "\n".join(
            atomic_hadd_shell_lines(
                str(plan.target),
                [str(path) for path in plan.physical_inputs],
                jobs=hadd_jobs,
            )
        )
        + "\n"
    )
    script.chmod(0o755)
    submit.write_text(
        f"executable = {script}\n"
        f"output = {logs_dir / (plan.target.stem + '.out')}\n"
        f"error = {logs_dir / (plan.target.stem + '.err')}\n"
        f"log = {logs_dir / (plan.target.stem + '.log')}\n"
        f"request_cpus = {hadd_jobs}\n"
        f"request_memory = {request_memory}\n"
        "queue\n"
    )
    return script, submit


def execute_merge_plan(
    plans: tuple[MergePlan, ...],
    *,
    mode: str,
    hadd_jobs: int,
    jobs_dir: Path,
    logs_dir: Path,
    setup: Path,
    request_memory: str = "16GB",
) -> None:
    errors = [plan for plan in plans if plan.state is MergeState.ERROR]
    if errors:
        raise RuntimeError(
            f"merge preflight failed for {len(errors)} output(s); no jobs were submitted"
        )
    if mode == "condor" and not setup.is_file():
        raise FileNotFoundError(f"Configured hadd setup script does not exist: {setup}")
    for plan in plans:
        if plan.state is MergeState.READY:
            plan.target.parent.mkdir(parents=True, exist_ok=True)
    for plan in plans:
        if plan.state is MergeState.SKIP:
            continue
        if mode == "local":
            run_hadd_atomic(plan.target, list(plan.physical_inputs), jobs=hadd_jobs)
        else:
            _, submit = _write_condor_files(
                plan, jobs_dir, logs_dir, setup, hadd_jobs, request_memory
            )
            subprocess.run(["condor_submit", str(submit)], check=True)


def run_merge(context: PostprocessContext, topology: str, options) -> None:
    """The merge job: plan (a real preflight) and run or submit the hadd jobs of one topology."""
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
    if options.dry_run:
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
