from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import shlex
import subprocess
import sys
from typing import Callable


BASE_DIR = Path(__file__).resolve().parent
CPP_DIR = BASE_DIR / "PostprocessingCpp"


def ERROR(message: str) -> str:
    return f"ERROR: {message}"


@dataclass(frozen=True)
class JobSpec:
    job_id: str
    name: str
    description: str
    action: Callable[[list[str], bool, bool], None]
    min_params: int = 0
    max_params: int = 0
    parameter_help: str = ""
    aliases: tuple[str, ...] = ()
    kind: str = "python"
    scope: str = "shared"


def print_jobs(job_specs: dict[str, JobSpec]) -> None:
    print("Available postprocessing jobs:")
    for job_id in sorted(job_specs, key=lambda value: int(value)):
        spec = job_specs[job_id]
        details = [f"scope={spec.scope}", f"kind={spec.kind}"]
        if spec.aliases:
            details.append("aliases=" + ", ".join(spec.aliases))
        if spec.parameter_help:
            details.append("parameters=" + spec.parameter_help)
        print(f"  {spec.job_id}. {spec.name}: {spec.description} ({'; '.join(details)})")


def parse_jobs(jobs: str) -> dict[str, list[str]]:
    parsed: dict[str, list[str]] = {}
    for raw_job in jobs.split(","):
        raw_job = raw_job.strip()
        if not raw_job:
            continue
        parts = raw_job.split("-")
        job_id = parts[0].strip()
        if not job_id:
            raise SystemExit(ERROR(f"Invalid empty job in {jobs!r}."))
        parsed[job_id] = [part.strip() for part in parts[1:] if part.strip()]
    return parsed


def run_job_specs(
    job_specs: dict[str, JobSpec],
    jobs_to_run: dict[str, list[str]],
    *,
    dry_run: bool = False,
    compile_only: bool = False,
) -> None:
    for job_id, params in jobs_to_run.items():
        if job_id not in job_specs:
            raise SystemExit(ERROR(f"Unknown job {job_id!r}. Use --print-jobs to list available jobs."))

        spec = job_specs[job_id]
        if len(params) < spec.min_params:
            help_text = f" {spec.parameter_help}" if spec.parameter_help else ""
            raise SystemExit(ERROR(f"Job {job_id} requires at least {spec.min_params} parameter(s).{help_text}"))
        if spec.max_params >= 0 and len(params) > spec.max_params:
            help_text = f" {spec.parameter_help}" if spec.parameter_help else ""
            raise SystemExit(ERROR(f"Job {job_id} accepts at most {spec.max_params} parameter(s).{help_text}"))

        print(f"Running job {spec.job_id} ({spec.name})")
        spec.action(params, dry_run, compile_only)


def run_python_action(
    description: str,
    action: Callable[[], None],
    *,
    dry_run: bool = False,
    compile_only: bool = False,
) -> None:
    if dry_run:
        print(f"[dry-run] python action: {description}")
        return
    if compile_only:
        print(f"[compile-only] skipping python action: {description}")
        return
    action()


def run_python_script(
    script_path: str | Path,
    args: list[str],
    *,
    dry_run: bool = False,
    compile_only: bool = False,
) -> None:
    script = Path(script_path)
    if not script.is_absolute():
        script = BASE_DIR / script
    command = [sys.executable, str(script)] + args
    printable = shlex.join(command)
    if dry_run:
        print(f"[dry-run] {printable}")
        return
    if compile_only:
        print(f"[compile-only] skipping python script: {printable}")
        return
    subprocess.run(command, check=True)


def _format_command_with_cwd(command: list[str], cwd: Path) -> str:
    return f"cd {shlex.quote(str(cwd))} && {shlex.join(command)}"


def run_root_macro(
    macro_name: str,
    macro_args: str = "",
    *,
    dry_run: bool = False,
    compile_only: bool = False,
) -> None:
    compile_command = ["root", "-l", "-b", "-q", "Postprocessing.cpp+"]
    if compile_only:
        command = compile_command
    else:
        macro_call = f"{macro_name}{macro_args}"
        command = compile_command + [macro_call]

    printable = _format_command_with_cwd(command, CPP_DIR)
    if dry_run:
        print(f"[dry-run] {printable}")
        return

    subprocess.run(command, cwd=CPP_DIR, check=True)
