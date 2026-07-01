from __future__ import annotations

from dataclasses import dataclass
from fnmatch import fnmatch
import os
from pathlib import Path
import shlex
import subprocess
import sys
from typing import Any

try:
    import yaml
except ImportError:  # pragma: no cover - exercised only in minimal Python envs
    yaml = None


@dataclass(frozen=True)
class PostprocessConfig:
    path: Path
    data: dict[str, Any]

    @property
    def repo_root(self) -> Path:
        resolved = self.path.resolve()
        for parent in (resolved.parent, *resolved.parents):
            if (parent / "Postprocess").is_dir() and (parent / "Fit").is_dir():
                return parent
        return resolved.parents[2]

    @property
    def paths(self) -> dict[str, Any]:
        return self.data["paths"]

    @property
    def results_dir(self) -> Path:
        return Path(self.paths["results_dir"]).expanduser()

    @property
    def merged_subdir(self) -> str:
        return str(self.paths.get("merged_subdir", "all")).strip("/")

    @property
    def split_subdir(self) -> str:
        return str(self.paths.get("split_subdir", "splitByPt")).strip("/")

    @property
    def plots_subdir(self) -> str:
        return str(self.paths.get("plots_subdir", "plots")).strip("/")

    @property
    def merged_dir(self) -> Path:
        return self.results_dir / self.merged_subdir

    @property
    def split_dir(self) -> Path:
        return self.results_dir / self.split_subdir

    @property
    def plots_dir(self) -> Path:
        return self.results_dir / self.plots_subdir


@dataclass(frozen=True)
class ResolvedJob:
    name: str
    wrapper: str
    task: str
    sample_set: str
    mode: str
    write_new_files: bool | None
    input_subdir: str
    output_subdir: str
    input_dir: Path
    output_dir: Path
    rootfiles: list[str]


def load_postprocess_config(config_path: str | Path) -> PostprocessConfig:
    path = Path(config_path)
    if path.suffix.lower() in {".yml", ".yaml"} and yaml is None:
        raise RuntimeError(
            f"Cannot read YAML config {path}: PyYAML is not available. "
            "Use a Python environment with PyYAML or convert the config to a stdlib format."
        )
    with path.open() as handle:
        data = yaml.safe_load(handle) if yaml is not None else None
    if not isinstance(data, dict):
        raise ValueError(f"Postprocessing config {path} did not contain a mapping.")

    paths = data.get("paths")
    if not isinstance(paths, dict) or not paths.get("results_dir"):
        raise ValueError(f"Postprocessing config {path} must define paths.results_dir.")
    if not isinstance(data.get("sample_sets"), dict):
        raise ValueError(f"Postprocessing config {path} must define sample_sets.")
    if not isinstance(data.get("jobs"), dict):
        raise ValueError(f"Postprocessing config {path} must define jobs.")

    return PostprocessConfig(path=path, data=data)


def bool_value(value: Any, default: bool = True) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        return value.lower() in {"1", "true", "yes", "on"}
    return bool(value)


def _patterns(value: Any, default: list[str]) -> list[str]:
    if value is None:
        return default
    if isinstance(value, str):
        return [value]
    if isinstance(value, list) and all(isinstance(item, str) for item in value):
        return value
    raise ValueError(f"Expected a string or list of strings, got {value!r}")


def _matches_any(name: str, patterns: list[str]) -> bool:
    return any(fnmatch(name, pattern) for pattern in patterns)


def _wrapper_name(wrapper_path: str | Path) -> str:
    return Path(wrapper_path).name


def _relevant_job(config_wrapper: str, invoked_wrapper: str | Path) -> bool:
    return _wrapper_name(config_wrapper) == _wrapper_name(invoked_wrapper)


def _subdir(config: PostprocessConfig, job: dict[str, Any], key: str, default: str) -> str:
    paths = job.get("paths", {})
    if paths is None:
        paths = {}
    if not isinstance(paths, dict):
        raise ValueError("Job paths must be a mapping when provided.")
    value = paths.get(key, default)
    return str(value).strip("/")


def _selected_rootfiles(config: PostprocessConfig, sample_set_name: str) -> list[str]:
    sample_sets = config.data["sample_sets"]
    if sample_set_name not in sample_sets:
        raise ValueError(f"Unknown sample set {sample_set_name!r}.")
    sample_set = sample_sets[sample_set_name]
    if not isinstance(sample_set, dict):
        raise ValueError(f"Sample set {sample_set_name!r} must be a mapping.")

    include = _patterns(sample_set.get("include"), ["*.root"])
    exclude = _patterns(sample_set.get("exclude"), [])

    if not config.merged_dir.is_dir():
        raise FileNotFoundError(f"Merged ROOT directory does not exist: {config.merged_dir}")

    selected = []
    for path in sorted(config.merged_dir.glob("*.root")):
        if not _matches_any(path.name, include):
            continue
        if _matches_any(path.name, exclude):
            continue
        selected.append(path.name)
    if not selected:
        raise RuntimeError(
            f"Sample set {sample_set_name!r} selected no ROOT files in {config.merged_dir}."
        )
    return selected


def _resolve_job(config: PostprocessConfig, name: str, job: dict[str, Any]) -> ResolvedJob:
    if not isinstance(job, dict):
        raise ValueError(f"Job {name!r} must be a mapping.")
    for key in ("wrapper", "task", "files", "mode"):
        if key not in job:
            raise ValueError(f"Job {name!r} must define {key}.")

    mode = str(job["mode"])
    if mode not in {"per_file", "grouped"}:
        raise ValueError(f"Job {name!r} has unsupported mode {mode!r}; expected per_file or grouped.")

    sample_set = str(job["files"])
    input_subdir = _subdir(config, job, "input_subdir", config.merged_subdir)
    output_subdir = _subdir(config, job, "output_subdir", config.split_subdir)
    write_new_files = None
    if "write_new_files" in job:
        write_new_files = bool_value(job["write_new_files"])

    return ResolvedJob(
        name=name,
        wrapper=str(job["wrapper"]),
        task=str(job["task"]),
        sample_set=sample_set,
        mode=mode,
        write_new_files=write_new_files,
        input_subdir=input_subdir,
        output_subdir=output_subdir,
        input_dir=config.results_dir / input_subdir,
        output_dir=config.results_dir / output_subdir,
        rootfiles=_selected_rootfiles(config, sample_set),
    )


def _job_names_for_wrapper(
    config: PostprocessConfig,
    invoked_wrapper: str | Path,
    requested_job: str | None = None,
) -> list[str]:
    jobs = config.data["jobs"]
    if requested_job:
        if requested_job not in jobs:
            raise ValueError(f"Config {config.path} does not define job {requested_job!r}.")
        wrapper = jobs[requested_job].get("wrapper", "")
        if not _relevant_job(wrapper, invoked_wrapper):
            raise ValueError(
                f"Job {requested_job!r} uses wrapper {wrapper}, "
                f"but this command invoked {_wrapper_name(invoked_wrapper)}."
            )
        return [requested_job]

    selected = []
    for name, job in jobs.items():
        wrapper = job.get("wrapper", "") if isinstance(job, dict) else ""
        if not _relevant_job(wrapper, invoked_wrapper):
            continue
        if bool_value(job.get("enabled", True)):
            selected.append(name)
    return selected


def list_configured_jobs(config_path: str | Path, invoked_wrapper: str | Path) -> None:
    config = load_postprocess_config(config_path)
    print(f"Config: {config.path}")
    print(f"Wrapper: {_wrapper_name(invoked_wrapper)}")
    print("Configured jobs:")
    for name, job in config.data["jobs"].items():
        if not isinstance(job, dict) or not _relevant_job(job.get("wrapper", ""), invoked_wrapper):
            continue
        enabled = bool_value(job.get("enabled", True))
        print(
            f"  {name}: task={job.get('task')} files={job.get('files')} "
            f"mode={job.get('mode')} enabled={str(enabled).lower()}"
        )


def _task_command(job: ResolvedJob) -> list[str]:
    command = [sys.executable, job.wrapper, "--task", job.task]
    if job.write_new_files is not None:
        command.extend(["--write-new-files", str(job.write_new_files).lower()])
    return command


def _env(config: PostprocessConfig, job: ResolvedJob, rootfiles: list[str]) -> dict[str, str]:
    return {
        "POSTPROCESS_RESULTS_DIR": str(config.results_dir),
        "POSTPROCESS_MERGED_SUBDIR": config.merged_subdir,
        "POSTPROCESS_SPLIT_SUBDIR": config.split_subdir,
        "POSTPROCESS_INPUT_SUBDIR": job.input_subdir,
        "POSTPROCESS_OUTPUT_SUBDIR": job.output_subdir,
        "POSTPROCESS_ROOTFILES_CSV": ",".join(rootfiles),
    }


def _print_env(env_updates: dict[str, str]) -> None:
    print("Environment:")
    for key in (
        "POSTPROCESS_RESULTS_DIR",
        "POSTPROCESS_MERGED_SUBDIR",
        "POSTPROCESS_SPLIT_SUBDIR",
        "POSTPROCESS_INPUT_SUBDIR",
        "POSTPROCESS_OUTPUT_SUBDIR",
        "POSTPROCESS_ROOTFILES_CSV",
    ):
        print(f"  {key}={env_updates[key]}")


def _print_command(env_updates: dict[str, str], command: list[str]) -> None:
    env_prefix = " ".join(
        f"{key}={shlex.quote(value)}" for key, value in env_updates.items()
    )
    print(f"  {env_prefix} {shlex.join(command)}")


def _groups(job: ResolvedJob) -> list[list[str]]:
    if job.mode == "per_file":
        return [[rootfile] for rootfile in job.rootfiles]
    return [job.rootfiles]


def _print_job_summary(config: PostprocessConfig, job: ResolvedJob, command: list[str]) -> None:
    groups = _groups(job)
    summary_env = _env(config, job, groups[0])
    print(f"Job: {job.name}")
    print(f"Wrapper: {job.wrapper}")
    print(f"Task: {job.task}")
    print(f"Mode: {job.mode}")
    print(f"Input directory: {job.input_dir}")
    print(f"Output directory: {job.output_dir}")
    print(f"Sample set: {job.sample_set}")
    print(f"Selected files: {len(job.rootfiles)}")
    print(f"ROOT invocations: {len(groups)}")
    _print_env(summary_env)
    print("Commands:")
    for group in groups:
        _print_command(_env(config, job, group), command)
    print("No merge/hadd, genconfig, or TREx command is run by this config job.")


def run_configured_postprocessing(
    config_path: str | Path,
    invoked_wrapper: str | Path,
    *,
    dry_run: bool = False,
    job_name: str | None = None,
) -> None:
    config = load_postprocess_config(config_path)
    names = _job_names_for_wrapper(config, invoked_wrapper, job_name)
    if not names:
        print(f"No enabled jobs for wrapper {_wrapper_name(invoked_wrapper)} in {config.path}.")
        return

    for name in names:
        job = _resolve_job(config, name, config.data["jobs"][name])
        command = _task_command(job)
        _print_job_summary(config, job, command)
        if dry_run:
            continue

        for group in _groups(job):
            env = os.environ.copy()
            env.update(_env(config, job, group))
            subprocess.run(command, cwd=config.repo_root, env=env, check=True)
