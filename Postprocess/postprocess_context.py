from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
from typing import Any

import yaml


TOPOLOGIES = {"ttbar", "zll"}
TOP_LEVEL_KEYS = {
    "paths", "raw_inputs", "execution", "pt_schemes",
    "samples", "jobs",
}
PATH_KEYS = {
    "results_dir", "merged_subdir", "split_subdir", "plots_subdir",
    "logs_subdir", "condor_jobs_dir", "condor_logs_dir", "hadd_setup",
    "trex_plot_output_dir",
}
EXECUTION_KEYS = {"merge_default", "hadd_jobs", "trex_command"}
SCHEME_KEYS = {"edges", "underflow", "overflow"}
SAMPLE_KEYS = {"merged", "optional", "diagnostic_input"}
JOB_NAMES = {
    "flavour_fractions", "sv_mass", "plots", "check_outputs",
    "per_flavour", "alt_nom_plots", "flavour_yields",
}
JOB_ENTRY_KEYS = {
    "flavour_fractions": {"input_file", "output_root", "output_dir", "formats"},
    "sv_mass": {"input_file", "output_dir"},
    "plots": {
        "input_dir", "output_dir", "working_dir", "config_template",
        "extracted_flavour_files", "extract_command",
    },
    "check_outputs": {"directory"},
    "per_flavour": {"input_file", "output_dir"},
    "flavour_yields": {"nominal", "alternative", "output_dir", "yvar", "channel"},
}
ALT_PROFILE_KEYS = {"nominal", "alternative", "histogram", "output", "title"}


class ConfigError(ValueError):
    pass


def _mapping(value: Any, key_path: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ConfigError(f"{key_path}: expected a mapping")
    return value


def _reject_unknown(value: dict[str, Any], allowed: set[str], key_path: str) -> None:
    unknown = sorted(set(value) - allowed)
    if unknown:
        raise ConfigError(f"{key_path}.{unknown[0]}: unknown key")


def _string_list(value: Any, key_path: str) -> tuple[str, ...]:
    if value is None:
        return ()
    if not isinstance(value, list) or not all(isinstance(item, str) and item for item in value):
        raise ConfigError(f"{key_path}: expected a list of non-empty strings")
    return tuple(value)


@dataclass(frozen=True)
class PtScheme:
    name: str
    edges: tuple[float, ...]
    underflow: str
    overflow: str


@dataclass(frozen=True)
class PostprocessContext:
    config_path: Path
    repo_root: Path
    data: dict[str, Any]
    schemes: dict[str, PtScheme]

    @property
    def results_dir(self) -> Path:
        return Path(self.data["paths"]["results_dir"]).expanduser()

    def path_setting(self, key: str) -> Path:
        return Path(self.data["paths"][key]).expanduser()

    def result_subdir(self, key: str) -> Path:
        return self.results_dir / str(self.data["paths"][key]).strip("/")

    @property
    def merged_dir(self) -> Path:
        return self.result_subdir("merged_subdir")

    @property
    def split_dir(self) -> Path:
        return self.result_subdir("split_subdir")

    @property
    def plots_dir(self) -> Path:
        return self.result_subdir("plots_subdir")

    def raw_input(self, topology: str) -> Path:
        return Path(self.data["raw_inputs"][topology]).expanduser()

    def sample_files(self, topology: str, *, optional: bool = False) -> tuple[str, ...]:
        key = "optional" if optional else "merged"
        return tuple(self.data["samples"][topology].get(key, ()))

    def diagnostic_input(self, topology: str) -> str:
        return str(self.data["samples"][topology]["diagnostic_input"])

    def job_settings(self, name: str, topology: str) -> dict[str, Any]:
        section = self.data["jobs"].get(name, {})
        if topology not in section:
            raise ConfigError(f"jobs.{name}.{topology}: missing configuration")
        return section[topology]

    def resolve_result_path(self, value: str | Path) -> Path:
        path = Path(value).expanduser()
        return path if path.is_absolute() else self.results_dir / path

    def resolve_merged_file(self, value: str | Path) -> Path:
        path = Path(value).expanduser()
        return path if path.is_absolute() else self.merged_dir / path


def _validate_scheme(name: str, raw: Any) -> PtScheme:
    value = _mapping(raw, f"pt_schemes.{name}")
    _reject_unknown(value, SCHEME_KEYS, f"pt_schemes.{name}")
    edges = value.get("edges")
    if not isinstance(edges, list) or len(edges) < 2:
        raise ConfigError(f"pt_schemes.{name}.edges: expected at least two values")
    try:
        parsed = tuple(float(edge) for edge in edges)
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"pt_schemes.{name}.edges: values must be numeric") from exc
    if not all(math.isfinite(edge) for edge in parsed):
        raise ConfigError(f"pt_schemes.{name}.edges: values must be finite")
    if any(high <= low for low, high in zip(parsed, parsed[1:])):
        raise ConfigError(f"pt_schemes.{name}.edges: values must be strictly increasing")
    underflow = str(value.get("underflow", "exclude"))
    overflow = str(value.get("overflow", "exclude"))
    if underflow != "exclude":
        raise ConfigError(
            f"pt_schemes.{name}.underflow: must be 'exclude'"
        )
    if overflow not in {"exclude", "include_final"}:
        raise ConfigError(
            f"pt_schemes.{name}.overflow: must be 'exclude' or 'include_final'"
        )
    return PtScheme(name, parsed, underflow, overflow)


def _validate_jobs(raw_jobs: Any) -> dict[str, Any]:
    jobs = _mapping(raw_jobs, "jobs")
    _reject_unknown(jobs, JOB_NAMES, "jobs")
    for name, raw_topologies in jobs.items():
        topologies = _mapping(raw_topologies, f"jobs.{name}")
        _reject_unknown(topologies, TOPOLOGIES, f"jobs.{name}")
        for topology, raw_settings in topologies.items():
            settings = _mapping(raw_settings, f"jobs.{name}.{topology}")
            if name == "alt_nom_plots":
                if not settings:
                    raise ConfigError(f"jobs.{name}.{topology}: at least one profile is required")
                for profile, raw_profile in settings.items():
                    profile_settings = _mapping(
                        raw_profile, f"jobs.{name}.{topology}.{profile}"
                    )
                    _reject_unknown(
                        profile_settings, ALT_PROFILE_KEYS,
                        f"jobs.{name}.{topology}.{profile}",
                    )
                    for key in ("nominal", "alternative", "histogram", "output"):
                        if not profile_settings.get(key):
                            raise ConfigError(
                                f"jobs.{name}.{topology}.{profile}.{key}: required"
                            )
                continue
            _reject_unknown(settings, JOB_ENTRY_KEYS[name], f"jobs.{name}.{topology}")
    return jobs


def load_context(path: str | Path) -> PostprocessContext:
    config_path = Path(path).expanduser().resolve()
    with config_path.open() as handle:
        raw = yaml.safe_load(handle)
    data = _mapping(raw, "config")
    _reject_unknown(data, TOP_LEVEL_KEYS, "config")
    paths = _mapping(data.get("paths"), "paths")
    _reject_unknown(paths, PATH_KEYS, "paths")
    required_paths = {
        "results_dir", "merged_subdir", "split_subdir", "plots_subdir",
        "logs_subdir", "condor_jobs_dir", "condor_logs_dir", "hadd_setup",
        "trex_plot_output_dir",
    }
    for key in sorted(required_paths):
        if not paths.get(key):
            raise ConfigError(f"paths.{key}: required")

    raw_inputs = _mapping(data.get("raw_inputs"), "raw_inputs")
    _reject_unknown(raw_inputs, TOPOLOGIES, "raw_inputs")
    for topology in TOPOLOGIES:
        if not raw_inputs.get(topology):
            raise ConfigError(f"raw_inputs.{topology}: required")

    execution = _mapping(data.get("execution"), "execution")
    _reject_unknown(execution, EXECUTION_KEYS, "execution")
    if execution.get("merge_default", "condor") != "condor":
        raise ConfigError("execution.merge_default: must be 'condor'")
    if not isinstance(execution.get("hadd_jobs", 8), int) or execution.get("hadd_jobs", 8) < 1:
        raise ConfigError("execution.hadd_jobs: expected a positive integer")
    trex = execution.get("trex_command")
    if not isinstance(trex, list) or not trex or not all(isinstance(x, str) and x for x in trex):
        raise ConfigError("execution.trex_command: expected a non-empty command list")

    schemes_raw = _mapping(data.get("pt_schemes"), "pt_schemes")
    schemes = {name: _validate_scheme(name, value) for name, value in schemes_raw.items()}
    for required in ("common", "zll_native"):
        if required not in schemes:
            raise ConfigError(f"pt_schemes.{required}: required")

    samples = _mapping(data.get("samples"), "samples")
    _reject_unknown(samples, TOPOLOGIES, "samples")
    for topology in TOPOLOGIES:
        settings = _mapping(samples.get(topology), f"samples.{topology}")
        _reject_unknown(settings, SAMPLE_KEYS, f"samples.{topology}")
        merged = _string_list(settings.get("merged"), f"samples.{topology}.merged")
        optional = _string_list(settings.get("optional", []), f"samples.{topology}.optional")
        if not merged:
            raise ConfigError(f"samples.{topology}.merged: at least one file is required")
        if len(set((*merged, *optional))) != len(merged) + len(optional):
            raise ConfigError(f"samples.{topology}: duplicate required/optional filename")
        if not settings.get("diagnostic_input"):
            raise ConfigError(f"samples.{topology}.diagnostic_input: required")

    data["jobs"] = _validate_jobs(data.get("jobs"))
    repo_root = Path(__file__).resolve().parents[1]
    return PostprocessContext(config_path, repo_root, data, schemes)
