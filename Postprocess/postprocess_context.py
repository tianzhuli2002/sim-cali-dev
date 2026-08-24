from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
from typing import Any

import yaml
from selection_catalogue import (
    ZLL_PCBT_BY_LABEL,
    require_d1c_parent_pair,
    require_zll_pcbt_interval,
    score_threshold_token,
)


class ConfigError(ValueError):
    pass


class _UniqueKeyLoader(yaml.SafeLoader):
    pass


def _construct_unique_mapping(loader, node, deep=False):
    mapping = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if key in mapping:
            raise ConfigError(f"duplicate YAML key: {key!r}")
        mapping[key] = loader.construct_object(value_node, deep=deep)
    return mapping


_UniqueKeyLoader.add_constructor(
    yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG,
    _construct_unique_mapping,
)


TOPOLOGIES = {"ttbar", "zll"}
JOB_NAMES = {
    "merge",
    "split",
    "flavour_fractions",
    "sv_mass",
    "plots",
    "per_flavour",
    "alt_nom_plots",
    "flavour_yields",
    "b_enhanced_diagnostics",
    "probe_diagnostics",
}


def _mapping(value: Any, key_path: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ConfigError(f"{key_path}: expected a mapping")
    return value


def _reject_unknown(value: dict[str, Any], allowed: set[str], key_path: str) -> None:
    unknown = sorted(set(value) - allowed)
    if unknown:
        raise ConfigError(f"{key_path}.{unknown[0]}: unknown key")


def _strings(value: Any, key_path: str, *, required: bool = True) -> tuple[str, ...]:
    if value is None and not required:
        return ()
    if (
        not isinstance(value, list)
        or not value
        or not all(isinstance(item, str) and item for item in value)
    ):
        raise ConfigError(f"{key_path}: expected a non-empty list of strings")
    if len(set(value)) != len(value):
        raise ConfigError(f"{key_path}: duplicate value")
    return tuple(value)


def _finite_edges(value: Any, key_path: str) -> tuple[float, ...]:
    if not isinstance(value, list) or len(value) < 2:
        raise ConfigError(f"{key_path}: expected at least two numeric edges")
    try:
        edges = tuple(float(edge) for edge in value)
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"{key_path}: values must be numeric") from exc
    if (
        not all(math.isfinite(edge) for edge in edges)
        or any(high <= low for low, high in zip(edges, edges[1:]))
    ):
        raise ConfigError(f"{key_path}: values must be finite and strictly increasing")
    return edges


@dataclass(frozen=True)
class PtScheme:
    name: str
    edges: tuple[float, ...]
    underflow: str = "exclude"
    overflow: str = "exclude"


@dataclass(frozen=True)
class VariableBin:
    low: float
    high: float | None
    label: str


@dataclass(frozen=True)
class PostprocessContext:
    config_path: Path
    repo_root: Path
    data: dict[str, Any]

    @property
    def output_root(self) -> Path:
        return Path(self.data["output_root"]).expanduser()

    @property
    def execution(self) -> dict[str, Any]:
        return self.data["execution"]

    def resolve_output_path(self, value: str | Path) -> Path:
        path = Path(value).expanduser()
        return path if path.is_absolute() else self.output_root / path

    def job_settings(self, name: str, topology: str) -> dict[str, Any]:
        section = self.data["jobs"].get(name, {})
        if topology not in section:
            raise ConfigError(f"jobs.{name}.{topology}: missing configuration")
        return section[topology]

    def merge_settings(self, topology: str) -> dict[str, Any]:
        return self.job_settings("merge", topology)

    def merge_output_names(self, topology: str) -> tuple[str, ...]:
        return tuple(self.merge_settings(topology)["outputs"])

    def merged_dir_for(self, topology: str) -> Path:
        return self.resolve_output_path(self.merge_settings(topology)["output_dir"])

    @property
    def merged_dir(self) -> Path:
        configured = {
            self.resolve_output_path(settings["output_dir"])
            for settings in self.data["jobs"].get("merge", {}).values()
        }
        if not configured:
            raise ConfigError("jobs.merge: no merged directory is configured")
        if len(configured) != 1:
            raise ConfigError(
                "jobs.merge output_dir must be shared by diagnostics; "
                f"got {sorted(map(str, configured))}"
            )
        return configured.pop()

    def split_settings(self, topology: str) -> dict[str, Any]:
        return self.job_settings("split", topology)

    def split_files(self, topology: str) -> tuple[str, ...]:
        settings = self.split_settings(topology)
        explicit = settings.get("files")
        merge = self.data["jobs"].get("merge", {})
        if topology in merge:
            if explicit is not None:
                raise ConfigError(
                    f"jobs.split.{topology}.files duplicates jobs.merge.{topology}.outputs; "
                    "remove it"
                )
            return self.merge_output_names(topology)
        return _strings(explicit, f"jobs.split.{topology}.files")

    def split_input_dir(self, topology: str) -> Path:
        return self.resolve_output_path(self.split_settings(topology)["input_dir"])

    def split_output_dir(self, topology: str) -> Path:
        return self.resolve_output_path(self.split_settings(topology)["output_dir"])

    def binning(self, name: str) -> tuple[float, ...]:
        values = self.data["binning"].get(name)
        if values is None:
            raise ConfigError(f"binning.{name}: missing configuration")
        return _finite_edges(values, f"binning.{name}")

    def split_schemes(self, topology: str) -> tuple[PtScheme, ...]:
        schemes = self.split_settings(topology)["pt_schemes"]
        return tuple(
            PtScheme(name=name, edges=self.binning(reference))
            for name, reference in schemes.items()
        )

    def score_split(self, topology: str) -> dict[str, Any] | None:
        return self.split_settings(topology).get("score_split")

    def variable_bins(self, topology: str, name: str) -> tuple[VariableBin, ...]:
        values = self.split_settings(topology).get("variable_bins", {}).get(name)
        if values is None:
            raise ConfigError(f"jobs.split.{topology}.variable_bins.{name}: missing configuration")
        return _parse_variable_bins(values, f"jobs.split.{topology}.variable_bins.{name}")

    def resolve_merged_file(self, value: str | Path) -> Path:
        path = Path(value).expanduser()
        return path if path.is_absolute() else self.merged_dir / path

    def wmax_category_partitions(self) -> tuple[tuple[str, ...], ...]:
        raw = self.data.get("b_enhanced", {}).get("wmax_category_partitions", [])
        return tuple(tuple(str(wp) for wp in partition) for partition in raw)


def _finite_values(value: Any, key_path: str) -> tuple[float, ...]:
    if not isinstance(value, list) or not value:
        raise ConfigError(f"{key_path}: expected a non-empty list of finite numbers")
    result = []
    for index, item in enumerate(value):
        if isinstance(item, bool):
            raise ConfigError(f"{key_path}[{index}]: finite number required")
        try:
            parsed = float(item)
        except (TypeError, ValueError) as exc:
            raise ConfigError(f"{key_path}[{index}]: finite number required") from exc
        if not math.isfinite(parsed):
            raise ConfigError(f"{key_path}[{index}]: finite number required")
        result.append(parsed)
    if len(set(result)) != len(result):
        raise ConfigError(f"{key_path}: duplicate threshold")
    return tuple(result)


def _parse_variable_bins(raw: Any, key_path: str) -> tuple[VariableBin, ...]:
    if not isinstance(raw, list) or not raw:
        raise ConfigError(f"{key_path}: expected a non-empty list")
    result = []
    labels = set()
    previous_high: float | None = None
    for index, item in enumerate(raw):
        value = _mapping(item, f"{key_path}[{index}]")
        _reject_unknown(value, {"low", "high", "label"}, f"{key_path}[{index}]")
        label = value.get("label")
        if not isinstance(label, str) or not label:
            raise ConfigError(f"{key_path}[{index}].label: required")
        if label in labels:
            raise ConfigError(f"{key_path}[{index}].label: duplicate label {label!r}")
        try:
            low = float(value["low"])
            high_value = value.get("high")
            high = None if high_value is None else float(high_value)
        except (KeyError, TypeError, ValueError) as exc:
            raise ConfigError(f"{key_path}[{index}]: finite interval required") from exc
        if not math.isfinite(low) or (
            high is not None and (not math.isfinite(high) or high <= low)
        ):
            raise ConfigError(f"{key_path}[{index}]: invalid interval")
        if previous_high is not None and low < previous_high:
            raise ConfigError(f"{key_path}[{index}]: overlapping intervals")
        if previous_high is None and index:
            raise ConfigError(f"{key_path}[{index}]: interval after open final interval")
        result.append(VariableBin(low, high, label))
        labels.add(label)
        previous_high = high
    return tuple(result)


def _validate_merge(topology: str, raw: Any) -> None:
    path = f"jobs.merge.{topology}"
    value = _mapping(raw, path)
    _reject_unknown(value, {"source_dir", "output_dir", "outputs"}, path)
    for key in ("source_dir", "output_dir"):
        if not isinstance(value.get(key), str) or not value[key]:
            raise ConfigError(f"{path}.{key}: required")
    outputs = _mapping(value.get("outputs"), f"{path}.outputs")
    if not outputs:
        raise ConfigError(f"{path}.outputs: at least one output is required")
    for output, raw_output in outputs.items():
        output_path = f"{path}.outputs.{output}"
        if not isinstance(output, str) or not output.endswith(".root"):
            raise ConfigError(f"{path}.outputs: output names must end in .root")
        entry = _mapping(raw_output, output_path)
        _reject_unknown(entry, {"source_dir", "output_dir", "inputs", "datasets"}, output_path)
        has_inputs = "inputs" in entry
        has_datasets = "datasets" in entry
        if has_inputs == has_datasets:
            raise ConfigError(f"{output_path}: provide exactly one of inputs or datasets")
        if has_inputs:
            _strings(entry["inputs"], f"{output_path}.inputs")
        else:
            datasets = _mapping(entry["datasets"], f"{output_path}.datasets")
            _reject_unknown(datasets, {"prefix", "dsids", "periods"}, f"{output_path}.datasets")
            if not isinstance(datasets.get("prefix"), str) or not datasets["prefix"]:
                raise ConfigError(f"{output_path}.datasets.prefix: required")
            dsids = datasets.get("dsids")
            if not isinstance(dsids, list) or not dsids:
                raise ConfigError(f"{output_path}.datasets.dsids: non-empty list required")
            if len({str(value) for value in dsids}) != len(dsids):
                raise ConfigError(f"{output_path}.datasets.dsids: duplicate value")
            _strings(datasets.get("periods"), f"{output_path}.datasets.periods")


def _validate_split(topology: str, raw: Any, jobs: dict[str, Any], binning: dict[str, Any]) -> None:
    path = f"jobs.split.{topology}"
    value = _mapping(raw, path)
    _reject_unknown(
        value,
        {
            "input_dir",
            "output_dir",
            "files",
            "pt_schemes",
            "variable_bins",
            "score_split",
        },
        path,
    )
    for key in ("input_dir", "output_dir"):
        if not isinstance(value.get(key), str) or not value[key]:
            raise ConfigError(f"{path}.{key}: required")
    if topology in jobs.get("merge", {}):
        if "files" in value:
            raise ConfigError(f"{path}.files duplicates jobs.merge.{topology}.outputs; remove it")
    else:
        _strings(value.get("files"), f"{path}.files")
    schemes = _mapping(value.get("pt_schemes"), f"{path}.pt_schemes")
    if not schemes:
        raise ConfigError(f"{path}.pt_schemes: at least one scheme required")
    if topology == "ttbar" and len(schemes) != 1:
        raise ConfigError(
            f"{path}.pt_schemes: ttbar requires exactly one probe-pT scheme"
        )
    for name, reference in schemes.items():
        if not isinstance(name, str) or not name:
            raise ConfigError(f"{path}.pt_schemes: non-empty names required")
        if not isinstance(reference, str) or reference not in binning:
            raise ConfigError(f"{path}.pt_schemes.{name}: unknown binning reference {reference!r}")
    variables = _mapping(value.get("variable_bins", {}), f"{path}.variable_bins")
    for name, bins in variables.items():
        _parse_variable_bins(bins, f"{path}.variable_bins.{name}")
    score = value.get("score_split")
    if score is not None:
        score_path = f"{path}.score_split"
        score = _mapping(score, score_path)
        parent_key = "parent_pairs" if topology == "ttbar" else "parent_intervals"
        expected_score = "d1c" if topology == "ttbar" else "c_vs_light"
        _reject_unknown(score, {"score", "threshold", parent_key}, score_path)
        if score.get("score") != expected_score:
            raise ConfigError(f"{score_path}.score must be {expected_score}")
        try:
            threshold = float(score["threshold"])
            score_threshold_token(threshold)
        except (KeyError, TypeError, ValueError) as exc:
            raise ConfigError(f"{score_path}.threshold: finite value in [0,1] required") from exc
        parents = _strings(score.get(parent_key), f"{score_path}.{parent_key}")
        try:
            for parent in parents:
                (require_d1c_parent_pair if topology == "ttbar" else require_zll_pcbt_interval)(parent)
        except ValueError as exc:
            raise ConfigError(f"{score_path}.{parent_key}: {exc}") from exc

def _validate_diagnostic_job(
    name: str,
    topology: str,
    raw: Any,
    jobs: dict[str, Any],
    binning: dict[str, Any],
) -> None:
    allowed = {
        "flavour_fractions": {"input_file", "output_root", "output_dir"},
        "sv_mass": {"input_file", "output_dir"},
        "plots": {"input_dir", "output_dir", "working_dir", "config_template", "extraction_input", "extracted_flavour_files"},
        "per_flavour": {"input_file", "output_dir"},
        "flavour_yields": {"nominal", "alternative", "output_dir", "yvar", "channel"},
        "b_enhanced_diagnostics": {
            "input_dir", "nominal", "alternative", "data", "backgrounds", "pt_binning",
            "scans", "output_dir", "formats",
        },
        "probe_diagnostics": {
            "input_dir", "nominal", "alternative", "data", "backgrounds",
            "diagnostic_selections", "scores", "thresholds", "output_dir",
        },
    }
    path = f"jobs.{name}.{topology}"
    entry = _mapping(raw, path)
    _reject_unknown(entry, allowed[name], path)
    if name == "plots":
        required = {"input_dir", "output_dir", "working_dir", "config_template"}
        if topology == "zll":
            required |= {"extraction_input", "extracted_flavour_files"}
        missing = sorted(key for key in required if not entry.get(key))
        if missing:
            raise ConfigError(f"{path}: missing required settings {missing}")
        return
    if name == "b_enhanced_diagnostics":
        required = {
            "input_dir", "nominal", "alternative", "data", "backgrounds", "pt_binning",
            "scans", "output_dir", "formats",
        }
        missing = sorted(key for key in required if key not in entry)
        if missing:
            raise ConfigError(f"{path}: missing required settings {missing}")
        for key in ("input_dir", "nominal", "alternative", "data", "pt_binning", "output_dir"):
            if not isinstance(entry[key], str) or not entry[key]:
                raise ConfigError(f"{path}.{key}: non-empty string required")
        if entry["pt_binning"] not in binning:
            raise ConfigError(f"{path}.pt_binning: unknown binning reference {entry['pt_binning']!r}")
        _strings(entry["backgrounds"], f"{path}.backgrounds")
        formats = _strings(entry["formats"], f"{path}.formats")
        unsupported = sorted(set(formats) - {"pdf", "png"})
        if unsupported:
            raise ConfigError(f"{path}.formats: unsupported format(s) {unsupported}")
        scans = _mapping(entry["scans"], f"{path}.scans")
        expected = {"bhad_range", "min_w_range", "max_w_range", "mult3"}
        _reject_unknown(scans, expected, f"{path}.scans")
        if set(scans) != expected:
            raise ConfigError(
                f"{path}.scans: bhad_range, min_w_range, max_w_range and mult3 are required"
            )
        for key in ("bhad_range", "min_w_range", "max_w_range"):
            values = _finite_values(scans[key], f"{path}.scans.{key}")
            if len(values) != 2 or values[1] <= values[0]:
                raise ConfigError(f"{path}.scans.{key}: expected [low, high] with high > low")
        _finite_values(scans["mult3"], f"{path}.scans.mult3")
        return
    if name == "probe_diagnostics":
        required = {
            "input_dir", "nominal", "alternative", "data", "backgrounds",
            "diagnostic_selections", "scores", "output_dir",
        }
        if topology == "zll":
            required.add("thresholds")
        missing = sorted(required - set(entry))
        if missing:
            raise ConfigError(f"{path}: missing required settings {missing}")
        for key in ("input_dir", "nominal", "alternative", "data", "output_dir"):
            if not isinstance(entry[key], str) or not entry[key]:
                raise ConfigError(f"{path}.{key}: non-empty string required")
        _strings(entry["backgrounds"], f"{path}.backgrounds")
        selections = _strings(entry["diagnostic_selections"], f"{path}.diagnostic_selections")
        allowed_selections = (
            {"Base", "WAnti90"} if topology == "ttbar" else
            {"Base", *ZLL_PCBT_BY_LABEL}
        )
        if not set(selections) <= allowed_selections:
            raise ConfigError(f"{path}.diagnostic_selections: unsupported selection")
        scores = _strings(entry["scores"], f"{path}.scores")
        allowed_scores = (
            {"pc", "cvsb", "log_c_over_b", "c_vs_light"} if topology == "ttbar" else
            {"pc", "c_vs_u", "c_vs_light", "log_c_over_light"}
        )
        if not set(scores) <= allowed_scores:
            raise ConfigError(f"{path}.scores: unsupported score")
        if topology == "zll":
            thresholds = _mapping(entry["thresholds"], f"{path}.thresholds")
            if set(thresholds) != set(scores):
                raise ConfigError(f"{path}.thresholds must define exactly the requested scores")
            for score in scores:
                _finite_values(thresholds[score], f"{path}.thresholds.{score}")
        return


def _validate_alt_nom(jobs: dict[str, Any]) -> None:
    if "alt_nom_plots" not in jobs:
        return
    for topology, profiles in _mapping(jobs["alt_nom_plots"], "jobs.alt_nom_plots").items():
        if topology not in TOPOLOGIES:
            raise ConfigError(f"jobs.alt_nom_plots.{topology}: unsupported topology")
        for profile, raw in _mapping(profiles, f"jobs.alt_nom_plots.{topology}").items():
            path = f"jobs.alt_nom_plots.{topology}.{profile}"
            entry = _mapping(raw, path)
            _reject_unknown(
                entry,
                {"nominal", "alternative", "backgrounds", "histogram", "output", "title"},
                path,
            )
            backgrounds = entry.get("backgrounds", [])
            if not isinstance(backgrounds, list) or any(
                not isinstance(item, str) or not item for item in backgrounds
            ):
                raise ConfigError(f"{path}.backgrounds: expected a list of file paths")


def load_context(
    path: str | Path,
    *,
    required_job: str | None = None,
    required_topology: str | None = None,
) -> PostprocessContext:
    config_path = Path(path).expanduser().resolve()
    with config_path.open() as handle:
        data = _mapping(yaml.load(handle, Loader=_UniqueKeyLoader), "config")

    _reject_unknown(
        data, {"output_root", "execution", "binning", "b_enhanced", "jobs"}, "config"
    )
    if not isinstance(data.get("output_root"), str) or not data["output_root"]:
        raise ConfigError("output_root: required")

    execution = _mapping(data.get("execution"), "execution")
    _reject_unknown(
        execution,
        {"hadd_jobs", "request_memory", "condor_jobs_dir", "condor_logs_dir", "hadd_setup"},
        "execution",
    )
    if not isinstance(execution.get("hadd_jobs"), int) or execution["hadd_jobs"] < 1:
        raise ConfigError("execution.hadd_jobs: positive integer required")
    if not isinstance(execution.get("request_memory"), str) or not execution["request_memory"]:
        raise ConfigError("execution.request_memory: required")
    for key in ("condor_jobs_dir", "condor_logs_dir", "hadd_setup"):
        if not isinstance(execution.get(key), str) or not execution[key]:
            raise ConfigError(f"execution.{key}: required")

    binning = _mapping(data.get("binning"), "binning")
    if not binning:
        raise ConfigError("binning: at least one named binning is required")
    for name, edges in binning.items():
        if not isinstance(name, str) or not name:
            raise ConfigError("binning: non-empty names required")
        _finite_edges(edges, f"binning.{name}")

    b_enhanced = _mapping(data.get("b_enhanced", {}), "b_enhanced")
    _reject_unknown(b_enhanced, {"wmax_category_partitions"}, "b_enhanced")
    partitions = b_enhanced.get("wmax_category_partitions", [])
    if not isinstance(partitions, list):
        raise ConfigError("b_enhanced.wmax_category_partitions: expected a list")
    seen_partitions = set()
    for index, partition in enumerate(partitions):
        parsed = _strings(
            partition,
            f"b_enhanced.wmax_category_partitions[{index}]",
        )
        if parsed in seen_partitions:
            raise ConfigError(
                "b_enhanced.wmax_category_partitions: duplicate partition "
                f"{list(parsed)}"
            )
        seen_partitions.add(parsed)


    jobs = _mapping(data.get("jobs"), "jobs")
    _reject_unknown(jobs, JOB_NAMES, "jobs")

    if (required_job is None) != (required_topology is None):
        raise ConfigError("required_job and required_topology must be provided together")

    selected_jobs = jobs.items() if required_job is None else ((required_job, jobs.get(required_job)),)
    for name, section_raw in selected_jobs:
        if name not in JOB_NAMES:
            raise ConfigError(f"jobs.{name}: unsupported job")
        section = _mapping(section_raw, f"jobs.{name}")
        topologies = section.items() if required_topology is None else ((required_topology, section.get(required_topology)),)
        for topology, raw in topologies:
            if topology not in TOPOLOGIES:
                raise ConfigError(f"jobs.{name}.{topology}: unsupported topology")
            if raw is None:
                raise ConfigError(f"jobs.{name}.{topology}: missing configuration")
            if name == "merge":
                _validate_merge(topology, raw)
            elif name == "split":
                _validate_split(topology, raw, jobs, binning)
            elif name == "alt_nom_plots":
                # Profiles are one level deeper and are validated below.
                pass
            else:
                _validate_diagnostic_job(name, topology, raw, jobs, binning)

    _validate_alt_nom(jobs)

    return PostprocessContext(
        config_path=config_path,
        repo_root=Path(__file__).resolve().parents[1],
        data=data,
    )
