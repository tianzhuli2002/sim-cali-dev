"""The validated Postprocess configuration (postprocess.yml): paths, samples, merge families and split settings."""
from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import re
from typing import Any

import yaml
from sample_naming import RUN_PERIODS, SOURCE_REGISTRY, split_name
from selection_catalogue import (
    require_blep_parent,
    require_blep_score,
    require_blep_score_edge,
    ZLL_PCBT_BY_LABEL,
    require_raw_gn2_parent_pair,
    require_wprobe_score,
    require_wprobe_score_parent_pair,
    require_wprobe_score_edge,
    require_selection,
    require_zll_score_edge,
    zll_pcbt_interval_labels,
    score_family_token,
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


TOPOLOGIES = {"ttbar", "zll", "dilepton", "wc"}
JOB_NAMES = {
    "merge",
    "split",
    "b_enhanced_diagnostics",
    "probe_diagnostics",
}


def select_files(names, *, period: str | None = None, only: str | None = None, what: str) -> tuple[str, ...]:
    """The configured files of one run period (None: every period), or just `only` (--only)."""
    selected = tuple(name for name in names if period is None or split_name(name)[1] == period)
    if only is not None:
        if only not in names:
            raise ConfigError(f"--only {only!r} is not an exact configured {what}")
        if only not in selected:
            raise ConfigError(f"--only {only!r} is a {split_name(only)[1]} file, not {period}")
        return (only,)
    if not selected:
        raise ConfigError(f"no configured {what} for {period}")
    return selected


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
class ScoreVariant:
    name: str
    mode: str
    edges: tuple[float, ...]
    # Usually a variant applies to the projection's parent set.  Keeping an
    # optional explicit subset lets the development superset retain binary
    # candidates in both useful Zll intervals while testing a multi-bin
    # candidate in one selected interval.
    parents: tuple[str, ...] = ()
    invalid: str = "separate"


@dataclass(frozen=True)
class WProbeScoreSplit:
    """One explicit W-probe score family emitted beside ordinary templates."""

    name: str
    score: str
    parents: tuple[str, ...]
    mode: str
    edges: tuple[float, ...]
    invalid: str = "separate"


@dataclass(frozen=True)
class BlepScoreSplit:
    """One exact bLep score family emitted beside ordinary electron templates."""

    name: str
    score: str
    selection: str
    parents: tuple[str, ...]
    mode: str
    edges: tuple[float, ...]
    invalid: str = "separate"


@dataclass(frozen=True)
class ScoreProjection:
    score: str
    parents: tuple[str, ...]
    # ``thresholds`` remains the compact legacy representation used by the
    # maintained binary Zll split.  ``variants`` distinguishes independent
    # binary candidates from one multi-bin categorisation.
    thresholds: tuple[float, ...] = ()
    variants: tuple[ScoreVariant, ...] = ()
    # Keep the historical native-only default while allowing the same score
    # definition to be requested independently on the common simultaneous-fit
    # grid.  The parent remains continuous-pT; this is only output routing.
    pt_schemes: tuple[str, ...] = ("native",)

    def resolved_variants(self) -> tuple[ScoreVariant, ...]:
        if self.variants:
            return self.variants
        return tuple(
            ScoreVariant(f"binary_{score_threshold_token(value)}", "binary", (value,), ())
            for value in self.thresholds
        )


@dataclass(frozen=True)
class PostprocessContext:
    config_path: Path
    repo_root: Path
    data: dict[str, Any]
    output_root_override: Path | None = None

    @property
    def output_root(self) -> Path:
        if self.output_root_override is not None:
            return self.output_root_override
        path = Path(self.data["output_root"]).expanduser()
        return path if path.is_absolute() else (self.config_path.parent / path).resolve()

    @property
    def execution(self) -> dict[str, Any]:
        return self.data["execution"]

    def resolve_output_path(self, value: str | Path) -> Path:
        path = Path(value).expanduser()
        return path if path.is_absolute() else self.output_root / path

    def resolve_config_path(self, value: str | Path) -> Path:
        """Resolve a repository resource relative to the selected YAML file."""
        path = Path(value).expanduser()
        return path if path.is_absolute() else (self.config_path.parent / path).resolve()

    def job_settings(self, name: str, topology: str) -> dict[str, Any]:
        section = (self.data["samples"] if name == "merge" else self.data["projections"] if name == "split" else self.data.get("diagnostics", {}).get(name, {}))
        if topology not in section:
            raise ConfigError(f"jobs.{name}.{topology}: missing configuration")
        return section[topology]

    def merge_settings(self, topology: str) -> dict[str, Any]:
        return self.job_settings("merge", topology)

    def merge_output_names(self, topology: str) -> tuple[str, ...]:
        return tuple(self.merge_settings(topology)["outputs"])

    def merged_dir_for(self, topology: str) -> Path:
        return self.resolve_output_path(self.merge_settings(topology)["output_dir"])

    def split_settings(self, topology: str) -> dict[str, Any]:
        return self.job_settings("split", topology)

    def split_files(self, topology: str) -> tuple[str, ...]:
        settings = self.split_settings(topology)
        explicit = settings.get("files")
        merge = self.data["samples"]
        if topology in merge:
            if explicit is not None:
                raise ConfigError(
                    f"projections.{topology}.files duplicates samples.{topology}.outputs; "
                    "remove it"
                )
            return self.merge_output_names(topology)
        return _strings(explicit, f"projections.{topology}.files")

    def split_factor_products(self, topology: str, filename: str) -> dict[str, dict]:
        """wc: the generator_factors products that make-inputs writes beside the projections of `filename`."""
        return self.split_settings(topology).get("generator_factors", {}).get(filename, {})

    def split_input_dir(self, topology: str) -> Path:
        return self.resolve_output_path(self.split_settings(topology)["input_dir"])

    def split_output_dir(self, topology: str) -> Path:
        return self.resolve_output_path(self.split_settings(topology)["output_dir"])

    def split_is_data(self, topology: str, filename: str) -> bool:
        """Return the explicit data/MC role for a configured merged file."""
        settings = self.split_settings(topology)
        data_files = tuple(settings["data_files"])
        if filename not in self.split_files(topology):
            raise ConfigError(
                f"{filename!r} is not a configured {topology} split input"
            )
        return filename in data_files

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

    def split_selections(self, topology: str) -> tuple[str, ...]:
        """Return the configured fit-approved ttbar derived selections."""
        return tuple(self.split_settings(topology).get("derived_selections", ()))

    def split_raw_gn2_pairs(self, topology: str) -> tuple[str, ...]:
        if topology != "ttbar":
            return ()
        return tuple(
            self.split_settings(topology).get(
                "raw_gn2_pairs", ("65x100", "100x65", "65x90", "90x65"),
            )
        )

    def split_balanced_pt_bins(self, topology: str) -> tuple[tuple[float, float], ...]:
        return tuple((float(low), float(high))
                     for low, high in self.split_settings(topology).get("balanced_pt_bins", ()))

    def split_wprobe_leptons(self, topology: str) -> tuple[str, ...]:
        """Lepton channels whose W pairs are projected, each under its own region names."""
        return tuple(self.split_settings(topology).get("wprobe_leptons", ("muon",)))

    def split_wprobe_score_splits(self, topology: str) -> tuple[WProbeScoreSplit, ...]:
        if topology != "ttbar":
            return ()
        result = []
        for entry in self.split_settings(topology).get("wprobe_score_splits", ()):
            score = entry["score"]
            parents = tuple(entry["parents"])
            mode = entry["mode"]
            edges = tuple(float(value) for value in entry["edges"])
            result.append(
                WProbeScoreSplit(
                    name=score_family_token(score, parents, mode, edges),
                    score=score,
                    parents=parents,
                    mode=mode,
                    edges=edges,
                    invalid=entry.get("invalid", "separate"),
                )
            )
        return tuple(result)

    def split_blep_score_splits(self, topology: str) -> tuple[BlepScoreSplit, ...]:
        if topology != "ttbar":
            return ()
        result = []
        for entry in self.split_settings(topology).get("blep_score_splits", ()):
            score = entry["score"]
            parents = tuple(str(parent) for parent in entry["parents"])
            mode = entry["mode"]
            edges = tuple(float(value) for value in entry["edges"])
            result.append(
                BlepScoreSplit(
                    name=score_family_token(score, parents, mode, edges),
                    score=score,
                    selection=entry.get("selection", "WAnti90"),
                    parents=parents,
                    mode=mode,
                    edges=edges,
                    invalid=entry.get("invalid", "separate"),
                )
            )
        return tuple(result)

    def split_score_projections(self, topology: str) -> tuple[ScoreProjection, ...]:
        if topology != "zll":
            return ()
        configured = self.split_settings(topology).get("score_splits", {})
        projections = []
        for score, settings in configured.items():
            variants = tuple(
                ScoreVariant(
                    name=variant["name"],
                    mode=variant["mode"],
                    edges=tuple(float(value) for value in variant["edges"]),
                    parents=tuple(variant.get("parents", ())),
                    invalid=variant.get("invalid", "separate"),
                )
                for variant in settings.get("variants", ())
            )
            projections.append(
                ScoreProjection(
                    score=score,
                    parents=tuple(settings["parents"]),
                    thresholds=tuple(float(value) for value in settings.get("thresholds", ())),
                    variants=variants,
                    pt_schemes=tuple(settings.get("pt_schemes", ("native",))),
                )
            )
        return tuple(projections)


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
    if any(high <= low for low, high in zip(result, result[1:])):
        raise ConfigError(f"{key_path}: values must be strictly increasing")
    return tuple(result)


_SCORE_MODES = {"binary", "multi_bin", "ordered", "ordered_count"}
_SAFE_VARIANT_NAME = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")


def _score_variants(value: Any, key_path: str, *, allow_ordered: bool) -> tuple[ScoreVariant, ...]:
    variants = value
    if not isinstance(variants, list) or not variants:
        raise ConfigError(f"{key_path}: expected a non-empty list of variants")
    result = []
    names = set()
    signatures = set()
    for index, raw in enumerate(variants):
        item_path = f"{key_path}[{index}]"
        item = _mapping(raw, item_path)
        _reject_unknown(item, {"name", "mode", "edges", "parents", "invalid"}, item_path)
        # ``name`` is a legacy diagnostic label.  It is accepted while old
        # settings are retired, but the projection identity is derived from
        # score/parents/mode/edges below and never from this alias.
        name = item.get("name")
        if name is not None:
            if not isinstance(name, str) or not _SAFE_VARIANT_NAME.fullmatch(name):
                raise ConfigError(f"{item_path}.name: safe non-empty token required")
            if name in names:
                raise ConfigError(f"{key_path}: duplicate variant name {name!r}")
            names.add(name)
        mode = item.get("mode")
        if mode not in _SCORE_MODES or (mode in {"ordered", "ordered_count"} and not allow_ordered):
            allowed = sorted(_SCORE_MODES if allow_ordered else _SCORE_MODES - {"ordered", "ordered_count"})
            raise ConfigError(f"{item_path}.mode: expected one of {allowed}")
        edges = _finite_values(item.get("edges"), f"{item_path}.edges")
        parents = _strings(item.get("parents"), f"{item_path}.parents", required=False)
        if len(set(parents)) != len(parents):
            raise ConfigError(f"{item_path}.parents: duplicate parent pair")
        if mode in {"binary", "ordered", "ordered_count"} and len(edges) != 1:
            raise ConfigError(f"{item_path}.edges: {mode} mode requires exactly one interior edge")
        if mode == "multi_bin" and len(edges) < 2:
            raise ConfigError(f"{item_path}.edges: multi_bin mode requires at least two edges")
        invalid = item.get("invalid", "separate")
        if invalid not in {"separate", "omit_if_zero"}:
            raise ConfigError(
                f"{item_path}.invalid: expected 'separate' or 'omit_if_zero'"
            )
        for edge in edges:
            try:
                require_zll_score_edge(edge)
            except ValueError as exc:
                raise ConfigError(
                    f"{item_path}.edges: {exc}"
                ) from exc
        # Same score/mode/edge definitions are valid when they replace
        # disjoint physical parent subsets.  The Zll validator below checks
        # the expanded parent cells for overlap; retaining the requested
        # parent tuple here prevents rejecting a legitimate alternative
        # family before that physics-aware check runs.
        signature = (mode, edges, tuple(parents) if parents else None)
        if signature in signatures:
            raise ConfigError(f"{key_path}: duplicate mode/edge variant {signature}")
        signatures.add(signature)
        result.append(ScoreVariant(name, mode, edges, parents, invalid))
    return tuple(result)


def _validate_wprobe_score_splits(value: Any, key_path: str) -> None:
    if not isinstance(value, list) or not value:
        raise ConfigError(f"{key_path}: expected a non-empty list")
    names = set()
    signatures = set()
    expanded_signatures = set()
    for index, raw in enumerate(value):
        item_path = f"{key_path}[{index}]"
        item = _mapping(raw, item_path)
        _reject_unknown(item, {"name", "score", "parents", "mode", "edges", "invalid"}, item_path)
        # ``name`` is retained only for parsing old configurations.  It does
        # not enter ROOT or Fit naming; the canonical family token is derived
        # after the physical fields have been validated.
        name = item.get("name")
        if name is not None:
            if not isinstance(name, str) or not _SAFE_VARIANT_NAME.fullmatch(name):
                raise ConfigError(f"{item_path}.name: safe non-empty token required")
            if name in names:
                raise ConfigError(f"{key_path}: duplicate variant name {name!r}")
            names.add(name)
        try:
            score = require_wprobe_score(item.get("score"))
        except ValueError as exc:
            raise ConfigError(f"{item_path}.score: {exc}") from exc
        parents = _strings(item.get("parents"), f"{item_path}.parents")
        if len(set(parents)) != len(parents):
            raise ConfigError(f"{item_path}.parents: duplicate parent pair")
        for parent in parents:
            try:
                require_wprobe_score_parent_pair(score, parent)
            except ValueError as exc:
                raise ConfigError(f"{item_path}.parents: {exc}") from exc
        mode = item.get("mode")
        if mode not in _SCORE_MODES:
            raise ConfigError(f"{item_path}.mode: expected one of {sorted(_SCORE_MODES)}")
        if (score == "ordered_c_vs_light") != (mode in {"ordered", "ordered_count"}):
            raise ConfigError(
                f"{item_path}: ordered_c_vs_light requires ordered or ordered_count mode, while "
                f"scalar W-probe scores require binary or multi_bin mode"
            )
        edges = _finite_values(item.get("edges"), f"{item_path}.edges")
        if mode in {"binary", "ordered", "ordered_count"} and len(edges) != 1:
            raise ConfigError(f"{item_path}.edges: {mode} mode requires exactly one edge")
        if mode == "multi_bin" and len(edges) < 2:
            raise ConfigError(f"{item_path}.edges: multi_bin mode requires at least two edges")
        for edge in edges:
            try:
                require_wprobe_score_edge(edge)
            except ValueError as exc:
                raise ConfigError(f"{item_path}.edges: {exc}") from exc
        invalid = item.get("invalid", "separate")
        if invalid != "separate":
            raise ConfigError(f"{item_path}.invalid: only separate is supported")
        # Parent order is not physical output identity.  Treat a reordered
        # list as the same requested projection so it cannot create duplicate
        # ROOT keys under two variant names.
        signature = (score, frozenset(parents), mode, edges)
        if signature in signatures:
            raise ConfigError(f"{key_path}: duplicate score/parent/mode/edge variant {signature}")
        signatures.add(signature)
        # Output names are keyed by physical parent and category.  A variant
        # selecting a subset of the parents must therefore not overlap a
        # second variant with the same score/category definition.
        for parent in parents:
            expanded = (score, parent, mode, edges)
            if expanded in expanded_signatures:
                raise ConfigError(
                    f"{key_path}: overlapping score-child projection for "
                    f"{score}/{parent}/{mode}/{edges}"
                )
            expanded_signatures.add(expanded)


def _blep_parent_strings(value: Any, key_path: str) -> tuple[str, ...]:
    if not isinstance(value, list) or not value:
        raise ConfigError(f"{key_path}: expected a non-empty list of PCBT parents")
    parents = []
    for index, parent in enumerate(value):
        if isinstance(parent, bool) or not isinstance(parent, (str, int)):
            raise ConfigError(f"{key_path}[{index}]: expected a PCBT parent token")
        token = str(parent).strip()
        if not token:
            raise ConfigError(f"{key_path}[{index}]: expected a non-empty PCBT parent token")
        parents.append(token)
    if len(set(parents)) != len(parents):
        raise ConfigError(f"{key_path}: duplicate PCBT parent")
    return tuple(parents)


def _validate_blep_score_splits(value: Any, key_path: str) -> None:
    if not isinstance(value, list) or not value:
        raise ConfigError(f"{key_path}: expected a non-empty list")
    names = set()
    signatures = set()
    expanded_signatures = set()
    for index, raw in enumerate(value):
        item_path = f"{key_path}[{index}]"
        item = _mapping(raw, item_path)
        _reject_unknown(
            item,
            {"name", "score", "selection", "parents", "mode", "edges", "invalid"},
            item_path,
        )
        # ``name`` is retained only for parsing old configurations.  It does
        # not enter ROOT or Fit naming; the canonical family token is derived
        # after the physical fields have been validated.
        name = item.get("name")
        if name is not None:
            if not isinstance(name, str) or not _SAFE_VARIANT_NAME.fullmatch(name):
                raise ConfigError(f"{item_path}.name: safe non-empty token required")
            if name in names:
                raise ConfigError(f"{key_path}: duplicate variant name {name!r}")
            names.add(name)
        try:
            score = require_blep_score(item.get("score"))
        except ValueError as exc:
            raise ConfigError(f"{item_path}.score: {exc}") from exc
        selection = item.get("selection", "WAnti90")
        if not isinstance(selection, str) or not selection:
            raise ConfigError(f"{item_path}.selection: non-empty selection token required")
        try:
            require_selection(selection, fit_approved=True)
        except ValueError as exc:
            raise ConfigError(f"{item_path}.selection: {exc}") from exc
        parents = _blep_parent_strings(item.get("parents"), f"{item_path}.parents")
        for parent in parents:
            try:
                require_blep_parent(parent)
            except ValueError as exc:
                raise ConfigError(f"{item_path}.parents: {exc}") from exc
        mode = item.get("mode")
        if mode not in {"binary", "multi_bin"}:
            raise ConfigError(
                f"{item_path}.mode: expected one of ['binary', 'multi_bin']"
            )
        edges = _finite_values(item.get("edges"), f"{item_path}.edges")
        if mode == "binary" and len(edges) != 1:
            raise ConfigError(f"{item_path}.edges: binary mode requires exactly one edge")
        if mode == "multi_bin" and len(edges) < 2:
            raise ConfigError(f"{item_path}.edges: multi_bin mode requires at least two edges")
        for edge in edges:
            try:
                require_blep_score_edge(edge)
            except ValueError as exc:
                raise ConfigError(f"{item_path}.edges: {exc}") from exc
        invalid = item.get("invalid", "separate")
        if invalid not in {"separate", "omit_if_zero"}:
            raise ConfigError(
                f"{item_path}.invalid: expected 'separate' or 'omit_if_zero'"
            )
        signature = (score, selection, frozenset(parents), mode, edges)
        if signature in signatures:
            raise ConfigError(
                f"{key_path}: duplicate score/selection/parent/mode/edge variant {signature}"
            )
        signatures.add(signature)
        for parent in parents:
            expanded = (score, selection, parent, mode, edges)
            if expanded in expanded_signatures:
                raise ConfigError(
                    f"{key_path}: overlapping bLep score-child projection for "
                    f"{score}/{selection}/{parent}/{mode}/{edges}"
                )
            expanded_signatures.add(expanded)


def _validate_zll_score_variants(score: str, settings: dict[str, Any], key_path: str) -> None:
    _reject_unknown(settings, {"parents", "thresholds", "variants", "pt_schemes"}, key_path)
    parents = _strings(settings.get("parents"), f"{key_path}.parents")
    if len(set(parents)) != len(parents):
        raise ConfigError(f"{key_path}.parents: duplicate parent pair")
    try:
        parents = zll_pcbt_interval_labels(parents)
    except ValueError as exc:
        raise ConfigError(f"{key_path}.parents: {exc}") from exc
    if "pt_schemes" in settings:
        _strings(settings["pt_schemes"], f"{key_path}.pt_schemes")
    has_thresholds = "thresholds" in settings
    has_variants = "variants" in settings
    if has_thresholds == has_variants:
        raise ConfigError(f"{key_path}: provide exactly one of thresholds or variants")
    if has_thresholds:
        thresholds = _finite_values(settings["thresholds"], f"{key_path}.thresholds")
        for threshold in thresholds:
            if not 0.0 < threshold < 1.0:
                raise ConfigError(f"{key_path}.thresholds: values must lie strictly within (0,1)")
            try:
                require_zll_score_edge(threshold)
            except ValueError as exc:
                raise ConfigError(f"{key_path}.thresholds: {exc}") from exc
        return
    variants = _score_variants(
        settings["variants"], f"{key_path}.variants", allow_ordered=False,
    )
    expanded_signatures = set()
    for variant in variants:
        variant_parents = variant.parents or parents
        try:
            variant_parents = zll_pcbt_interval_labels(variant_parents)
        except ValueError as exc:
            raise ConfigError(
                f"{key_path}.variants.{variant.name}.parents: {exc}"
            ) from exc
        variant_requested_parents = zll_pcbt_interval_labels(variant.parents) if variant.parents else parents
        if variant.parents and not set(variant_requested_parents).issubset(parents):
            raise ConfigError(
                f"{key_path}.variants.{variant.name}.parents must be a subset of "
                f"{key_path}.parents"
            )
        for edge in variant.edges:
            try:
                require_zll_score_edge(edge)
            except ValueError as exc:
                raise ConfigError(f"{key_path}.variants.{variant.name}.edges: {exc}") from exc
        for parent in variant_parents:
            expanded = (score, parent, variant.mode, variant.edges)
            if expanded in expanded_signatures:
                raise ConfigError(
                    f"{key_path}: overlapping score-child projection for "
                    f"{score}/{parent}/{variant.mode}/{variant.edges}"
                )
            expanded_signatures.add(expanded)


def _validate_merge(topology: str, raw: Any) -> None:
    path = f"samples.{topology}"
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
        _reject_unknown(entry, {"source_dir", "output_dir", "inputs"}, output_path)
        inputs = _strings(entry.get("inputs"), f"{output_path}.inputs")
        # The output is <stem>_<period>.root of a registered stem with a product for that period; every input is a
        # FastFrames sample <stem>_<year> of the same period, of the stem itself or of one of its components.
        try:
            stem, period = split_name(output)
            if period not in RUN_PERIODS or not output.endswith(f"_{period}.root"):
                raise ValueError(f"{output}: expected <stem>_<run2|run3>.root")
            source = SOURCE_REGISTRY.get(stem)
            if source is None or source.topology != topology or period not in source.periods:
                raise ValueError(f"{output}: {stem} has no {period} {topology} product in sample_naming.SOURCE_REGISTRY")
            for name in inputs:
                input_stem, input_period = split_name(name)
                if input_period != period or input_stem not in (stem, *source.components):
                    raise ValueError(f"input {name} is not a {period} sample of {stem}")
        except ValueError as error:
            raise ConfigError(f"{output_path}: {error}") from None


def _validate_wc_selection(raw: Any, path: str) -> None:
    """The W+c event selection applied by make-inputs; every value is required."""
    value = _mapping(raw, path)
    keys = {"mt_min", "max_jets", "veto_rank", "control_rank"}
    _reject_unknown(value, keys, path)
    if set(value) != keys:
        raise ConfigError(f"{path}: missing required settings {sorted(keys - set(value))}")
    if type(value["mt_min"]) not in (int, float) or not math.isfinite(value["mt_min"]):
        raise ConfigError(f"{path}.mt_min: finite number required")
    if type(value["max_jets"]) is not int or not 1 <= value["max_jets"] <= 3:
        raise ConfigError(f"{path}.max_jets: integer from 1 to 3 (the parent's last bin is 4 or more jets)")
    for key in ("veto_rank", "control_rank"):
        if type(value[key]) is not int or not 1 <= value[key] <= 6:
            raise ConfigError(f"{path}.{key}: PCBT rank from 1 to 6 required")
    if value["control_rank"] < value["veto_rank"]:
        raise ConfigError(f"{path}: control_rank below veto_rank would put events in both SR and CR")


def _validate_wc_factors(raw: Any, path: str, edges: tuple[float, ...]) -> None:
    """generator_factors: {input file: {product file: {c|b|l: {pT bin: five PCBT efficiency factors}}}}."""
    intervals = [f"{low:g}to{high:g}" for low, high in zip(edges, edges[1:])]
    products: list[str] = []
    for source, entries in _mapping(raw, path).items():
        for product, tables in _mapping(entries, f"{path}.{source}").items():
            where = f"{path}.{source}.{product}"
            stem, period = split_name(product)
            registered = SOURCE_REGISTRY.get(stem)
            if (registered is None or registered.topology != "wc" or period not in registered.periods
                    or product != f"{stem}_{period}.root" or period != split_name(source)[1]):
                raise ConfigError(f"{where}: not a registered wc product of the period of {source}")
            products.append(product)
            if set(_mapping(tables, where)) != {"c", "b", "l"}:
                raise ConfigError(f"{where}: exactly the flavours c, b and l required (cc uses c, p is not changed)")
            for flavour, bins in tables.items():
                if set(_mapping(bins, f"{where}.{flavour}")) != set(intervals):
                    raise ConfigError(f"{where}.{flavour}: exactly the pT bins {intervals} required")
                for interval, values in bins.items():
                    if (not isinstance(values, list) or len(values) != 5
                            or any(type(v) not in (int, float) or not math.isfinite(v) or v <= 0 for v in values)):
                        raise ConfigError(f"{where}.{flavour}.{interval}: five positive factors required "
                                          "(90-85, 85-77, 77-70, 70-65, 65-0)")
    if len(set(products)) != len(products):
        raise ConfigError(f"{path}: each product needs one input")


def _validate_wprobe_mass_split(raw, topology: str, path: str, configured_files) -> None:
    """`edges`: inner dijet-mass edges [GeV] of the W pairs; `correct_pair_files`: the files whose matching flag
    (correct pair) is used; in the others (backgrounds) every pair is wrong."""
    value = _mapping(raw, path)
    _reject_unknown(value, {"edges", "correct_pair_files"}, path)
    edges, files = value.get("edges"), value.get("correct_pair_files")
    if (topology != "ttbar" or not isinstance(edges, list) or not edges
            or any(not isinstance(e, (int, float)) or isinstance(e, bool) or e <= 0 for e in edges)
            or any(b <= a for a, b in zip(edges, edges[1:]))):
        raise ConfigError(f"{path}.edges: increasing positive dijet-mass edges [GeV], ttbar only")
    if (not isinstance(files, list) or not files or len(set(files)) != len(files)
            or not set(files) <= set(configured_files)):
        raise ConfigError(f"{path}.correct_pair_files: unique configured ttbar ROOT filenames")


def _validate_balanced_pt_bins(raw, topology: str, path: str, schemes, binning) -> None:
    """The pT bins [GeV] of the common grid whose Z templates come from the balanced-selection parents."""
    if topology != "zll" or "common" not in schemes:
        raise ConfigError(f"{path}: zll with pt_schemes.common only")
    edges = tuple(float(edge) for edge in binning[schemes["common"]])
    allowed = set(zip(edges, edges[1:]))
    if (not isinstance(raw, list) or not raw or any(not isinstance(pair, list) or len(pair) != 2 for pair in raw)
            or any((float(pair[0]), float(pair[1])) not in allowed for pair in raw)
            or len({(float(pair[0]), float(pair[1])) for pair in raw}) != len(raw)):
        raise ConfigError(f"{path}: expected unique [low, high] bins of the common pT grid {edges}")


def _validate_split(topology: str, raw: Any, jobs: dict[str, Any], binning: dict[str, Any]) -> None:
    path = f"projections.{topology}"
    value = _mapping(raw, path)
    _reject_unknown(
        value,
        {
            "input_dir",
            "output_dir",
            "files",
            "pt_schemes",
            "data_files",
            "derived_selections",
            "raw_gn2_pairs",
            "wprobe_leptons",
            "wprobe_mass_split",
            "tau_split",
            "balanced_pt_bins",
            "wprobe_score_splits",
            "blep_score_splits",
            "blep_db_files",
            "blep_wmax_partitions",
            "score_splits",
            "joint_hier3",
            "nominal_only_files",
            "selection",
            "generator_factors",
        },
        path,
    )
    for key in ("input_dir", "output_dir"):
        if not isinstance(value.get(key), str) or not value[key]:
            raise ConfigError(f"{path}.{key}: required")
    if "wprobe_leptons" in value:
        from projections.core import WPROBE_REGION
        leptons = value["wprobe_leptons"]
        if (topology != "ttbar" or not isinstance(leptons, list) or not leptons or len(set(leptons)) != len(leptons)
                or not set(leptons) <= set(WPROBE_REGION)):
            raise ConfigError(f"{path}.wprobe_leptons: expected a list of unique ttbar channels from {sorted(WPROBE_REGION)}")
    if "wprobe_mass_split" in value:
        _validate_wprobe_mass_split(value["wprobe_mass_split"], topology, f"{path}.wprobe_mass_split",
                                    tuple(jobs.get("merge", {}).get(topology, {}).get("outputs", value.get("files", ()))))
    if "tau_split" in value:
        if topology != "ttbar" or not isinstance(value["tau_split"], bool):
            raise ConfigError(f"{path}.tau_split: true or false, ttbar only")
        if value["tau_split"] and (value.get("wprobe_score_splits") or value.get("blep_score_splits")):
            raise ConfigError(f"{path}.tau_split: the score children have no tau parts")
    if 'blep_wmax_partitions' in value:
        from projections.ttbar import configured_partitions
        from selection_catalogue import built_wmax_categories
        entries = value['blep_wmax_partitions']
        if (topology != 'ttbar' or not isinstance(entries, list) or not entries
                or any(not isinstance(entry, list) or not entry for entry in entries)):
            raise ConfigError(f'{path}.blep_wmax_partitions: nonempty ttbar boundary lists required')
        partitions = configured_partitions(value)
        if len(set(partitions)) != len(partitions):
            raise ConfigError(f'{path}.blep_wmax_partitions: duplicate partitions')
        try:
            built_wmax_categories(partitions)
        except (ValueError, RuntimeError) as exc:
            raise ConfigError(f'{path}.blep_wmax_partitions: {exc}') from exc
        if 'base' not in value.get('derived_selections', ()):
            raise ConfigError(f'{path}.blep_wmax_partitions requires derived_selections including base')
        if any(spec.get('selection') != 'base' for spec in value.get('blep_score_splits', ())):
            raise ConfigError(f'{path}.blep_wmax_partitions requires bLep score selection=base')
    raw_data_files = value.get("data_files")
    if (
        not isinstance(raw_data_files, list)
        or any(not isinstance(item, str) or not item for item in raw_data_files)
        or len(set(raw_data_files)) != len(raw_data_files)
    ):
        raise ConfigError(f"{path}.data_files: expected a list of unique strings")
    data_files = tuple(raw_data_files)
    if topology in jobs.get("merge", {}):
        if "files" in value:
            raise ConfigError(f"{path}.files duplicates samples.{topology}.outputs; remove it")
    else:
        _strings(value.get("files"), f"{path}.files")
    configured_files = (
        tuple(jobs["merge"][topology]["outputs"])
        if topology in jobs.get("merge", {})
        else tuple(value["files"])
    )
    blep_db_files = value.get("blep_db_files", [])
    if (
        not isinstance(blep_db_files, list)
        or any(not isinstance(name, str) or name not in configured_files for name in blep_db_files)
        or len(set(blep_db_files)) != len(blep_db_files)
    ):
        raise ConfigError(f"{path}.blep_db_files: expected unique configured ROOT filenames")
    if blep_db_files and (
        topology != "ttbar" or "WAnti90" not in value.get("derived_selections", ("WAnti90",))
    ):
        raise ConfigError(f"{path}.blep_db_files requires ttbar and the WAnti90 selection")
    nominal_only_files = value.get("nominal_only_files", [])
    if (
        not isinstance(nominal_only_files, list)
        or any(
            not isinstance(item, str)
            or not item.endswith(".root")
            or Path(item).name != item
            for item in nominal_only_files
        )
        or len(set(nominal_only_files)) != len(nominal_only_files)
    ):
        raise ConfigError(
            f"{path}.nominal_only_files: expected unique exact ROOT filenames"
        )
    if nominal_only_files and topology != "zll":
        raise ConfigError(f"{path}.nominal_only_files: only supported for zll")
    unknown_nominal_only = sorted(set(nominal_only_files) - set(configured_files))
    if unknown_nominal_only:
        raise ConfigError(
            f"{path}.nominal_only_files: targets are not configured split inputs: "
            f"{unknown_nominal_only}"
        )
    if set(nominal_only_files) & set(data_files):
        raise ConfigError(f"{path}.nominal_only_files: MC-only source list")
    unknown_data = sorted(set(data_files) - set(configured_files))
    if unknown_data:
        raise ConfigError(
            f"{path}.data_files: not configured split inputs: {unknown_data}"
        )
    schemes = _mapping(value.get("pt_schemes"), f"{path}.pt_schemes")
    if not schemes:
        raise ConfigError(f"{path}.pt_schemes: at least one scheme required")
    if topology == "ttbar" and len(schemes) != 1:
        raise ConfigError(
            f"{path}.pt_schemes: ttbar requires exactly one probe-pT scheme"
        )
    if topology == "ttbar":
        raw_selections = value.get("derived_selections")
        if (
            not isinstance(raw_selections, list)
            or not raw_selections
            or any(not isinstance(item, str) or not item for item in raw_selections)
            or len(set(raw_selections)) != len(raw_selections)
        ):
            raise ConfigError(
                f"{path}.derived_selections: expected a non-empty list of unique strings"
            )
        for token in raw_selections:
            try:
                require_selection(token, fit_approved=True)
            except ValueError as exc:
                raise ConfigError(f"{path}.derived_selections: {exc}") from exc
        raw_pairs = value.get(
            "raw_gn2_pairs", ["65x100", "100x65", "65x90", "90x65"],
        )
        if (
            not isinstance(raw_pairs, list)
            or any(not isinstance(item, str) or not item for item in raw_pairs)
            or len(set(raw_pairs)) != len(raw_pairs)
        ):
            raise ConfigError(f"{path}.raw_gn2_pairs: expected a list of unique strings")
        for pair in raw_pairs:
            try:
                require_raw_gn2_parent_pair(pair)
            except ValueError as exc:
                raise ConfigError(f"{path}.raw_gn2_pairs: {exc}") from exc
        if "score_splits" in value:
            raise ConfigError(f"{path}.score_splits: only supported for zll")
        if "wprobe_score_splits" in value:
            _validate_wprobe_score_splits(value["wprobe_score_splits"], f"{path}.wprobe_score_splits")
        if "blep_score_splits" in value:
            _validate_blep_score_splits(value["blep_score_splits"], f"{path}.blep_score_splits")
    elif "derived_selections" in value:
        raise ConfigError(f"{path}.derived_selections: only supported for ttbar")
    elif "raw_gn2_pairs" in value:
        raise ConfigError(f"{path}.raw_gn2_pairs: only supported for ttbar")
    elif "wprobe_score_splits" in value:
        raise ConfigError(f"{path}.wprobe_score_splits: only supported for ttbar")
    elif "blep_score_splits" in value:
        raise ConfigError(f"{path}.blep_score_splits: only supported for ttbar")
    if topology == "zll":
        score_splits = _mapping(value.get("score_splits", {}), f"{path}.score_splits")
        _reject_unknown(score_splits, {"c_vs_light"}, f"{path}.score_splits")
        for score, raw_score in score_splits.items():
            score_path = f"{path}.score_splits.{score}"
            settings = _mapping(raw_score, score_path)
            _validate_zll_score_variants(score, settings, score_path)
            score_pt_schemes = tuple(settings.get("pt_schemes", ("native",)))
            if any(name not in schemes for name in score_pt_schemes):
                raise ConfigError(
                    f"{score_path}.pt_schemes: unknown active pT scheme; "
                    f"expected subset of {tuple(schemes)}"
                )
        if "wprobe_score_splits" in value:
            raise ConfigError(f"{path}.wprobe_score_splits: only supported for ttbar")
        if "joint_hier3" in value:
            joint = _mapping(value["joint_hier3"], f"{path}.joint_hier3")
            _reject_unknown(
                joint,
                {"parent_files", "data_parent_files"},
                f"{path}.joint_hier3",
            )
            parent_files = joint.get("parent_files", [])
            data_parent_files = joint.get("data_parent_files", [])
            if (
                not isinstance(parent_files, list)
                or any(
                    not isinstance(item, str)
                    or not item.endswith(".root")
                    or Path(item).name != item
                    for item in parent_files
                )
                or len(set(parent_files)) != len(parent_files)
            ):
                raise ConfigError(
                    f"{path}.joint_hier3.parent_files: expected unique exact ROOT filenames"
                )
            if (
                not isinstance(data_parent_files, list)
                or any(
                    not isinstance(item, str)
                    or not item.endswith(".root")
                    or Path(item).name != item
                    for item in data_parent_files
                )
                or len(set(data_parent_files)) != len(data_parent_files)
            ):
                raise ConfigError(
                    f"{path}.joint_hier3.data_parent_files: expected unique exact ROOT filenames"
                )
            if not parent_files and not data_parent_files:
                raise ConfigError(f"{path}.joint_hier3: configure parent_files and/or data_parent_files")
            parent_targets = set(parent_files)
            data_parent_targets = set(data_parent_files)
            unknown_targets = sorted((parent_targets | data_parent_targets) - set(configured_files))
            if unknown_targets:
                raise ConfigError(
                    f"{path}.joint_hier3: targets are not configured split inputs: {unknown_targets}"
                )
            if parent_targets & set(data_files):
                raise ConfigError(f"{path}.joint_hier3.parent_files: truth HIER3 projections are MC-only")
            if not data_parent_targets <= set(data_files):
                raise ConfigError(
                    f"{path}.joint_hier3.data_parent_files: targets must be configured data files: "
                    f"{sorted(data_parent_targets - set(data_files))}"
                )
            if parent_targets & data_parent_targets:
                raise ConfigError(f"{path}.joint_hier3: one target cannot have two HIER3 sources")
    elif "joint_hier3" in value:
        raise ConfigError(f"{path}.joint_hier3: only supported for zll")
    if topology == "wc":
        if "score_splits" in value:
            raise ConfigError(f"{path}.score_splits: only supported for zll")
        if tuple(schemes) != ("common",):
            raise ConfigError(f"{path}.pt_schemes: wc requires exactly the common probe-pT scheme")
        _validate_wc_selection(value.get("selection"), f"{path}.selection")
    elif "selection" in value or "generator_factors" in value:
        raise ConfigError(f"{path}: selection and generator_factors are only supported for wc")
    if topology == "dilepton":
        if "score_splits" in value:
            raise ConfigError(f"{path}.score_splits: only supported for zll")
        if tuple(schemes) != ("common",):
            raise ConfigError(f"{path}.pt_schemes: dilepton requires exactly the common probe-pT scheme")
    for name, reference in schemes.items():
        if not isinstance(name, str) or not name:
            raise ConfigError(f"{path}.pt_schemes: non-empty names required")
        if not isinstance(reference, str) or reference not in binning:
            raise ConfigError(f"{path}.pt_schemes.{name}: unknown binning reference {reference!r}")
    if "balanced_pt_bins" in value:
        _validate_balanced_pt_bins(value["balanced_pt_bins"], topology, f"{path}.balanced_pt_bins", schemes, binning)
    if topology == "wc":
        edges = tuple(float(edge) for edge in binning[schemes["common"]])
        _validate_wc_factors(value.get("generator_factors"), f"{path}.generator_factors", edges)
def _validate_diagnostic_job(
    name: str,
    topology: str,
    raw: Any,
    binning: dict[str, Any],
) -> None:
    allowed = {
        "b_enhanced_diagnostics": {
            "input_dir", "nominal", "alternative", "data", "backgrounds", "pt_binning",
            "scans", "output_dir",
        },
        "probe_diagnostics": {
            "input_dir", "nominal", "alternative", "data", "backgrounds",
            "diagnostic_selections", "scores", "thresholds", "output_dir",
        },
    }
    path = f"jobs.{name}.{topology}"
    entry = _mapping(raw, path)
    _reject_unknown(entry, allowed[name], path)
    if name == "b_enhanced_diagnostics":
        required = {
            "input_dir", "nominal", "alternative", "data", "backgrounds", "pt_binning",
            "scans", "output_dir",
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
        scans = _mapping(entry["scans"], f"{path}.scans")
        expected = {"bhad_range", "min_w_range", "max_w_range"}
        _reject_unknown(scans, expected, f"{path}.scans")
        if set(scans) != expected:
            raise ConfigError(f"{path}.scans: bhad_range, min_w_range and max_w_range are required")
        for key in ("bhad_range", "min_w_range", "max_w_range"):
            values = _finite_values(scans[key], f"{path}.scans.{key}")
            if len(values) != 2 or values[1] <= values[0]:
                raise ConfigError(f"{path}.scans.{key}: expected [low, high] with high > low")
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


def load_context(
    path: str | Path,
    *,
    required_job: str | None = None,
    required_topology: str | None = None,
    output_root_override: str | Path | None = None,
) -> PostprocessContext:
    config_path = Path(path).expanduser().resolve()
    with config_path.open() as handle:
        data = _mapping(yaml.load(handle, Loader=_UniqueKeyLoader), "config")

    override = None
    if output_root_override is not None:
        override = Path(output_root_override).expanduser()
        if not override.is_absolute():
            override = (Path.cwd() / override).resolve()
    return _context_from_data(
        config_path,
        data,
        required_job=required_job,
        required_topology=required_topology,
        output_root_override=override,
    )


def _context_from_data(
    config_path,
    data,
    *,
    required_job=None,
    required_topology=None,
    output_root_override=None,
):
    _reject_unknown(
        data, {"output_root", "execution", "binning", "samples", "projections", "diagnostics"}, "config"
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

    samples = _mapping(data.get("samples"), "samples")
    projections = _mapping(data.get("projections"), "projections")
    diagnostics = _mapping(data.get("diagnostics", {}), "diagnostics")
    _reject_unknown(diagnostics, JOB_NAMES - {"merge", "split"}, "diagnostics")
    # Validators receive the source/product concepts they need; the stored
    # context remains declarative and is never translated to an old YAML file.
    jobs = {"merge": samples, "split": projections, **diagnostics}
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
            else:
                _validate_diagnostic_job(name, topology, raw, binning)

    return PostprocessContext(
        config_path=config_path,
        repo_root=Path(__file__).resolve().parents[1],
        data=data,
        output_root_override=output_root_override,
    )
