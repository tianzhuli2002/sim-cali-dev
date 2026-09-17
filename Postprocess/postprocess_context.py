from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import re
from typing import Any

import yaml
from selection_catalogue import (
    BLEP_SCORE_PCBT_PARENTS,
    W_PROBE_SCORE_AXIS_HIGH,
    W_PROBE_SCORE_AXIS_LOW,
    require_blep_parent,
    require_blep_score,
    require_blep_score_edge,
    require_d1c_parent_pair,
    ZLL_PCBT_BY_LABEL,
    ZLL_PHYSICAL_TAGGERS,
    require_raw_gn2_parent_pair,
    require_wprobe_score,
    require_wprobe_score_edge,
    require_selection,
    require_zll_score_edge,
    require_zll_pcbt_interval,
    zll_pcbt_interval_labels,
    require_zll_raw_gn2_edge,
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


TOPOLOGIES = {"ttbar", "zll"}
JOB_NAMES = {
    "merge",
    "split",
    "flavour_fractions",
    "sv_mass",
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
class ScoreVariant:
    name: str
    mode: str
    edges: tuple[float, ...]
    # Usually a variant applies to the projection's parent set.  Keeping an
    # optional explicit subset lets the development superset retain binary
    # candidates in both useful Zll intervals while testing a multi-bin
    # candidate in one selected interval.
    parents: tuple[str, ...] = ()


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
class ZllRawGn2Split:
    """Optional raw nominal-GN2 b-discriminant split of one Zll parent."""

    name: str
    parents: tuple[str, ...]
    threshold: float
    pt_schemes: tuple[str, ...] = ("native", "common")
    invalid: str = "separate"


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

    def resolve_config_path(self, value: str | Path) -> Path:
        """Resolve a repository resource relative to the selected YAML file."""
        path = Path(value).expanduser()
        return path if path.is_absolute() else (self.config_path.parent / path).resolve()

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

    def split_zll_raw_gn2_splits(self, topology: str) -> tuple[ZllRawGn2Split, ...]:
        if topology != "zll":
            return ()
        return tuple(
            ZllRawGn2Split(
                name=entry["name"],
                parents=tuple(entry.get("parents", ("65-0",))),
                threshold=float(entry["threshold"]),
                pt_schemes=tuple(entry.get("pt_schemes", ("native", "common"))),
                invalid=entry.get("invalid", "separate"),
            )
            for entry in self.split_settings(topology).get("raw_gn2_splits", ())
        )

    def resolve_merged_file(self, value: str | Path) -> Path:
        path = Path(value).expanduser()
        return path if path.is_absolute() else self.merged_dir / path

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


_SCORE_MODES = {"binary", "multi_bin", "ordered"}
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
        _reject_unknown(item, {"name", "mode", "edges", "parents"}, item_path)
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
        if mode not in _SCORE_MODES or (mode == "ordered" and not allow_ordered):
            allowed = sorted(_SCORE_MODES if allow_ordered else _SCORE_MODES - {"ordered"})
            raise ConfigError(f"{item_path}.mode: expected one of {allowed}")
        edges = _finite_values(item.get("edges"), f"{item_path}.edges")
        parents = _strings(item.get("parents"), f"{item_path}.parents", required=False)
        if len(set(parents)) != len(parents):
            raise ConfigError(f"{item_path}.parents: duplicate parent pair")
        if mode in {"binary", "ordered"} and len(edges) != 1:
            raise ConfigError(f"{item_path}.edges: {mode} mode requires exactly one interior edge")
        if mode == "multi_bin" and len(edges) < 2:
            raise ConfigError(f"{item_path}.edges: multi_bin mode requires at least two edges")
        for edge in edges:
            try:
                require_zll_score_edge(edge)
            except ValueError as exc:
                raise ConfigError(
                    f"{item_path}.edges: {exc}"
                ) from exc
        signature = (mode, edges)
        if signature in signatures:
            raise ConfigError(f"{key_path}: duplicate mode/edge variant {signature}")
        signatures.add(signature)
        result.append(ScoreVariant(name, mode, edges, parents))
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
                require_d1c_parent_pair(parent)
            except ValueError as exc:
                raise ConfigError(f"{item_path}.parents: {exc}") from exc
        mode = item.get("mode")
        if mode not in _SCORE_MODES:
            raise ConfigError(f"{item_path}.mode: expected one of {sorted(_SCORE_MODES)}")
        if (score == "ordered_c_vs_light") != (mode == "ordered"):
            raise ConfigError(
                f"{item_path}: ordered_c_vs_light requires ordered mode, while "
                f"scalar W-probe scores require binary or multi_bin mode"
            )
        edges = _finite_values(item.get("edges"), f"{item_path}.edges")
        if mode in {"binary", "ordered"} and len(edges) != 1:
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
        if invalid != "separate":
            raise ConfigError(f"{item_path}.invalid: only separate is supported")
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


def _validate_zll_raw_gn2_splits(
    value: Any,
    key_path: str,
    scheme_names: set[str],
    score_settings: dict[str, Any],
) -> None:
    if not isinstance(value, list) or not value:
        raise ConfigError(f"{key_path}: expected a non-empty list")
    names = set()
    occupied = set()
    score_parents = set()
    configured_score = score_settings.get("c_vs_light", {})
    if configured_score:
        try:
            configured_parents = zll_pcbt_interval_labels(
                configured_score.get("parents", ())
            )
            variants = configured_score.get("variants")
            if variants:
                for variant in variants:
                    requested = variant.get("parents") or configured_parents
                    score_parents.update(zll_pcbt_interval_labels(requested))
            else:
                score_parents.update(configured_parents)
        except ValueError:
            # The score validator emits the more specific error below.
            pass
    for index, raw in enumerate(value):
        item_path = f"{key_path}[{index}]"
        item = _mapping(raw, item_path)
        _reject_unknown(item, {"name", "parents", "threshold", "pt_schemes", "invalid"}, item_path)
        name = item.get("name")
        if not isinstance(name, str) or not _SAFE_VARIANT_NAME.fullmatch(name):
            raise ConfigError(f"{item_path}.name: safe non-empty token required")
        if name in names:
            raise ConfigError(f"{key_path}: duplicate split name {name!r}")
        names.add(name)
        parents_raw = item.get("parents", ["65-0"])
        parents = _strings(parents_raw, f"{item_path}.parents")
        try:
            parents = zll_pcbt_interval_labels(parents)
        except ValueError as exc:
            raise ConfigError(f"{item_path}.parents: {exc}") from exc
        if tuple(parents) != ("65-0",):
            raise ConfigError(
                f"{item_path}.parents: raw-GN2 b-enrichment is restricted to PCBT65 (65-0)"
            )
        try:
            threshold = float(item["threshold"])
            require_zll_raw_gn2_edge(threshold)
        except (KeyError, TypeError, ValueError) as exc:
            raise ConfigError(f"{item_path}.threshold: exact raw-GN2 parent edge required") from exc
        pt_schemes = tuple(item.get("pt_schemes", ("native", "common")))
        if not pt_schemes:
            raise ConfigError(f"{item_path}.pt_schemes: expected a non-empty list")
        if len(set(pt_schemes)) != len(pt_schemes) or any(name not in scheme_names for name in pt_schemes):
            raise ConfigError(f"{item_path}.pt_schemes: unknown or duplicate active pT scheme")
        invalid = item.get("invalid", "separate")
        if invalid != "separate":
            raise ConfigError(f"{item_path}.invalid: only separate is supported")
        for scheme in pt_schemes:
            key = ("65-0", scheme)
            if key in occupied:
                raise ConfigError(f"{key_path}: overlapping raw-GN2 replacement for {key}")
            occupied.add(key)
            if "65-0" in score_parents:
                raise ConfigError(
                    f"{key_path}: raw-GN2 split overlaps c_vs_light replacement of PCBT65"
                )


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
            "data_files",
            "derived_selections",
            "raw_gn2_pairs",
            "wprobe_score_splits",
            "blep_score_splits",
            "score_splits",
            "raw_gn2_splits",
        },
        path,
    )
    for key in ("input_dir", "output_dir"):
        if not isinstance(value.get(key), str) or not value[key]:
            raise ConfigError(f"{path}.{key}: required")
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
            raise ConfigError(f"{path}.files duplicates jobs.merge.{topology}.outputs; remove it")
    else:
        _strings(value.get("files"), f"{path}.files")
    configured_files = (
        tuple(jobs["merge"][topology]["outputs"])
        if topology in jobs.get("merge", {})
        else tuple(value["files"])
    )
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
        if "raw_gn2_splits" in value:
            raise ConfigError(f"{path}.raw_gn2_splits: only supported for zll")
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
            or not raw_pairs
            or any(not isinstance(item, str) or not item for item in raw_pairs)
            or len(set(raw_pairs)) != len(raw_pairs)
        ):
            raise ConfigError(f"{path}.raw_gn2_pairs: expected a non-empty list of unique strings")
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
        if "raw_gn2_splits" in value:
            _validate_zll_raw_gn2_splits(
                value["raw_gn2_splits"],
                f"{path}.raw_gn2_splits",
                set(schemes),
                score_splits,
            )
        elif "raw_gn2_splits" not in value:
            pass
        if "wprobe_score_splits" in value:
            raise ConfigError(f"{path}.wprobe_score_splits: only supported for ttbar")
    for name, reference in schemes.items():
        if not isinstance(name, str) or not name:
            raise ConfigError(f"{path}.pt_schemes: non-empty names required")
        if not isinstance(reference, str) or reference not in binning:
            raise ConfigError(f"{path}.pt_schemes.{name}: unknown binning reference {reference!r}")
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
        "per_flavour": {"input_file", "output_dir"},
        "flavour_yields": {"nominal", "alternative", "output_dir", "yvar", "channel"},
        "b_enhanced_diagnostics": {
            "input_dir", "nominal", "alternative", "data", "backgrounds", "pt_binning",
            "scans", "output_dir", "formats",
        },
        "probe_diagnostics": {
            "input_dir", "nominal", "alternative", "data", "backgrounds",
            "diagnostic_selections", "scores", "thresholds", "output_dir",
            "physical_tagger",
        },
    }
    path = f"jobs.{name}.{topology}"
    entry = _mapping(raw, path)
    _reject_unknown(entry, allowed[name], path)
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
            physical_tagger = entry.get("physical_tagger", "GN2Flip")
            if physical_tagger not in ZLL_PHYSICAL_TAGGERS:
                raise ConfigError(
                    f"{path}.physical_tagger: expected one of {ZLL_PHYSICAL_TAGGERS}"
                )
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
        data, {"output_root", "execution", "binning", "jobs"}, "config"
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
