"""Small physical settings objects used by Fit configuration and plotting."""

from __future__ import annotations

from dataclasses import dataclass, field
from types import MappingProxyType

from wprobe_candidate_catalogue import WObservation
from .fit_model import FitModel
from .fit_paths import FitPaths


@dataclass(frozen=True)
class ParameterSetting:
    mode: str
    fixed_value: float | None = None
    sigma_relative: float | None = None

    @property
    def tau(self) -> float | None:
        """Return the TREx Gaussian precision for a relative prior width."""
        if self.sigma_relative is None:
            return None
        return 1.0 / self.sigma_relative


@dataclass(frozen=True)
class BlepNormSettings:
    bottom: ParameterSetting
    bottom_pt_bins: tuple[int | float, ...]
    charm: ParameterSetting
    charm_pt_bins: tuple[int | float, ...]
    light: ParameterSetting
    light_pt_bins: tuple[int | float, ...]

    def setting(self, flavour: str) -> ParameterSetting:
        return {"b": self.bottom, "c": self.charm, "l": self.light}[flavour]

    def pt_bins(self, flavour: str) -> tuple[int | float, ...]:
        return {
            "b": self.bottom_pt_bins,
            "c": self.charm_pt_bins,
            "l": self.light_pt_bins,
        }[flavour]


@dataclass(frozen=True, init=False)
class WProbeNormSettings:
    """Canonical W-probe rate/composition choices.

    The first positional argument remains accepted as a compatibility input
    for older focused callers.  It is immediately resolved to the two
    independent semantic choices stored below; ``model`` is a read-only
    renderer compatibility view, not the internal representation.
    """

    rate_model: str
    composition_model: str
    pair_pt_bins: tuple[int | float, ...]
    charm_pt_bins: tuple[int | float, ...] | None
    policies: dict[str, ParameterSetting]
    extra_pairs: tuple[str, ...]
    tag_side_selection: str | None
    one_charm_tag_pairs: tuple[str, ...] | None

    def __init__(
        self, model=None, pair_pt_bins=(), charm_pt_bins=None, policies=None,
        extra_pairs=(), *, rate_model=None, composition_model=None,
        tag_side_selection=None, one_charm_tag_pairs=None,
    ):
        old_models = {
            "shared_ll_lc_cl": ("per_pt_pair", "fixed"),
            "factorised_one_charm": ("per_pt_pair", "one_charm_ratio"),
            "total_preserving_r1c": ("per_pt_pair", "total_preserving_r1c"),
            "role_separated_one_charm": ("per_pt_pair", "ordered_one_charm_ratio"),
            "independent_ll_lc_cl": ("per_flavour_pair", "fixed"),
        }
        if model is not None:
            if rate_model is not None or composition_model is not None:
                raise ValueError("Specify either legacy W model or semantic rate/composition choices")
            try:
                rate_model, composition_model = old_models[str(model)]
            except KeyError as exc:
                raise ValueError(f"Unsupported W-probe model {model!r}") from exc
        rate_model = rate_model or "per_pt_pair"
        composition_model = composition_model or "fixed"
        supported = set(old_models.values())
        if (rate_model, composition_model) not in supported:
            raise ValueError(
                "Unsupported W-probe rate/composition combination: "
                f"{rate_model}/{composition_model}"
            )
        if one_charm_tag_pairs and composition_model != "total_preserving_r1c":
            raise ValueError("one_charm_tag_pairs requires total_preserving_r1c")
        if one_charm_tag_pairs and len(set(one_charm_tag_pairs)) != len(one_charm_tag_pairs):
            raise ValueError("one_charm_tag_pairs must not contain duplicates")
        object.__setattr__(self, "rate_model", rate_model)
        object.__setattr__(self, "composition_model", composition_model)
        object.__setattr__(self, "pair_pt_bins", tuple(pair_pt_bins))
        object.__setattr__(self, "charm_pt_bins", tuple(charm_pt_bins) if charm_pt_bins is not None else None)
        object.__setattr__(self, "policies", MappingProxyType(dict(policies or {})))
        object.__setattr__(self, "extra_pairs", tuple(extra_pairs))
        object.__setattr__(self, "tag_side_selection", tag_side_selection)
        object.__setattr__(
            self,
            "one_charm_tag_pairs",
            tuple(one_charm_tag_pairs) if one_charm_tag_pairs is not None else None,
        )

    @property
    def model(self) -> str:
        return {
            ("per_pt_pair", "fixed"): "shared_ll_lc_cl",
            ("per_pt_pair", "one_charm_ratio"): "factorised_one_charm",
            ("per_pt_pair", "total_preserving_r1c"): "total_preserving_r1c",
            ("per_pt_pair", "ordered_one_charm_ratio"): "role_separated_one_charm",
            ("per_flavour_pair", "fixed"): "independent_ll_lc_cl",
        }[(self.rate_model, self.composition_model)]

    def setting(self, family: str) -> ParameterSetting:
        return self.policies.get(family, ParameterSetting("float"))


@dataclass(frozen=True)
class BlepWMaxTransferSettings:
    boundary: str
    parameterisation: str
    policies: dict[str, ParameterSetting]
    pt_bins: dict[str, tuple[int | float, ...]]
    shared_flavours: tuple[str, ...] = ()
    transfer_process: str = "nominal_ttbar"


@dataclass(frozen=True)
class D1cMigrationSettings:
    model: str
    parameter: ParameterSetting
    min_neff: float


@dataclass(frozen=True, init=False)
class ZllNormSettings:
    """Canonical Zll rate and flavour-composition settings.

    Historical model strings are accepted at construction and exposed only as
    a compatibility property for existing renderers.
    """

    rate_model: str
    composition_model: str
    light_pt_bins: tuple[int | float, ...]
    charm_pt_bins: tuple[int | float, ...]
    bottom_pt_bins: tuple[int | float, ...]
    policies: dict[str, ParameterSetting]

    def __init__(
        self, model=None, light_pt_bins=(), charm_pt_bins=(), bottom_pt_bins=(),
        policies=None, *, rate_model=None, composition_model=None,
    ):
        old_models = {
            "independent_flavours": ("per_flavour_pt", "fixed"),
            "factorised_to_light": ("shared_rate_pt", "heavy_to_light_ratios"),
            "total_preserving_heavy_composition": (
                "shared_rate_pt", "total_preserving_heavy_ratios"
            ),
            "factorised_heavy_to_bottom": ("light_and_heavy_base", "charm_to_bottom_ratio"),
        }
        if model is not None:
            if rate_model is not None or composition_model is not None:
                raise ValueError("Specify either legacy Zll model or semantic rate/composition choices")
            try:
                rate_model, composition_model = old_models[str(model)]
            except KeyError as exc:
                raise ValueError(f"Unsupported Zll normalisation model {model!r}") from exc
        rate_model = rate_model or "per_flavour_pt"
        composition_model = composition_model or "fixed"
        if (rate_model, composition_model) not in set(old_models.values()):
            raise ValueError(
                "Unsupported Zll rate/composition combination: "
                f"{rate_model}/{composition_model}"
            )
        object.__setattr__(self, "rate_model", rate_model)
        object.__setattr__(self, "composition_model", composition_model)
        object.__setattr__(self, "light_pt_bins", tuple(light_pt_bins))
        object.__setattr__(self, "charm_pt_bins", tuple(charm_pt_bins))
        object.__setattr__(self, "bottom_pt_bins", tuple(bottom_pt_bins))
        object.__setattr__(self, "policies", MappingProxyType(dict(policies or {})))

    @property
    def model(self) -> str:
        return {
            ("per_flavour_pt", "fixed"): "independent_flavours",
            ("shared_rate_pt", "heavy_to_light_ratios"): "factorised_to_light",
            ("shared_rate_pt", "total_preserving_heavy_ratios"):
                "total_preserving_heavy_composition",
            ("light_and_heavy_base", "charm_to_bottom_ratio"): "factorised_heavy_to_bottom",
        }[(self.rate_model, self.composition_model)]

    def pt_bins(self, flavour: str) -> tuple[int | float, ...]:
        return {
            "l": self.light_pt_bins,
            "c": self.charm_pt_bins,
            "b": self.bottom_pt_bins,
        }[flavour]

    def setting(self, family: str) -> ParameterSetting:
        return self.policies.get(family, ParameterSetting("float"))


@dataclass(frozen=True)
class ScoreSplitSettings:
    parents: tuple[str, ...]
    pt_bins: tuple[tuple[int, int], ...] = ()
    invalid: str = "separate"
    score: str = "d1c_max"
    mode: str = "binary"
    edges: tuple[float, ...] = ()
    variant: str | None = None
    wmax_categories: tuple[str, ...] = ()

    @property
    def category_edges(self) -> tuple[float, ...]:
        return self.edges

    @property
    def threshold(self) -> float | None:
        """Compatibility view for one-edge binary/ordered splits."""
        return self.edges[0] if len(self.edges) == 1 else None


@dataclass(frozen=True)
class ZllHier3Settings:
    """The fixed three-way PCBT65 raw-GN2/CvsLight partition."""

    pt_bins: tuple[tuple[int, int], ...] = ()
    raw_gn2_threshold: float = 3.5
    preset: str = "cvsl_all_hier3_65"


@dataclass(frozen=True)
class FitSettings:
    settings_file: str
    mode: str
    dry_run: bool
    fit_name: str
    fit_target: str
    calibration_profile: str
    reco_alg: str
    isRun2: bool
    do_lhscan: bool
    postprocess_root: str
    output_root: str
    input_dir: str
    split_dir: str
    config_dir: str
    fit_dir: str
    fit_paths: FitPaths
    jet_pt: dict[str, list[int]]
    scale_factor_settings: dict[str, ParameterSetting]
    blep_norms: BlepNormSettings | None
    wprobe_norms: WProbeNormSettings | None
    zll_norms: ZllNormSettings | None
    sample_groups: dict[str, str]
    sample_sources: dict[str, str]
    fit_model: FitModel
    ttbar_b_enh_sel: str
    ttbar_b_enh_partition_wps: tuple[str, ...]
    electron_fail90_mlb: str
    blep_score_split: ScoreSplitSettings | None
    wprobe_gn2_pairs: tuple[str, ...]
    zll_parent_tagger: str
    zll_region_model: str | None
    zll_score_split: ScoreSplitSettings | None
    zll_hier3_split: ZllHier3Settings | None
    wprobe_score_split: ScoreSplitSettings | None
    zll_fake_data_file: str | None
    cdi_txt: str
    b_jets_cdi: str
    c_jets_cdi: str
    l_jets_cdi: str
    cdi_fixing_strategy: str
    plot_flavor: str
    plot_comparison: str
    plot_comparison_resolved: str
    show_reference_uncertainty: bool
    output_format: str
    plot_formats: tuple[str, ...] = ()
    correlation_profile: str = "standard"
    correlation_annotation_threshold: float = 0.30
    fit_plot: bool = False
    d1c_migration: D1cMigrationSettings | None = None
    zll_raw_gn2_split: ScoreSplitSettings | None = None
    zll_light_65_policy: str = "float"
    d1c_migration_audit: list[dict] = field(default_factory=list, repr=False)
    tagged_mlb_parents: tuple[str, ...] = ()
    tagged_mlb_pt_bins: tuple[tuple[int, int], ...] = ()
    blep_wmax_transfer: BlepWMaxTransferSettings | None = None
    blep_tagging_reference_category: str | None = None
    omitted_regions: tuple[str, ...] = ()
    wprobe_observation: WObservation | None = None
    verbose: bool = False
    sample_owners: dict[str, str] = field(default_factory=dict)
    zll_light_65_setting: ParameterSetting | None = None
    runtime_cache: dict = field(default_factory=dict, repr=False, compare=False)
    # Read-only semantic views used by the existing numerical builders.
    blep_selection_name: str = "WAnti90"
    blep_include_complement: bool = False
    blep_rate_model: str = "shared_parent"

    @property
    def working_points(self) -> tuple[str, ...]:
        from selection_catalogue import PCBT_WORKING_POINTS

        return PCBT_WORKING_POINTS

    @property
    def plot_reference(self) -> str:
        """Configured reference policy (the public INI key is ``reference``)."""
        return self.plot_comparison

    @property
    def plot_reference_resolved(self) -> str:
        return self.plot_comparison_resolved

    @property
    def output_formats(self) -> tuple[str, ...]:
        return self.plot_formats or (self.output_format,)

    @property
    def wprobe_d1c_split(self) -> ScoreSplitSettings | None:
        """Temporary compatibility alias; score_split is the source of truth."""
        return self.wprobe_score_split

    @property
    def compare_cdi(self):
        return self.plot_reference_resolved == "cdi"
