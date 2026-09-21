"""Small physical settings objects used by Fit configuration and plotting."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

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


@dataclass(frozen=True)
class WProbeNormSettings:
    model: str
    pair_pt_bins: tuple[int | float, ...]
    charm_pt_bins: tuple[int | float, ...] | None = None
    policies: dict[str, ParameterSetting] = field(default_factory=dict)

    def setting(self, family: str) -> ParameterSetting:
        return self.policies.get(family, ParameterSetting("float"))


@dataclass(frozen=True)
class D1cMigrationSettings:
    model: str
    parameter: ParameterSetting
    min_neff: float


@dataclass(frozen=True)
class ZllNormSettings:
    model: str
    light_pt_bins: tuple[int | float, ...]
    charm_pt_bins: tuple[int | float, ...]
    bottom_pt_bins: tuple[int | float, ...]
    policies: dict[str, ParameterSetting] = field(default_factory=dict)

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

    @property
    def category_edges(self) -> tuple[float, ...]:
        return self.edges

    @property
    def threshold(self) -> float | None:
        """Compatibility view for one-edge binary/ordered splits."""
        return self.edges[0] if len(self.edges) == 1 else None


@dataclass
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
    zll_score_split: ScoreSplitSettings | None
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
    postprocess_config: str = ""
    generated_sample_blocks: list[dict] = field(default_factory=list, repr=False)
    d1c_migration: D1cMigrationSettings | None = None
    zll_raw_gn2_split: ScoreSplitSettings | None = None
    zll_light_65_policy: str = "free"
    d1c_migration_audit: list[dict] = field(default_factory=list, repr=False)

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
