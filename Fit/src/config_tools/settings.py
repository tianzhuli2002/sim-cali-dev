"""Read one fit settings INI into a frozen `Settings` object.

The INI is the only description of a fit. Every key is listed in `Fit/settings/README.md`; unknown sections, unknown
keys and inconsistent combinations fail here, before any ROOT input is opened.

PCBT intervals are written as in the INI (`90-85`, ..., `65-0`, `100-90`) and stored by their upper working point,
the token used in the histogram and parameter names: 90-85 -> "90", ..., 65-0 -> "65", 100-90 -> "100".
"""

from __future__ import annotations

import argparse
import configparser
import math
import os
from dataclasses import dataclass, replace
from pathlib import Path
from types import MappingProxyType

from sample_naming import SOURCE_REGISTRY, is_mapped_primary_stem
from template_mapping import MappedTemplate

TAGGED = ("90", "85", "77", "70", "65")
UNTAGGED = "100"
INTERVALS = {"100-90": "100", "90-85": "90", "85-77": "85", "77-70": "77", "70-65": "70", "65-0": "65"}
INTERVAL_LABEL = {code: label for label, code in INTERVALS.items()}
FLAVOURS = ("b", "c", "l")
LOOSE = ("90", "85", "77")           # loose intervals of the ttbar transfer factors
RECO = "HyPER"
# The D_b and CvsLight children exist in the inputs only at these thresholds (fixed input contract).
BLEP_DB_THRESHOLDS = (3.5, 6)
WPROBE_DB_THRESHOLD = 6
WPROBE_DB_PARENTS = (("65", "100"), ("100", "65"))
ZLL_DB_THRESHOLD = 3.5
ZLL_CVSLIGHT_THRESHOLD = 0.9
# Figure families of `plotdistributions fit --figures` ([plotting] distribution_figures selects those of plotfit).
DISTRIBUTION_FIGURES = ("stages", "paired", "grids", "aggregates", "integrated", "export", "quality", "composition")
TREX_KEYS = ("NumCPU", "DebugLevel", "RatioYmin", "RatioYmax", "LegendNColumns", "CorrelationThreshold",
             "RankingMaxNP", "PlotOptions")


class SettingsError(ValueError):
    """A settings mistake, reported without a traceback."""


@dataclass(frozen=True)
class Policy:
    """How one parameter enters the fit: float, fixed (at `value`), gaussian (relative width `sigma`), cdi or truth."""

    mode: str
    value: float = 1.0
    sigma: float | None = None

    @property
    def tau(self) -> float | None:
        """TREx Gaussian precision 1/sigma of a relative prior width."""
        return None if self.sigma is None else 1.0 / self.sigma

    def __str__(self):
        if self.mode == "fixed":
            return "fixed" if self.value == 1.0 else f"fixed:{self.value:g}"
        if self.mode == "gaussian":
            return f"gaussian:{100 * self.sigma:g}%"
        return self.mode


@dataclass(frozen=True)
class Sources:
    """ROOT file stems (without `_<run>.root`) of one topology."""

    nominal: str
    backgrounds: tuple[str, ...]
    data: str | None = None
    alternative: str | None = None
    mapped_nominal: MappedTemplate | None = None
    mapped_alternative: MappedTemplate | None = None
    alternative_backgrounds: tuple[str, ...] | None = None     # W+c pseudo-data: with alternative_ttbar

    @property
    def observed_backgrounds(self) -> tuple[str, ...]:
        """Backgrounds of the pseudo-data: the nominal ones unless the pseudo-data have their own ttbar."""
        return self.alternative_backgrounds or self.backgrounds

    def yield_owner(self, source):
        mapping, stem = ((self.mapped_nominal, self.nominal) if source == "nominal"
                         else (self.mapped_alternative, self.alternative))
        return mapping.yields if mapping else stem

    @property
    def observed(self) -> tuple[str, ...]:
        """Stems that make the observation: data, or the alternative MC with the nominal backgrounds."""
        return (self.data,) if self.data else (self.alternative, *self.observed_backgrounds)

    @property
    def prediction(self) -> tuple[str, ...]:
        return (self.nominal, *self.backgrounds)


@dataclass(frozen=True)
class BlepRegions:
    selection: str
    sv_mass_edges: tuple
    sv_mass_inclusive: tuple[str, ...]
    mlb_edges: tuple | None          # 100-90 split in m_lb
    db_split: bool                   # 65-0 split at raw D_b 3.5 and 6 (children L, M, H)


@dataclass(frozen=True)
class WprobeRegions:
    sv_mass_edges: tuple             # pairs with a 100-90 jet; all-tagged pairs use one bin over the same range
    db_parents: tuple[tuple[str, str], ...]   # ordered (W1, W2) PCBT pairs split at raw D_b 6 on the 65-0 jet
    leptons: tuple[str, ...] = ("muon",)      # fitted lepton channels; muon also defines the tagging efficiencies
    mass_edges: tuple | None = None           # dijet-mass categories of the 100-90 x 100-90 regions: 0, ..., inf (GeV)


@dataclass(frozen=True)
class ZllRegions:
    sv_mass_edges: tuple
    sv_mass_inclusive: tuple[str, ...]
    cvslight_parents: tuple[str, ...]  # tagged parents split at CvsLight 0.90
    db_split: bool                     # 65-0 split at raw D_b 3.5, the low child again at CvsLight 0.90


@dataclass(frozen=True)
class DileptonRegions:
    sv_mass_edges: tuple
    mlb_edges: tuple                 # 100-90 split in min m(lepton, jet)


@dataclass(frozen=True)
class WcRegions:
    sv_mass_edges: tuple
    pt_edges: tuple                  # probe pT: consecutive [binning] pt bins
    control_region: bool = True      # bottom control region (another tagged jet) beside the signal region
    leptons: tuple = ("electron", "muon")
    signs: tuple = ("OS", "SS")

    @property
    def zones(self):
        return ("SR", "CR") if self.control_region else ("SR",)

    @property
    def pt_bins(self):
        return tuple(zip(self.pt_edges, self.pt_edges[1:]))


@dataclass(frozen=True)
class Norm:
    """One normalisation family: its policy and its pT groups (merged physical bins)."""

    policy: Policy
    pt_edges: tuple


@dataclass(frozen=True)
class Normalisations:
    blep: MappingProxyType | None       # bottom/charm/light -> Norm
    wprobe: MappingProxyType | None     # lcl/lb/bl/bb/cb -> Policy
    zll: MappingProxyType | None        # bottom/charm/light -> Norm
    dilepton: MappingProxyType | None   # bottom/charm/light -> Norm
    wc: MappingProxyType | None         # [normalisation.wc] key -> Policy
    wc_transfer_c_widths: MappingProxyType | None   # pT bin -> Policies: five (per tagged interval) or one (common)
    wc_transfer_b_widths: MappingProxyType | None   # pT bin -> five Policies (per tagged interval)
    bounds: MappingProxyType            # blep/wprobe/zll/dilepton/wc -> (min, max)


@dataclass(frozen=True)
class LooseTransfer:
    """Constrained factors, one per pT bin, on the loose-interval SFs of one flavour in the listed ttbar families."""

    regions: tuple[str, ...]             # wprobe, blep
    widths: MappingProxyType             # pT bin -> gaussian Policy


@dataclass(frozen=True)
class BottomResponse:
    z_transfer: Policy | None           # None without Z regions
    w_transfer: Policy


@dataclass(frozen=True)
class Cdi:
    base_dir: str
    files: MappingProxyType             # flavour -> path below base_dir


@dataclass(frozen=True)
class Plotting:
    """[plotting]: what plotfit draws and how. Presentation only: none of it enters the fit configuration."""

    reference: str                      # truth | cdi | none: the reference drawn by plotsf (and plotsfcompare auto)
    formats: tuple[str, ...]
    flavours: tuple[str, ...]           # SF figures
    show_reference_uncertainty: bool
    correlation_profile: str
    correlation_annotation_threshold: float
    scale_factors: bool                 # the tools plotfit runs: plotsf, plotcorr, plotnftruth, plotdistributions
    correlations: bool
    normalisation_factors: bool
    distributions: bool
    distribution_figures: tuple[str, ...]


@dataclass(frozen=True)
class InputLayout:
    """The physical inputs of a set of regions: input collection, sources, pT grid and region subdivisions.

    It fixes the regions, their sample routes and the probe identities (config_tools.model.build_model) and nothing
    about the likelihood. A fit's `Settings` extends it; the input diagnostics (Postprocess/configs/diagnostics.yml)
    build it without a fit. `fit_target` names the observation: data, or the alternative MC (alt_mc).
    """

    settings_file: str                  # the INI or YAML it was read from
    fit_target: str                     # data | alt_mc
    topology: str                       # ttbar | zll | combined
    tagger: str                         # GN2v01 | GN2Flip
    run_period: str                     # run3 | run2
    postprocess_root: str
    pt_edges: tuple
    ttbar: Sources | None
    zll: Sources | None
    blep: BlepRegions | None
    wprobe: WprobeRegions | None
    zll_regions: ZllRegions | None
    dilepton: Sources | None            # tt dilepton b probes: optional, enabled by [regions.dilepton]
    dilepton_regions: DileptonRegions | None
    wc: Sources | None                  # W+c soft-muon probes: optional, enabled by [regions.wc]
    wc_regions: WcRegions | None

    reco_alg = RECO
    working_points = TAGGED
    tau = False                         # [response.tau]: taus are an own part of the ttbar light templates

    @property
    def has_ttbar(self) -> bool:
        return self.ttbar is not None

    @property
    def has_zll(self) -> bool:
        return self.zll is not None

    @property
    def has_dilepton(self) -> bool:
        return self.dilepton is not None

    @property
    def has_wc(self) -> bool:
        return self.wc is not None

    @property
    def is_run2(self) -> bool:
        return self.run_period == "run2"

    @property
    def pt_bins(self) -> tuple[tuple[int, int], ...]:
        return tuple(zip(self.pt_edges, self.pt_edges[1:]))

    @property
    def split_dir(self) -> str:
        return str(Path(self.postprocess_root) / "splitByPt")

    def stem(self, source: str) -> str:
        """The run-tagged ROOT stem of one source."""
        return f"{source}_{self.run_period}"


@dataclass(frozen=True)
class Settings(InputLayout):
    """One fit: its input layout and the statistical model (SFs, NFs, responses), output and TREx options."""

    fit_name: str
    mcstat_threshold: float
    output_root: str
    scale_factors: MappingProxyType     # flavour -> Policy
    light_65: Policy | None             # light 65-0 policy when it differs from `l`: tie_to_70 or fixed
    sf_bounds: tuple
    norms: Normalisations
    bottom_response: BottomResponse | None
    mlb_tilt: Policy | None
    wpair_purity: Policy | None          # correct-pair scale K_W_<W1 pT>; with wprobe.mass_edges
    cdi: Cdi | None
    plotting: Plotting
    trex: MappingProxyType
    verbose: bool = False
    generator_modelling: str | None = None   # [systematics] generator_modelling: CSV read by exportsf only
    tau: bool = False
    ttbar_light: LooseTransfer | None = None     # T_tt_l_<pt> on the loose light SFs of ttbar
    wprobe_bottom: LooseTransfer | None = None   # T_W_b_<pt> on the loose bottom SFs of the W pairs

    @property
    def config_dir(self) -> str:
        return str(Path(self.output_root) / "configs")

    @property
    def fit_dir(self) -> str:
        return str(Path(self.output_root) / "trex-output")

    @property
    def fit_tag(self) -> str:
        return f"SIM_CAL_{self.tagger}_PCBT_{RECO}_{self.fit_name}"


# ---------------------------------------------------------------------------------------------------------------------


class _Reader:
    """Typed access to one INI file; every key read is recorded so that unused keys fail."""

    def __init__(self, path):
        self.path = Path(path).expanduser().resolve()
        self.config = configparser.ConfigParser(interpolation=None)
        try:
            with self.path.open() as stream:
                self.config.read_file(stream)
        except (OSError, configparser.Error) as error:
            raise SettingsError(f"{self.path}: {error}") from error
        if self.config.defaults():
            raise SettingsError(f"{self.path}: [DEFAULT] is not supported")
        self.used = set()

    @classmethod
    def from_sections(cls, origin, sections):
        """The same typed access to {section: {key: value}} (lists become comma-separated values)."""
        reader = cls.__new__(cls)
        reader.path = Path(origin)
        reader.config = configparser.ConfigParser(interpolation=None)
        text = lambda v: ", ".join(map(text, v)) if isinstance(v, (list, tuple)) else str(v)
        reader.config.read_dict({section: {key: text(value) for key, value in keys.items()}
                                 for section, keys in sections.items()})
        reader.used = set()
        return reader

    def has(self, section, key=None):
        if key is None:
            return self.config.has_section(section)
        return self.config.has_option(section, key)

    def get(self, section, key, default=None):
        self.used.add((section, key))
        if self.config.has_option(section, key):
            return self.config.get(section, key).strip()
        if default is None:
            raise SettingsError(f"[{section}] {key} is required")
        return default

    def choice(self, section, key, values, default=None):
        value = self.get(section, key, default)
        if value not in values:
            raise SettingsError(f"[{section}] {key} = {value}: choose one of {', '.join(values)}")
        return value

    def boolean(self, section, key, default):
        return self.choice(section, key, ("true", "false"), default) == "true"

    def words(self, section, key, default=None):
        raw = self.get(section, key, default)
        values = tuple(word.strip() for word in raw.split(",")) if raw else ()
        if any(not value for value in values) or len(set(values)) != len(values):
            raise SettingsError(f"[{section}] {key}: give distinct comma-separated values")
        return values

    def number(self, section, key, default=None):
        raw = self.get(section, key, default)
        try:
            value = float(raw)
        except ValueError:
            raise SettingsError(f"[{section}] {key} = {raw}: expected a number") from None
        if not math.isfinite(value):
            raise SettingsError(f"[{section}] {key}: expected a finite number")
        return value

    def edges(self, section, key, default=None, allow_inf=False):
        try:
            values = tuple(float(word) for word in self.words(section, key, default))
        except ValueError:
            raise SettingsError(f"[{section}] {key}: give comma-separated numbers") from None
        finite = all(math.isfinite(v) or (allow_inf and v == math.inf) for v in values)
        if len(values) < 2 or not finite or any(b <= a for a, b in zip(values, values[1:])):
            raise SettingsError(f"[{section}] {key}: give at least two increasing edges")
        return tuple(int(v) if math.isfinite(v) and v.is_integer() else v for v in values)

    def intervals(self, section, key, allowed):
        values = self.words(section, key)
        unknown = [value for value in values if value not in INTERVALS or INTERVALS[value] not in allowed]
        if unknown:
            labels = ", ".join(INTERVAL_LABEL[code] for code in allowed)
            raise SettingsError(f"[{section}] {key}: {', '.join(unknown)} not allowed; choose from {labels}")
        return tuple(INTERVALS[value] for value in values)

    def policy(self, section, key, target, default=None, allowed=("float", "fixed", "gaussian")):
        raw = self.get(section, key, default)
        mode, _, argument = raw.partition(":")
        if mode not in allowed or (argument and mode not in ("fixed", "gaussian")):
            raise SettingsError(f"[{section}] {key} = {raw}: choose one of "
                                + ", ".join({"fixed": "fixed, fixed:<value>", "gaussian": "gaussian:<percent>%"}
                                            .get(m, m) for m in allowed))
        if mode == "fixed":
            value = 1.0
            if argument:
                try:
                    value = float(argument)
                except ValueError:
                    raise SettingsError(f"[{section}] {key} = {raw}: invalid fixed value") from None
            if not math.isfinite(value) or value <= 0:
                raise SettingsError(f"[{section}] {key} = {raw}: the fixed value must be positive")
            return Policy("fixed", value=value)
        if mode == "gaussian":
            try:
                if not argument.endswith("%"):
                    raise ValueError
                sigma = float(argument[:-1]) / 100
            except ValueError:
                raise SettingsError(f"[{section}] {key} = {raw}: write gaussian:<percent>%") from None
            if not math.isfinite(sigma) or sigma <= 0:
                raise SettingsError(f"[{section}] {key} = {raw}: the width must be positive")
            return Policy("gaussian", sigma=sigma)
        if mode == "truth" and target != "alt_mc":
            raise SettingsError(f"[{section}] {key} = truth needs [fit] target = alt_mc")
        if mode == "cdi" and target != "data":
            raise SettingsError(f"[{section}] {key} = cdi needs [fit] target = data")
        return Policy(mode)

    def bounds(self, section, default):
        """`low, high` limits of a parameter family, enclosing 1."""
        values = tuple(float(v) for v in self.edges(section, "bounds", default))
        if len(values) != 2 or not 0 <= values[0] < 1 < values[1]:
            raise SettingsError(f"[{section}] bounds: two values enclosing 1")
        return values

    def path_value(self, section, key, override=None):
        """A path relative to the INI; a command-line override is relative to the working directory."""
        value = self.get(section, key)
        if override:
            return str(Path(override).expanduser().resolve())
        path = Path(value).expanduser()
        return str(path if path.is_absolute() else (self.path.parent / path).resolve())

    def group(self, section, key, physical):
        """Optional pT grouping: whole physical bins spanning the physical grid; the physical grid by default."""
        if not self.has(section, key):
            self.used.add((section, key))
            return physical
        edges = self.edges(section, key)
        if edges[0] != physical[0] or edges[-1] != physical[-1] or not set(edges) <= set(physical):
            raise SettingsError(f"[{section}] {key}: groups must merge whole bins of [binning] pt = "
                                + ", ".join(map(str, physical)))
        return edges

    def require_used(self):
        unused = sorted((s, k) for s in self.config.sections() for k in self.config[s] if (s, k) not in self.used)
        if unused:
            section, key = unused[0]
            raise SettingsError(f"[{section}] {key}: not a setting of this fit (see Fit/settings/README.md)")


SECTIONS = {
    "fit", "paths", "binning", "ttbar_samples", "zll_samples", "scale_factors", "regions.blep",
    "regions.blep.mlb_split", "regions.blep.db_split", "regions.wprobe", "regions.wprobe.db_split",
    "regions.wprobe.mass_split", "response.wpair_purity", "regions.zll",
    "regions.zll.cvslight_split", "regions.zll.db_split", "normalisation.blep", "normalisation.wprobe",
    "normalisation.zll", "response.bottom_db", "response.blep_mlb", "cdi", "systematics", "plotting", "trex",
    "dilepton_samples", "regions.dilepton", "normalisation.dilepton",
    "wc_samples", "regions.wc", "normalisation.wc", "response.tau", "response.ttbar_light", "response.wprobe_bottom",
}
TTBAR_SECTIONS = ("ttbar_samples", "regions.blep", "regions.blep.mlb_split", "regions.blep.db_split",
                  "regions.wprobe", "regions.wprobe.db_split", "regions.wprobe.mass_split", "normalisation.blep",
                  "normalisation.wprobe", "response.bottom_db", "response.blep_mlb", "response.wpair_purity", "dilepton_samples", "regions.dilepton",
                  "normalisation.dilepton", "response.tau", "response.ttbar_light", "response.wprobe_bottom")
ZLL_SECTIONS = ("zll_samples", "regions.zll", "regions.zll.cvslight_split", "regions.zll.db_split",
                "normalisation.zll")


def _sources(r, section, topology, target, tagger, run):
    """[ttbar_samples] / [zll_samples] / [dilepton_samples] / [wc_samples]: nominal or yields + templates, backgrounds, and data or alternative."""
    of_role = lambda role: tuple(s for s, src in SOURCE_REGISTRY.items() if src.topology == topology and src.role == role)
    primary, backgrounds_allowed = of_role("primary"), of_role("background")
    if topology == "wc":
        # the W+c regions hold every simulated process: the ttbar sources are added like backgrounds
        backgrounds_allowed += tuple(s for s in primary if s.startswith("Wc_ttbar"))

    def available(key, value):
        periods = SOURCE_REGISTRY[value].periods
        if run not in periods:
            merged = f"Postprocess merges it for {', '.join(periods)}" if periods else "not merged by Postprocess"
            raise SettingsError(f"[{section}] {key} = {value}: no {run} product ({merged})")

    def primary_source(key, value):
        if is_mapped_primary_stem(value, topology):
            raise SettingsError(f"[{section}] {key} = {value}: choose an ordinary primary source here. Select a mapped "
                                "nominal with yields and templates")
        if value not in primary:
            raise SettingsError(f"[{section}] {key} = {value}: choose one of {', '.join(primary)}")
        if SOURCE_REGISTRY[value].components and key not in ("nominal", "alternative"):
            raise SettingsError(f"[{section}] {key} = {value}: a materialized composite (Sherpa SL + Pythia8 or Sherpa "
                                "DL) is only a closure nominal or alternative; not a yields or templates source")
        if tagger == "GN2Flip" and not SOURCE_REGISTRY[value].gn2flip:
            raise SettingsError(f"[{section}] {key} = {value}: this source supplies GN2v01 templates only")
        available(key, value)
        return value

    mapped_nominal = mapped_alternative = None
    mapped = r.has(section, "yields") or r.has(section, "templates")
    if mapped:
        if r.has(section, "nominal"):
            raise SettingsError(f"[{section}]: give either nominal or yields + templates")
        yields, templates = (primary_source(k, r.get(section, k)) for k in ("yields", "templates"))
        try:
            mapping = MappedTemplate(yields, templates)
            nominal = mapping.stem
            if yields != templates:
                mapped_nominal = mapping
        except ValueError as error:
            raise SettingsError(f"[{section}]: {error}") from None
    else:
        nominal = primary_source("nominal", r.get(section, "nominal"))
    backgrounds = r.words(section, "backgrounds")
    unknown = [b for b in backgrounds if b not in backgrounds_allowed]
    if unknown:
        raise SettingsError(f"[{section}] backgrounds: {', '.join(unknown)} unknown; choose from "
                            + ", ".join(backgrounds_allowed))
    for background in backgrounds:
        available("backgrounds", background)
    data = alternative = None
    if target == "data":
        data = r.choice(section, "data", ({"ttbar": "data", "zll": "Zll_data", "dilepton": "Dilepton_data", "wc": "Wc_data"}[topology],))
    if target == "alt_mc":
        alternative = r.get(section, "alternative")
        mapped_alternative = MappedTemplate.from_stem(alternative, topology)
        if mapped_alternative:
            primary_source("alternative yield owner", mapped_alternative.yields)
            primary_source("alternative template owner", mapped_alternative.templates)
        else:
            alternative = primary_source("alternative", alternative)
    alternative_backgrounds = None
    if topology == "wc":
        if target == "alt_mc":
            # the pseudo-data have their own ttbar (coherent with the alternative W+jets generator)
            ttbar = tuple(s for s in primary if s.startswith("Wc_ttbar"))
            replaced = [b for b in backgrounds if b in ttbar]
            if len(replaced) == 1:
                other = r.choice(section, "alternative_ttbar", ttbar)
                available("alternative_ttbar", other)
                alternative_backgrounds = tuple(other if b == replaced[0] else b for b in backgrounds)
        for side in ((nominal, *backgrounds),
                     *(((alternative, *(alternative_backgrounds or backgrounds)),) if target == "alt_mc" else ())):
            for process in ("Wc_ttbar", "Wc_W_jets", "Wc_single_top", "Wc_Z_jets", "Wc_diboson"):
                if sum(s.startswith(process) for s in side) > 1:
                    raise SettingsError(f"[{section}]: {process}* twice in {', '.join(side)}")
    return Sources(nominal, backgrounds, data, alternative, mapped_nominal, mapped_alternative,
                   alternative_backgrounds)


def _light_65(r, target, light):
    """[scale_factors] l_65: the light PCBT 65-0 SFs, by default as `l`.

    tie_to_70 makes SFl 65-0 the same parameter as SFl 70-65 in every pT bin (both intervals keep their own templates
    and efficiencies); fixed[:value] holds it constant while the other light SFs follow `l`.
    """
    if not r.has("scale_factors", "l_65"):
        r.used.add(("scale_factors", "l_65"))
        return None
    if r.get("scale_factors", "l_65") == "tie_to_70":
        policy = Policy("tie_to_70")
    else:
        policy = r.policy("scale_factors", "l_65", target, allowed=("fixed",))
    if light.mode not in ("float", "gaussian"):
        raise SettingsError(f"[scale_factors] l_65 = {policy}: needs a fitted light SF (l = float or gaussian)")
    return policy


def _sv_edges(r, section, default):
    edges = r.edges(section, "sv_mass_edges", default)
    if edges[:2] != (-1000, 0):
        raise SettingsError(f"[{section}] sv_mass_edges must start with the no-SV bin -1000, 0 (MeV)")
    return edges


def _thresholds(r, section, expected):
    try:
        values = tuple(float(v) for v in r.words(section, "thresholds"))
    except ValueError:
        raise SettingsError(f"[{section}] thresholds: give comma-separated numbers") from None
    if values != tuple(float(v) for v in expected):
        raise SettingsError(f"[{section}] thresholds = {r.get(section, 'thresholds')}: the inputs contain this split "
                            f"only at {', '.join(map(str, expected))}")


def _blep(r):
    section = "regions.blep"
    selection = r.choice(section, "selection", ("WAnti90", "base"))
    edges = _sv_edges(r, section, "-1000, 0, 2000, 6000")
    inclusive = r.intervals(section, "sv_mass_inclusive", TAGGED) if r.has(section, "sv_mass_inclusive") else ()
    r.used.add((section, "sv_mass_inclusive"))
    mlb = None
    if r.has("regions.blep.mlb_split"):
        s = "regions.blep.mlb_split"
        if r.intervals(s, "parents", (UNTAGGED,)) != (UNTAGGED,):
            raise SettingsError(f"[{s}] parents = 100-90")
        mlb = r.edges(s, "edges", allow_inf=True)
        if mlb[0] != 0 or mlb[-1] != math.inf:
            raise SettingsError(f"[{s}] edges must start at 0 and end at inf (GeV)")
    db = r.has("regions.blep.db_split")
    if db:
        s = "regions.blep.db_split"
        if r.intervals(s, "parents", ("65",)) != ("65",):
            raise SettingsError(f"[{s}] parents = 65-0")
        _thresholds(r, s, BLEP_DB_THRESHOLDS)
        if selection != "WAnti90":
            raise SettingsError(f"[{s}]: the bLep D_b children exist only for selection = WAnti90")
        if "65" in inclusive:
            raise SettingsError(f"[{section}] sv_mass_inclusive: 65-0 is fitted through its D_b children, "
                                "which have one bin each")
    return BlepRegions(selection, edges, inclusive, mlb, db)


def _wprobe(r):
    section = "regions.wprobe"
    edges = r.edges(section, "sv_mass_edges", "-1000, 0, 10000, 26000")
    parents = ()
    if r.has("regions.wprobe.db_split"):
        s = "regions.wprobe.db_split"
        pairs = []
        for word in r.words(s, "parents"):
            pair = tuple(part.strip() for part in word.split("x"))
            codes = tuple(INTERVALS.get(part) for part in pair)
            if codes not in WPROBE_DB_PARENTS:
                raise SettingsError(f"[{s}] parents: {word} unknown; choose 65-0 x 100-90, 100-90 x 65-0")
            pairs.append(codes)
        parents = tuple(pairs)
        _thresholds(r, s, (WPROBE_DB_THRESHOLD,))
    leptons = tuple(r.words(section, "leptons")) if r.has(section, "leptons") else ("muon",)
    if leptons not in (("muon",), ("muon", "electron")):
        raise SettingsError(f"[{section}] leptons: choose muon, or muon, electron")
    mass = None
    if r.has("regions.wprobe.mass_split"):
        s = "regions.wprobe.mass_split"
        if tuple(tuple(INTERVALS.get(p.strip()) for p in w.split("x")) for w in r.words(s, "parents")) \
                != ((UNTAGGED, UNTAGGED),):
            raise SettingsError(f"[{s}] parents = 100-90 x 100-90")
        try:
            inner = tuple(float(word) for word in r.words(s, "edges"))
        except ValueError:
            raise SettingsError(f"[{s}] edges: give comma-separated numbers") from None
        if not inner or not all(math.isfinite(v) and v > 0 for v in inner) or any(b <= a for a, b in zip(inner, inner[1:])):
            raise SettingsError(f"[{s}] edges: increasing positive dijet-mass edges (GeV); 0 and inf are implied")
        mass = (0, *(int(v) if v.is_integer() else v for v in inner), math.inf)
        if "electron" in leptons:
            raise SettingsError(f"[{s}]: not defined for the electron W pairs (they have no 100-90 x 100-90 region)")
    return WprobeRegions(edges, parents, leptons, mass)


def _zll_regions(r, tagger):
    section = "regions.zll"
    edges = _sv_edges(r, section, "-1000, 0, 3000, 6000")
    inclusive = r.intervals(section, "sv_mass_inclusive", (UNTAGGED, *TAGGED)) \
        if r.has(section, "sv_mass_inclusive") else ()
    r.used.add((section, "sv_mass_inclusive"))
    cvslight = ()
    if r.has("regions.zll.cvslight_split"):
        s = "regions.zll.cvslight_split"
        cvslight = r.intervals(s, "parents", TAGGED[:4])
        _thresholds(r, s, (ZLL_CVSLIGHT_THRESHOLD,))
    db = r.has("regions.zll.db_split")
    if db:
        s = "regions.zll.db_split"
        if r.intervals(s, "parents", ("65",)) != ("65",):
            raise SettingsError(f"[{s}] parents = 65-0")
        _thresholds(r, s, (ZLL_DB_THRESHOLD,))
        if r.number(s, "low_cvslight_threshold") != ZLL_CVSLIGHT_THRESHOLD:
            raise SettingsError(f"[{s}] low_cvslight_threshold: the inputs split D_b < 3.5 only at 0.9")
        if cvslight != TAGGED[:4]:
            raise SettingsError(f"[{s}] needs [regions.zll.cvslight_split] parents = 90-85, 85-77, 77-70, 70-65: "
                                "the D_b children come from the same CvsLight-split production")
    if (cvslight or db) and tagger != "GN2v01":
        raise SettingsError("[regions.zll.*_split]: the CvsLight and D_b children exist only for tagger = GN2v01")
    return ZllRegions(edges, inclusive, cvslight, db)


def _dilepton(r):
    section = "regions.dilepton"
    edges = _sv_edges(r, section, "-1000, 0, 2000, 6000")
    mlb = r.edges(section, "mlb_edges", allow_inf=True)
    if mlb != (0, 150, math.inf):
        raise SettingsError(f"[{section}] mlb_edges: the inputs split 100-90 only at 150 GeV (0, 150, inf)")
    return DileptonRegions(edges, mlb)


def _wc(r, pt):
    section = "regions.wc"
    edges = r.edges(section, "sv_mass_edges", "-1000, 10000")
    if edges[0] != -1000:
        raise SettingsError(f"[{section}] sv_mass_edges must start at -1000 (MeV; a jet without SV has -1000)")
    wc_pt = r.edges(section, "pt", "140, 400")
    physical = tuple(zip(pt, pt[1:]))
    if any(b not in physical for b in zip(wc_pt, wc_pt[1:])):
        raise SettingsError(f"[{section}] pt: consecutive [binning] pt bins of " + ", ".join(map(str, pt)))

    def chosen(key, allowed):
        values = r.words(section, key, ", ".join(allowed))
        if not values or not set(values) <= set(allowed):
            raise SettingsError(f"[{section}] {key}: choose from {', '.join(allowed)}")
        return tuple(v for v in allowed if v in values)

    return WcRegions(edges, wc_pt, r.boolean(section, "control_region", "true"),
                     chosen("leptons", ("electron", "muon")), chosen("signs", ("OS", "SS")))


def read_regions(origin, regions, tagger="GN2v01"):
    """(BlepRegions, WprobeRegions, ZllRegions) of a mapping {population: {key: value, <split>: {key: value}}} with
    the keys and checks of the [regions.*] sections of a settings INI; a missing population gives None."""
    sections = {}
    for population, keys in regions.items():
        if population not in ("blep", "wprobe", "zll"):
            raise SettingsError(f"regions.{population}: unknown population (blep, wprobe, zll)")
        sections[f"regions.{population}"] = {k: v for k, v in keys.items() if not isinstance(v, dict)}
        sections.update({f"regions.{population}.{k}": v for k, v in keys.items() if isinstance(v, dict)})
    unknown = sorted(set(sections) - SECTIONS)
    if unknown:
        raise SettingsError(f"{origin}: {unknown[0]}: unknown subdivision (see Fit/settings/README.md)")
    r = _Reader.from_sections(origin, sections)
    try:
        layout = (_blep(r) if "blep" in regions else None, _wprobe(r) if "wprobe" in regions else None,
                  _zll_regions(r, tagger) if "zll" in regions else None)
        r.require_used()
    except SettingsError as error:
        raise SettingsError(f"{origin}: {error}") from None
    return layout

def _transfer_widths(r, section, key, pt_bins, lengths):
    """`transfer_c_widths`, `transfer_b_widths`: one line `LOW-HIGH: w1, ..., w5` (%, intervals 90-85 ... 65-0) per W+c
    pT bin. `lengths`: the allowed numbers of widths, (5, 1) where one width common to the five is allowed."""
    expected = {f"{lo}-{hi}": (lo, hi) for lo, hi in pt_bins}
    widths = {}
    for line in r.get(section, key).splitlines():
        label, _, values = line.partition(":")
        label = label.strip()
        if label not in expected or expected[label] in widths:
            raise SettingsError(f"[{section}] {key}: '{line}': give each pT bin of [regions.wc] once: "
                                + ", ".join(expected))
        try:
            sigmas = tuple(float(v) / 100 for v in values.split(","))
        except ValueError:
            raise SettingsError(f"[{section}] {key}: '{line}': give comma-separated widths in %") from None
        if len(sigmas) not in lengths or not all(math.isfinite(v) and v > 0 for v in sigmas):
            raise SettingsError(f"[{section}] {key}: '{line}': give {len(TAGGED)} positive widths (90-85 ... 65-0)"
                                + (" or one common one" if 1 in lengths else ""))
        widths[expected[label]] = tuple(Policy("gaussian", sigma=v) for v in sigmas)
    missing = [label for label, pt in expected.items() if pt not in widths]
    if missing:
        raise SettingsError(f"[{section}] {key}: no widths for the pT bin {', '.join(missing)}")
    return MappingProxyType(widths)


def _norms(r, target, pt, has_tt, has_z, has_dilepton, wc_regions):
    bounds = {}
    blep = wprobe = zll = dilepton = wc = wc_widths = wc_b_widths = None
    if has_tt:
        s = "normalisation.blep"
        blep = MappingProxyType({f: Norm(r.policy(s, f, target, "float"), r.group(s, f + "_pt_bins", pt))
                                 for f in ("bottom", "charm", "light")})
        bounds["blep"] = r.bounds(s, "0.3, 2.0")
        s = "normalisation.wprobe"
        # one light+charm rate (ll, lc, cl) and the lb and bl rates per W1 x W2 pT cell
        policies = {k: r.policy(s, k, target, "float") for k in ("lcl", "lb", "bl")}
        for k in ("bb", "cb"):          # global bb and cb+bc rates exist only when listed
            if r.has(s, k):
                policies[k] = r.policy(s, k, target)
        if r.has(s, "charm"):           # charm abundance of the cl and of the lc pairs relative to ll, per W1 pT bin
            policies["charm"] = r.policy(s, "charm", target)
        wprobe = MappingProxyType(policies)
        bounds["wprobe"] = r.bounds(s, "0.3, 2.0")
    if has_z:
        s = "normalisation.zll"
        zll = MappingProxyType({f: Norm(r.policy(s, f, target, "float"), r.group(s, f + "_pt_bins", pt))
                                for f in ("light", "charm", "bottom")})
        bounds["zll"] = r.bounds(s, "0.3, 2.0")
    if has_dilepton:
        s = "normalisation.dilepton"
        dilepton = MappingProxyType({f: Norm(r.policy(s, f, target, "float"), r.group(s, f + "_pt_bins", pt))
                                     for f in ("bottom", "charm", "light")})
        bounds["dilepton"] = r.bounds(s, "0.3, 2.0")
    if wc_regions:
        s = "normalisation.wc"
        # per pT bin; see parameters.wc_norm_blocks. A key of an absent region or channel is an unknown key.
        defaults = {"charm": "float", "double_charm": "gaussian:30%", "bottom": "float", "light": "float",
                    "transfer_c": "gaussian:5%", "transfer_b": "gaussian:4%", "transfer_l": "gaussian:10%"}
        if len(wc_regions.signs) == 2:
            defaults["light_asymmetry"] = "gaussian:3.2%"
        if "muon" in wc_regions.leptons:
            defaults["prompt_muon"] = "gaussian:20%"
        if wc_regions.control_region:
            defaults.update(bottom_control_ratio="gaussian:5%", charm_control="gaussian:20%",
                            light_control="gaussian:20%")
        if r.has(s, "transfer_c_widths"):
            if r.has(s, "transfer_c"):
                raise SettingsError(f"[{s}] give transfer_c or transfer_c_widths, not both")
            del defaults["transfer_c"]
            wc_widths = _transfer_widths(r, s, "transfer_c_widths", wc_regions.pt_bins, (len(TAGGED), 1))
        if r.has(s, "transfer_b_widths"):
            if r.has(s, "transfer_b"):
                raise SettingsError(f"[{s}] give transfer_b or transfer_b_widths, not both")
            del defaults["transfer_b"]
            wc_b_widths = _transfer_widths(r, s, "transfer_b_widths", wc_regions.pt_bins, (len(TAGGED),))
        wc = {k: r.policy(s, k, target, default) for k, default in defaults.items()}
        if wc_widths:
            wc["transfer_c"] = Policy("widths")
        if wc_b_widths:
            wc["transfer_b"] = Policy("widths")
        if r.has(s, "transfer_c_common"):
            if not wc_widths or any(len(v) != len(TAGGED) for v in wc_widths.values()):
                raise SettingsError(f"[{s}] transfer_c_common needs transfer_c_widths with {len(TAGGED)} widths in "
                                    "every pT bin")
            wc["transfer_c_common"] = r.policy(s, "transfer_c_common", target, allowed=("gaussian",))
        wc = MappingProxyType(wc)
        bounds["wc"] = r.bounds(s, "0.3, 2.0")
    return Normalisations(blep, wprobe, zll, dilepton, wc, wc_widths, wc_b_widths, MappingProxyType(bounds))


def _response(r, target, has_tt, has_z, blep, wprobe, zll_regions):
    bottom = tilt = purity = None
    if r.has("response.bottom_db"):
        s = "response.bottom_db"
        if not has_tt or not blep.db_split:
            raise SettingsError(f"[{s}] is measured in the bLep D_b children: it needs [regions.blep.db_split]")
        if set(wprobe.db_parents) != set(WPROBE_DB_PARENTS):
            raise SettingsError(f"[{s}] transfers the bLep response to the W probes: it needs "
                                "[regions.wprobe.db_split] parents = 65-0 x 100-90, 100-90 x 65-0")
        z = None
        if has_z and r.has(s, "z_transfer") and r.get(s, "z_transfer") == "none":
            pass    # explicit: measured in bLep, transferred to the W probes only; Z keeps its MC D_b distribution
        elif has_z:
            if not zll_regions.db_split:
                raise SettingsError(f"[{s}] transfers the response to the Z D_b children: it needs "
                                    "[regions.zll.db_split] (or z_transfer = none)")
            z = r.policy(s, "z_transfer", target)
        w = r.policy(s, "w_transfer", target)
        for key, value in (("z_transfer", z), ("w_transfer", w)):
            if value is not None and value.mode == "fixed" and value.value != 1.0:
                raise SettingsError(f"[{s}] {key}: a fixed transfer is 1 (no transfer correction)")
        bottom = BottomResponse(z, w)
    if r.has("response.blep_mlb"):
        s = "response.blep_mlb"
        if not has_tt or blep.mlb_edges is None:
            raise SettingsError(f"[{s}] tilts the light bLep 100-90 m_lb templates: it needs [regions.blep.mlb_split]")
        tilt = r.policy(s, "light_tilt", target, allowed=("float", "gaussian"))
    split = has_tt and wprobe.mass_edges is not None
    if r.has("response.wpair_purity") != split:
        raise SettingsError("[response.wpair_purity] and [regions.wprobe.mass_split] come together: the dijet-mass "
                            "categories identify the correct-pair scale")
    if split:
        purity = r.policy("response.wpair_purity", "scale", target, allowed=("float",))
    return bottom, tilt, purity


def _loose_widths(r, section, pt_bins):
    """`loose = LOW-HIGH: <percent>%, ...`: one gaussian width around 1 for each pT bin."""
    expected = {f"{lo}-{hi}": (lo, hi) for lo, hi in pt_bins}
    widths = {}
    for item in r.words(section, "loose"):
        label, _, text = item.partition(":")
        label, text = label.strip(), text.strip()
        if label not in expected or expected[label] in widths:
            raise SettingsError(f"[{section}] loose: '{item}': give each pT bin once: " + ", ".join(expected))
        try:
            if not text.endswith("%"):
                raise ValueError
            sigma = float(text[:-1]) / 100
        except ValueError:
            raise SettingsError(f"[{section}] loose: '{item}': write LOW-HIGH: <percent>%") from None
        if not math.isfinite(sigma) or sigma <= 0:
            raise SettingsError(f"[{section}] loose: '{item}': the width must be positive")
        widths[expected[label]] = Policy("gaussian", sigma=sigma)
    missing = [label for label, pt in expected.items() if pt not in widths]
    if missing:
        raise SettingsError(f"[{section}] loose: no width for the pT bin {', '.join(missing)}")
    return MappingProxyType(widths)


def _tau_and_transfers(r, pt_bins, has_tt, has_z, has_dilepton, has_wc):
    tau, light, bottom = False, None, None
    if r.has("response.tau"):
        r.choice("response.tau", "scale", ("fixed",))
        if has_dilepton or has_wc:
            raise SettingsError("[response.tau] is defined for the W pairs and the b-enhanced region only: not with "
                                "[regions.dilepton] or [regions.wc]")
        tau = True
    if r.has("response.ttbar_light"):
        s = "response.ttbar_light"
        if not tau:
            raise SettingsError(f"[{s}] needs [response.tau]")
        if not has_z:
            raise SettingsError(f"[{s}] leaves the light SF to the Z regions: it needs topology = combined")
        regions = r.words(s, "regions")
        if regions not in (("wprobe",), ("wprobe", "blep")):
            raise SettingsError(f"[{s}] regions: choose wprobe, or wprobe, blep")
        light = LooseTransfer(regions, _loose_widths(r, s, pt_bins))
    if r.has("response.wprobe_bottom"):
        bottom = LooseTransfer(("wprobe",), _loose_widths(r, "response.wprobe_bottom", pt_bins))
    return tau, light, bottom


def _plotting(r, target):
    s = "plotting"
    reference = r.choice(s, "reference", ("auto", "truth", "cdi", "none"), "auto")
    if reference == "auto":
        # MC-to-MC: the generator truth; a data fit: the external CDI of its [cdi] section (direct tag only: a GN2Flip
        # fit has no [cdi] section, so no reference)
        reference = "truth" if target == "alt_mc" else ("cdi" if r.has("cdi") else "none")
    if reference == "truth" and target != "alt_mc":
        raise SettingsError("[plotting] reference = truth needs [fit] target = alt_mc")
    if reference == "cdi" and (target != "data" or not r.has("cdi")):
        raise SettingsError("[plotting] reference = cdi needs [fit] target = data and a [cdi] section")
    try:
        formats = parse_formats(r.get(s, "formats", "pdf, png"))
    except ValueError as error:
        raise SettingsError(f"[plotting] {error}") from None
    flavours = r.words(s, "flavours", "b, c, l")
    if not set(flavours) <= set(FLAVOURS):
        raise SettingsError("[plotting] flavours: some of b, c, l")
    threshold = r.number(s, "correlation_annotation_threshold", "0.30")
    if not 0 <= threshold <= 1:
        raise SettingsError("[plotting] correlation_annotation_threshold must be in [0, 1]")
    try:
        figures = parse_figures(r.get(s, "distribution_figures", "integrated, quality"))
    except ValueError as error:
        raise SettingsError(f"[plotting] distribution_figures: {error}") from None
    return Plotting(reference, formats, flavours, r.boolean(s, "show_reference_uncertainty", "true"),
                    r.choice(s, "correlation_profile", ("compact", "standard", "full"), "standard"), threshold,
                    r.boolean(s, "scale_factors", "true"), r.boolean(s, "correlations", "true"),
                    r.boolean(s, "normalisation_factors", "true"), r.boolean(s, "distributions", "true"), figures)


def parse_figures(raw: str) -> tuple[str, ...]:
    """Figure families of plotdistributions fit (comma-separated)."""
    figures = tuple(item.strip() for item in raw.split(",") if item.strip())
    if not figures or not set(figures) <= set(DISTRIBUTION_FIGURES) or len(set(figures)) != len(figures):
        raise ValueError(f"{raw}: distinct values from {', '.join(DISTRIBUTION_FIGURES)}")
    return figures


def parse_formats(raw) -> tuple[str, ...]:
    """Figure formats from a comma-separated string or a sequence: distinct values from pdf, png."""
    items = raw.split(",") if isinstance(raw, str) else list(raw)
    formats = tuple(str(item).strip().lstrip(".").lower() for item in items if str(item).strip())
    if not formats or not set(formats) <= {"pdf", "png"} or len(set(formats)) != len(formats):
        raise ValueError(f"formats = {raw}: distinct values from pdf, png")
    return formats


def read_settings(path, *, postprocess_root=None, output_root=None, verbose=False) -> Settings:
    """Parse and check one settings file. `postprocess_root`/`output_root` override [paths] for this run."""
    r = _Reader(path)
    try:
        return _read(r, postprocess_root, output_root, verbose)
    except SettingsError as error:
        raise SettingsError(f"{r.path}: {error}") from None


def _read(r, postprocess_override, output_override, verbose):
    unknown = sorted(set(r.config.sections()) - SECTIONS)
    if unknown:
        raise SettingsError(f"[{unknown[0]}]: unknown section (see Fit/settings/README.md)")
    name = r.get("fit", "name")
    if not name or any(c in name for c in "/\\ ") or name in (".", ".."):
        raise SettingsError("[fit] name must be one word usable as a directory name")
    target = r.choice("fit", "target", ("data", "alt_mc"))
    topology = r.choice("fit", "topology", ("ttbar", "zll", "combined", "wc"))
    tagger = r.choice("fit", "tagger", ("GN2v01", "GN2Flip"), "GN2v01")
    run = r.choice("fit", "run_period", ("run3", "run2"), "run3")
    mcstat = r.number("fit", "mcstat_threshold", "0.02")
    if not 0 <= mcstat < 1:
        raise SettingsError("[fit] mcstat_threshold must satisfy 0 <= value < 1")
    has_tt, has_z = topology in ("ttbar", "combined"), topology in ("zll", "combined")
    for section in TTBAR_SECTIONS if not has_tt else ():
        if r.has(section):
            raise SettingsError(f"[{section}] needs topology = ttbar or combined")
    for section in ZLL_SECTIONS if not has_z else ():
        if r.has(section):
            raise SettingsError(f"[{section}] needs topology = zll or combined")
    if has_tt and tagger != "GN2v01":
        raise SettingsError("[fit] tagger = GN2Flip: the ttbar regions are GN2v01 only; GN2Flip is a Z-only reference")

    has_dilepton = r.has("regions.dilepton")
    for section in ("dilepton_samples", "normalisation.dilepton"):
        if r.has(section) and not has_dilepton:
            raise SettingsError(f"[{section}] needs [regions.dilepton]")
    has_wc = r.has("regions.wc")
    for section in ("wc_samples", "normalisation.wc"):
        if r.has(section) and not has_wc:
            raise SettingsError(f"[{section}] needs [regions.wc]")
    if topology == "wc" and not has_wc:
        raise SettingsError("[fit] topology = wc (the W+c population alone) needs [regions.wc]")

    pt = r.edges("binning", "pt")
    if any(not isinstance(edge, int) for edge in pt):
        raise SettingsError("[binning] pt: whole GeV edges (they name the projected histograms)")

    ttbar = _sources(r, "ttbar_samples", "ttbar", target, tagger, run) if has_tt else None
    zll = _sources(r, "zll_samples", "zll", target, tagger, run) if has_z else None
    dilepton = _sources(r, "dilepton_samples", "dilepton", target, tagger, run) if has_dilepton else None
    wc = _sources(r, "wc_samples", "wc", target, tagger, run) if has_wc else None
    sf = MappingProxyType({f: r.policy("scale_factors", f, target, allowed=("float", "fixed", "gaussian", "cdi",
                                                                             "truth")) for f in FLAVOURS})
    sf_bounds = r.bounds("scale_factors", "0.1, 3.0")
    light_65 = _light_65(r, target, sf["l"])

    blep = _blep(r) if has_tt else None
    wprobe = _wprobe(r) if has_tt else None
    zll_regions = _zll_regions(r, tagger) if has_z else None
    dilepton_regions = _dilepton(r) if has_dilepton else None
    wc_regions = _wc(r, pt) if has_wc else None
    norms = _norms(r, target, pt, has_tt, has_z, has_dilepton, wc_regions)
    for f in FLAVOURS if has_wc else ():
        if sf[f].mode == "float" and norms.wc[f"transfer_{f}"].mode == "float":
            raise SettingsError(f"[normalisation.wc] transfer_{f} = float with [scale_factors] {f} = float is exactly "
                                f"degenerate (only the product T_Wc_{f} x SF{f} enters the W+c likelihood): use "
                                "gaussian:<percent>% or fixed")
    bottom, tilt, purity = _response(r, target, has_tt, has_z, blep, wprobe, zll_regions)
    tau, ttbar_light, wprobe_bottom = _tau_and_transfers(r, tuple(zip(pt, pt[1:])), has_tt, has_z, has_dilepton,
                                                         has_wc)

    cdi = None
    needs_cdi = any(p.mode == "cdi" for p in sf.values())
    plotting = _plotting(r, target)
    if tagger == "GN2Flip" and (r.has("cdi") or needs_cdi):
        raise SettingsError("[cdi]: there is no GN2Flip CDI; use no [cdi] section and no cdi policy")
    if r.has("cdi") or needs_cdi:
        cdi = Cdi(r.path_value("cdi", "base_dir"), MappingProxyType({f: r.get("cdi", f + "_file") for f in FLAVOURS}))
        # comb_CDI names its analyses by period (...-RUN2-MC20-..., ...-RUN3-MC23-...): refuse the other period's CDI.
        other = {"run3": "RUN2", "run2": "RUN3"}[run]
        wrong = [f for f in FLAVOURS if other in os.path.join(cdi.base_dir, cdi.files[f]).upper()]
        if wrong:
            raise SettingsError(f"[cdi] {', '.join(f + '_file' for f in wrong)}: a {other} CDI for a {run} fit")
    generator_modelling = r.path_value("systematics", "generator_modelling") if r.has("systematics") else None
    trex = MappingProxyType({key: r.get("trex", key) for key in TREX_KEYS if r.has("trex", key)})
    if r.has("trex"):
        extra = sorted(set(r.config["trex"]) - {k.lower() for k in TREX_KEYS})
        if extra:
            raise SettingsError(f"[trex] {extra[0]}: only {', '.join(TREX_KEYS)} may be set")
        r.used.update(("trex", key) for key in r.config["trex"])

    output_root = r.path_value("paths", "output_root", output_override)
    recorded = recorded_inputs(output_root, f"SIM_CAL_{tagger}_PCBT_{RECO}_{name}")
    r.used.add(("paths", "postprocess_root"))
    if postprocess_override:
        postprocess_root = str(Path(postprocess_override).expanduser().resolve())
    elif r.has("paths", "postprocess_root"):
        postprocess_root = r.path_value("paths", "postprocess_root")
    else:
        postprocess_root = recorded or master_inputs()
    if recorded and Path(recorded).resolve() != Path(postprocess_root).resolve():
        raise SettingsError(f"the fit in {output_root} was made from the inputs {recorded}, not {postprocess_root}: "
                            "omit --postprocess-root (and [paths] postprocess_root) to use its inputs, or choose a new "
                            "--output-root")
    r.require_used()
    return Settings(
        settings_file=str(r.path), fit_name=name, fit_target=target, topology=topology, tagger=tagger,
        run_period=run, mcstat_threshold=mcstat, postprocess_root=postprocess_root, output_root=output_root,
        pt_edges=pt, ttbar=ttbar, zll=zll, scale_factors=sf, light_65=light_65, sf_bounds=sf_bounds, blep=blep,
        wprobe=wprobe,
        zll_regions=zll_regions, dilepton=dilepton, dilepton_regions=dilepton_regions, wc=wc,
        wc_regions=wc_regions, norms=norms, bottom_response=bottom, mlb_tilt=tilt, wpair_purity=purity, cdi=cdi,
        plotting=plotting,
        trex=trex, verbose=verbose, generator_modelling=generator_modelling, tau=tau, ttbar_light=ttbar_light,
        wprobe_bottom=wprobe_bottom,
    )


MASTER_POSTPROCESS_CONFIG = Path(__file__).resolve().parents[3] / "Postprocess" / "configs" / "postprocess.yml"


def recorded_inputs(output_root, fit_tag):
    """The input collection of an existing fit: the parent of the HistoPath of its generated config, else None."""
    config = Path(output_root) / "configs" / f"config_{fit_tag}.config"
    if not config.is_file():
        return None
    for line in config.read_text().splitlines():
        key, _, value = line.strip().partition(":")
        if key == "HistoPath":
            return str(Path(value.strip()).parent)
    raise SettingsError(f"{config}: no HistoPath")


def master_inputs():
    """output_root of the master Postprocess configuration (Postprocess/configs/postprocess.yml), if it exists."""
    import yaml

    with MASTER_POSTPROCESS_CONFIG.open() as stream:
        root = Path(str(yaml.safe_load(stream).get("output_root", ""))).expanduser()
    if not root.is_absolute():
        root = MASTER_POSTPROCESS_CONFIG.parent / root
    if not (root / "splitByPt").is_dir():
        raise SettingsError(f"no fit inputs: {root}/splitByPt (output_root of {MASTER_POSTPROCESS_CONFIG}) does not "
                            "exist; set [paths] postprocess_root or pass --postprocess-root DIR")
    return str(root.resolve())

def add_arguments(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """The settings options shared by genconfig, runfit and the plotting commands."""
    parser.add_argument("--settings", dest="settings_file", required=True, help="fit settings INI")
    parser.add_argument("--postprocess-root", help="Postprocess output directory with the fit inputs (default "
                        "[paths] postprocess_root, else the inputs of an existing fit in the output root, else "
                        "output_root of Postprocess/configs/postprocess.yml)")
    parser.add_argument("--output-root", help="write to this fit directory instead of [paths] output_root")
    parser.add_argument("--verbose", action="store_true")
    return parser


def with_formats(settings, raw):
    """The settings with a --formats override of [plotting] formats (None keeps them)."""
    if raw is None:
        return settings
    return replace(settings, plotting=replace(settings.plotting, formats=parse_formats(raw)))


def from_arguments(args) -> Settings:
    return read_settings(args.settings_file, postprocess_root=args.postprocess_root,
                         output_root=args.output_root, verbose=args.verbose)
