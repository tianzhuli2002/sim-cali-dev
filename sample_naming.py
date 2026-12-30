"""Sample names shared by FastFrames, Postprocess and Fit.

A FastFrames sample is `<stem>_<year>` (the separately produced Powheg+Pythia8 Z+jets sample is `<stem>_run3`).
Postprocess merges the years of one run period into `<stem>_<period>.root` (all/ and splitByPt/), and a mapped
generator product is `<templates>Shape_<yields>Yield` (template_mapping.py). SOURCE_REGISTRY describes every stem:
its process, generator, role and the run periods with a maintained merged product.
"""

from __future__ import annotations

from dataclasses import dataclass
import re

RUN_PERIODS = {"run2": ("2015", "2016", "2017", "2018"), "run3": ("2022", "2023", "2024")}
RUN2_RUN3 = ("run2", "run3")


@dataclass(frozen=True)
class PhysicsSource:
    """One FastFrames sample stem or materialised composite."""

    topology: str                       # ttbar | zll | dilepton | wc
    generator: str
    description: str
    role: str                           # primary | background | data | component | validation
    periods: tuple[str, ...] = RUN2_RUN3    # run periods with a maintained merged product
    gn2flip: bool = True                # GN2Flip branches available
    components: tuple[str, ...] = ()    # a composite: the sum of these stems

    @property
    def fit_primary(self) -> bool:
        """A nominal, alternative, yield or template source of a fit."""
        return self.role == "primary"


SOURCE_REGISTRY = {
    # single-lepton ttbar (bLep and W probes)
    "data": PhysicsSource("ttbar", "", "collision data", "data"),
    "ttbar_nonallhad": PhysicsSource("ttbar", "Pythia8", "Powheg+Pythia8 non-all-hadronic ttbar (nominal)", "primary"),
    "ttbar_nonallhad_Herwig": PhysicsSource("ttbar", "Herwig", "Powheg+Herwig7 non-all-hadronic ttbar", "primary"),
    "ttbar_nonallhad_hdamp": PhysicsSource("ttbar", "Pythia8 hdamp", "Powheg+Pythia8 non-all-hadronic ttbar, hdamp = 517.5 GeV",
                                           "primary", periods=("run3",)),
    "ttbar_nonallhad_pThard1": PhysicsSource("ttbar", "Pythia8 pThard", "Powheg+Pythia8 non-all-hadronic ttbar, pThard = 1",
                                             "primary", periods=("run3",)),
    "ttbar_nonallhad_Sherpa": PhysicsSource("ttbar", "Sherpa", "Sherpa single-lepton ttbar (700809/700810)", "primary",
                                            periods=("run3",)),
    # The MC-to-MC nominal: the materialised sum of its components, fitted as one ordinary nominal (its Pythia8
    # dilepton part takes the same SFs and NFs as every other ttbar template).
    "ttbar_nonallhad_SherpaSL_PPy8DL": PhysicsSource(
        "ttbar", "Sherpa SL + Pythia8 DL", "Sherpa single-lepton plus Powheg+Pythia8 dilepton ttbar", "primary",
        periods=("run3",), components=("ttbar_nonallhad_Sherpa", "ttbar_dilep_PPy8")),
    "ttbar_dilep_PPy8": PhysicsSource("ttbar", "Pythia8", "Powheg+Pythia8 dilepton ttbar (601230)", "component",
                                      periods=("run3",)),
    # The Sherpa-only sum of single-lepton and dilepton ttbar.
    "ttbar_nonallhad_SherpaSL_SherpaDL": PhysicsSource(
        "ttbar", "Sherpa", "Sherpa single-lepton plus Sherpa dilepton ttbar", "primary",
        periods=("run3",), components=("ttbar_nonallhad_Sherpa", "ttbar_dilep_Sherpa")),
    "ttbar_dilep_Sherpa": PhysicsSource("ttbar", "Sherpa", "Sherpa dilepton ttbar (700808)", "component",
                                        periods=("run3",)),
    "W_jets_Sherpa": PhysicsSource("ttbar", "Sherpa", "W+jets background", "background"),
    "Z_jets_Sherpa": PhysicsSource("ttbar", "Sherpa", "Z+jets background", "background"),
    "single_top": PhysicsSource("ttbar", "Powheg+Pythia8", "single-top background", "background"),
    "diboson": PhysicsSource("ttbar", "Sherpa", "diboson background", "background"),
    "ttbar_cb_validation": PhysicsSource("ttbar", "Pythia8", "dedicated heavy-flavour validation sample", "validation",
                                         periods=()),
    # Z+jets (light-enhanced probes)
    "Zll_data": PhysicsSource("zll", "", "collision data", "data"),
    "Zll_Z_jets_Sherpa": PhysicsSource("zll", "Sherpa", "Sherpa Z+jets", "primary"),
    "Zll_Z_jets_MadGraph": PhysicsSource("zll", "MadGraph", "MadGraph+Pythia8 Z+jets", "primary"),
    "Zll_Z_jets_Powheg_Pythia": PhysicsSource("zll", "Powheg+Pythia8", "Powheg+Pythia8 Z+jets (2LOSZ_L production)",
                                              "primary", periods=("run3",), gn2flip=False),
    "Zll_VBS": PhysicsSource("zll", "Sherpa", "VBS background", "background"),
    "Zll_W_jets_Sherpa": PhysicsSource("zll", "Sherpa", "W+jets background", "background"),
    "Zll_ttbar": PhysicsSource("zll", "Powheg+Pythia8", "ttbar background", "background"),
    "Zll_single_top": PhysicsSource("zll", "Powheg+Pythia8", "single-top background", "background"),
    "Zll_WZ": PhysicsSource("zll", "Sherpa", "WZ background", "background"),
    "Zll_ZZ": PhysicsSource("zll", "Sherpa", "ZZ background", "background"),
    # Negligible in the Z+jets selection: declared in FastFrames but not merged.
    "Zll_WW": PhysicsSource("zll", "Sherpa", "WW background", "background", periods=()),
    # tt dilepton b probes (Run 3 only)
    "Dilepton_data": PhysicsSource("dilepton", "", "collision data", "data", periods=("run3",)),
    "Dilepton_ttbar_nonallhad": PhysicsSource("dilepton", "Pythia8", "Powheg+Pythia8 non-all-hadronic ttbar (nominal)",
                                              "primary", periods=("run3",)),
    "Dilepton_ttbar_nonallhad_Herwig": PhysicsSource("dilepton", "Herwig", "Powheg+Herwig7 non-all-hadronic ttbar",
                                                     "primary", periods=("run3",)),
    "Dilepton_single_top": PhysicsSource("dilepton", "Powheg+Pythia8", "single-top background", "background",
                                         periods=("run3",)),
    "Dilepton_Z_jets_Sherpa": PhysicsSource("dilepton", "Sherpa", "Z+jets background", "background",
                                            periods=("run3",)),
    "Dilepton_diboson": PhysicsSource("dilepton", "Sherpa", "diboson background", "background", periods=("run3",)),
    # W+c (soft muon in the probe jet; Run 3 only)
    "Wc_data": PhysicsSource("wc", "", "collision data", "data", periods=("run3",)),
    "Wc_W_jets_Sherpa": PhysicsSource("wc", "Sherpa", "Sherpa W+jets", "primary", periods=("run3",)),
    # Sherpa W+jets with the PCBT efficiencies of another generator (make-inputs, projections.wc.generator_factors).
    "Wc_W_jets_Sherpa_toPythia8": PhysicsSource("wc", "Sherpa", "Sherpa W+jets with Pythia8 PCBT efficiencies",
                                                "primary", periods=("run3",)),
    "Wc_W_jets_Sherpa_toHerwig7": PhysicsSource("wc", "Sherpa", "Sherpa W+jets with Herwig7 PCBT efficiencies",
                                                "primary", periods=("run3",)),
    "Wc_W_jets_MadGraph": PhysicsSource("wc", "MadGraph", "MadGraph+Pythia8 FxFx W+jets (mc23a, mc23d)", "primary",
                                        periods=("run3",)),
    "Wc_W_jets_PowhegPythia": PhysicsSource("wc", "Powheg+Pythia8",
                                            "Powheg+Pythia8 (AZNLO) W+jets, for tagging efficiencies", "primary",
                                            periods=("run3",)),
    "Wc_ttbar_nonallhad": PhysicsSource("wc", "Pythia8", "Powheg+Pythia8 non-all-hadronic ttbar", "primary",
                                        periods=("run3",)),
    "Wc_ttbar_nonallhad_Herwig": PhysicsSource("wc", "Herwig", "Powheg+Herwig7 non-all-hadronic ttbar", "primary",
                                               periods=("run3",)),
    "Wc_ttbar_nonallhad_Sherpa": PhysicsSource("wc", "Sherpa", "Sherpa non-all-hadronic ttbar", "primary",
                                               periods=("run3",)),
    "Wc_single_top": PhysicsSource("wc", "Powheg+Pythia8", "single-top background", "background", periods=("run3",)),
    "Wc_Z_jets_Sherpa": PhysicsSource("wc", "Sherpa", "Z+jets background", "background", periods=("run3",)),
    "Wc_diboson": PhysicsSource("wc", "Sherpa", "diboson background", "background", periods=("run3",)),
}

# The shared backgrounds of the single-lepton ttbar populations, in the order used by the fit settings.
TTBAR_FIT_BACKGROUND_STEMS = tuple(stem for stem, source in SOURCE_REGISTRY.items()
                                   if source.topology == "ttbar" and source.role == "background")

_MAPPED_PRIMARY_PATTERNS = {
    "ttbar": re.compile(r"^ttbar_nonallhad_[A-Za-z][A-Za-z0-9]*Shape_[A-Za-z][A-Za-z0-9]*Yield$"),
    "zll": re.compile(r"^Zll_Z_jets_[A-Za-z][A-Za-z0-9]*Shape_[A-Za-z][A-Za-z0-9]*Yield$"),
}


def is_mapped_primary_stem(stem: str, topology: str) -> bool:
    """Whether a derived source has a valid topology-specific mapped name."""
    pattern = _MAPPED_PRIMARY_PATTERNS.get(topology)
    return pattern is not None and pattern.fullmatch(str(stem)) is not None


def split_name(name: str) -> tuple[str, str]:
    """(stem, run period) of a FastFrames sample or file `<stem>_<year | run period>[.root]`."""
    stem, _, suffix = str(name).removesuffix(".root").rpartition("_")
    if suffix in RUN_PERIODS:
        return stem, suffix
    for period, years in RUN_PERIODS.items():
        if suffix in years:
            return stem, period
    raise ValueError(f"{name}: expected <stem>_<year> or <stem>_<run2|run3>")


def run_period(name: str) -> str:
    """run2 or run3 of a FastFrames sample, merged file or fit input."""
    return split_name(name)[1]


def merged_name(stem: str, period: str) -> str:
    """The merged Postprocess file of one stem (or mapped product) and run period."""
    if period not in RUN_PERIODS:
        raise ValueError(f"unknown run period {period!r}: run2 or run3")
    return f"{stem}_{period}.root"
