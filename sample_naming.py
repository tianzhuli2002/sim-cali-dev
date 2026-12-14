"""Canonical active sample names shared by FastFrames, Postprocess and Fit audits."""

from __future__ import annotations

from dataclasses import dataclass
import re


TTBAR_STEMS = (
    "data",
    "ttbar_nonallhad",
    "ttbar_nonallhad_Herwig",
    "ttbar_nonallhad_Sherpa",
    "ttbar_dilep_PPy8",
    "W_jets_Sherpa",
    "Z_jets_Sherpa",
    "single_top",
    "diboson",
)

# Shared-background composition of the maintained ttbar single-lepton fit.
TTBAR_FIT_BACKGROUND_STEMS = (
    "W_jets_Sherpa",
    "Z_jets_Sherpa",
    "single_top",
    "diboson",
)

ZLL_STEMS = (
    "Zll_data",
    "Zll_Z_jets_Sherpa",
    "Zll_Z_jets_MadGraph",
    "Zll_Z_jets_Powheg_Pythia",
    "Zll_VBS",
    "Zll_W_jets_Sherpa",
    "Zll_ttbar",
    "Zll_single_top",
    "Zll_WW",
    "Zll_WZ",
    "Zll_ZZ",
)

# This dedicated heavy-flavour sample is produced for validation, not merged
# into a nominal calibration process.
UNUSED_VALIDATION_STEMS = ("ttbar_cb_validation",)

DEPRECATED_ACTIVE_STEMS = (
    "ttbar_singlelep",
    "ttbar_dilep",
    "ttbar_singlelep_herwig",
    "ttbar_dilep_herwig",
    "ttbar_singlelep_Sherpa",
    "Wenu_",
    "Wmunu_",
    "Wtaunu_",
    "Zee_",
    "Zmumu_",
    "Ztautau_",
    "Z_nunu_",
    "single_top_1",
    "single_top_2",
    "single_top_3",
    "diboson_had",
    "diboson_lep",
    "Zll_Wjets_Sh",
    "Zll_stop",
)

MIGRATION_STEMS = {
    "ttbar": {
        "ttbar_singlelep": "ttbar_nonallhad",
        "ttbar_dilep": "ttbar_nonallhad",
        "ttbar_singlelep_herwig": "ttbar_nonallhad_Herwig",
        "ttbar_dilep_herwig": "ttbar_nonallhad_Herwig",
        "ttbar_singlelep_Sherpa": "ttbar_nonallhad_Sherpa",
        "Wenu_1_jets": "W_jets_Sherpa",
        "Wmunu_2_jets": "W_jets_Sherpa",
        "Wtaunu_jets": "W_jets_Sherpa",
        "Zee_1_jets": "Z_jets_Sherpa",
        "Zmumu_2_jets": "Z_jets_Sherpa",
        "Ztautau_3_jets": "Z_jets_Sherpa",
        "Z_nunu": "Z_jets_Sherpa",
        "single_top_1": "single_top",
        "single_top_2": "single_top",
        "single_top_3": "single_top",
    },
    "zll": {
        "data": "Zll_data",
        "Zee_1_jets": "Zll_Z_jets_Sherpa",
        "Zmumu_2_jets": "Zll_Z_jets_Sherpa",
        "Ztautau_3_jets": "Zll_Z_jets_Sherpa",
        "Z_nunu": "Zll_Z_jets_Sherpa",
        "Wenu_1_jets": "Zll_W_jets_Sherpa",
        "Wmunu_2_jets": "Zll_W_jets_Sherpa",
        "Wtaunu_jets": "Zll_W_jets_Sherpa",
        "ttbar_singlelep": "Zll_ttbar",
        "ttbar_dilep": "Zll_ttbar",
        "single_top_1": "Zll_single_top",
        "single_top_2": "Zll_single_top",
        "single_top_3": "Zll_single_top",
    },
}



# Derived Postprocess/Fit products, not FastFrames input samples.
# Shape and yield labels are intentionally extensible, but the topology
# prefix and the complete naming structure are mandatory.
TTBAR_DERIVED_PRIMARY_STEMS = ("ttbar_nonallhad_SherpaSL_PPy8DL",)


@dataclass(frozen=True)
class PhysicsSource:
    """One explicitly named generator source or composite fit input."""

    topology: str
    generator: str
    process_semantics: str
    fit_primary: bool = True
    components: tuple[str, ...] = ()


# Central source semantics shared by Fit/Postprocess validation.  The Sherpa-mix
# closure nominal is the materialized sum of its two components, fitted as one
# ordinary nominal: its Pythia8 DL part takes the same SFs and NFs as every
# other ttbar template, and its truth is the efficiency of the whole sum.  The
# components themselves are never fit samples.
SOURCE_REGISTRY = {
    "ttbar_nonallhad": PhysicsSource(
        "ttbar", "Pythia8", "inclusive non-allhad SL+DL process",
    ),
    "ttbar_nonallhad_Herwig": PhysicsSource(
        "ttbar", "Herwig", "inclusive non-allhad SL+DL process",
    ),
    "ttbar_nonallhad_Sherpa": PhysicsSource(
        "ttbar", "Sherpa", "single-lepton process (700809/700810)",
    ),
    "ttbar_nonallhad_SherpaSL_PPy8DL": PhysicsSource(
        "ttbar",
        "Sherpa SL + Pythia8 DL",
        "Sherpa SL + Pythia8 DL non-allhad closure nominal (materialized sum of the components)",
        components=("ttbar_nonallhad_Sherpa", "ttbar_dilep_PPy8"),
    ),
    "ttbar_dilep_PPy8": PhysicsSource(
        "ttbar", "Pythia8", "dilepton process (601230), component of the Sherpa mix", False,
    ),
    "Zll_Z_jets_Sherpa": PhysicsSource(
        "zll", "Sherpa", "Z+jets nominal generator process",
    ),
    "Zll_Z_jets_MadGraph": PhysicsSource(
        "zll", "MadGraph", "Z+jets alternative generator process",
    ),
    "Zll_Z_jets_Powheg_Pythia": PhysicsSource(
        "zll", "Powheg+Pythia8",
        "Z+jets alternative from 2LOSZ_L; GN2v01-only source with no GN2Flip substitution",
    ),
    "W_jets_Sherpa": PhysicsSource(
        "ttbar", "Sherpa", "shared ttbar-fit W+jets background", False,
    ),
    "Z_jets_Sherpa": PhysicsSource(
        "ttbar", "Sherpa", "shared ttbar-fit Z+jets background", False,
    ),
    "single_top": PhysicsSource(
        "ttbar", "Powheg+Pythia8", "shared ttbar-fit single-top background", False,
    ),
    "diboson": PhysicsSource(
        "ttbar", "Sherpa", "shared ttbar-fit diboson background", False,
    ),
    "Zll_VBS": PhysicsSource(
        "zll", "Sherpa", "Zll VBS background", False,
    ),
    "Zll_W_jets_Sherpa": PhysicsSource(
        "zll", "Sherpa", "Zll W+jets background", False,
    ),
    "Zll_ttbar": PhysicsSource(
        "zll", "Powheg+Pythia8", "Zll ttbar background", False,
    ),
    "Zll_single_top": PhysicsSource(
        "zll", "Powheg+Pythia8", "Zll single-top background", False,
    ),
    "Zll_WW": PhysicsSource(
        "zll", "Sherpa", "Zll WW background", False,
    ),
    "Zll_WZ": PhysicsSource(
        "zll", "Sherpa", "Zll WZ background", False,
    ),
    "Zll_ZZ": PhysicsSource(
        "zll", "Sherpa", "Zll ZZ background", False,
    ),
}


_MAPPED_PRIMARY_PATTERNS = {
    "ttbar": re.compile(
        r"^ttbar_nonallhad_[A-Za-z][A-Za-z0-9]*Shape_"
        r"[A-Za-z][A-Za-z0-9]*Yield$"
    ),
    "zll": re.compile(
        r"^Zll_Z_jets_[A-Za-z][A-Za-z0-9]*Shape_"
        r"[A-Za-z][A-Za-z0-9]*Yield$"
    ),
}


def is_mapped_primary_stem(stem: str, topology: str) -> bool:
    """Whether a derived source has a valid topology-specific mapped name."""
    pattern = _MAPPED_PRIMARY_PATTERNS.get(topology)
    return pattern is not None and pattern.fullmatch(str(stem)) is not None


def component_name(stem: str, year: int | str) -> str:
    if stem not in TTBAR_STEMS + ZLL_STEMS + UNUSED_VALIDATION_STEMS:
        raise ValueError(f"Unknown canonical sample stem: {stem!r}")
    return f"{stem}_{year}"


def merged_name(stem: str, run_period: str) -> str:
    if (
        stem not in TTBAR_STEMS + TTBAR_DERIVED_PRIMARY_STEMS + ZLL_STEMS
        and not is_mapped_primary_stem(stem, "ttbar")
        and not is_mapped_primary_stem(stem, "zll")
    ):
        raise ValueError(f"Unknown merged sample stem: {stem!r}")
    if run_period not in {"run2", "run3"}:
        raise ValueError(f"Unknown run period: {run_period!r}")
    return f"{stem}_{run_period}.root"
