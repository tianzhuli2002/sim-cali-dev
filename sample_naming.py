"""Canonical active sample names shared by FastFrames, Postprocess and Fit audits."""

import re


TTBAR_STEMS = (
    "data",
    "ttbar_nonallhad",
    "ttbar_nonallhad_Herwig",
    "ttbar_nonallhad_Sherpa",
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
        stem not in TTBAR_STEMS + ZLL_STEMS
        and not is_mapped_primary_stem(stem, "ttbar")
        and not is_mapped_primary_stem(stem, "zll")
    ):
        raise ValueError(f"Unknown merged sample stem: {stem!r}")
    if run_period not in {"run2", "run3"}:
        raise ValueError(f"Unknown run period: {run_period!r}")
    return f"{stem}_{run_period}.root"
