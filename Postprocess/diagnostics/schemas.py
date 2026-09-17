"""Immutable contracts for compact FastFrames diagnostic parents."""

from __future__ import annotations

from dataclasses import dataclass
from types import MappingProxyType
from typing import Mapping

from selection_catalogue import (
    ZLL_PHYSICAL_TAGGERS,
    ZLL_PHYSICAL_RANK_AXES,
)


SCHEMA_VERSION = 1
W_RANK_AXIS = "max_W_HyPER_GN2_WP_rank"
STATUS_AXIS = "jet_bLep_HyPER_GN2_probability_status"
TRUTH_FLAVOUR_AXIS = "jet_bLep_HyPER_fit_flavour"


@dataclass(frozen=True)
class DiagnosticSchema:
    key: str
    region: str
    axes: tuple[str, ...]
    roles: Mapping[str, str]
    truth_capable: bool
    valid_samples: tuple[str, ...]
    display_label: str
    score_axis: str | None = None
    probability_status_axis: str | None = None
    truth_flavour_axis: str | None = None
    w_rank_axis: str | None = W_RANK_AXIS
    version: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        if len(self.axes) != len(set(self.axes)):
            raise ValueError(f"Duplicate axes in diagnostic schema {self.key}: {self.axes}")
        missing = set(self.roles.values()) - set(self.axes)
        if missing:
            raise ValueError(f"Unknown role axes in {self.key}: {sorted(missing)}")
        for name in (
            self.score_axis, self.probability_status_axis,
            self.truth_flavour_axis, self.w_rank_axis,
        ):
            if name is not None and name not in self.axes:
                raise ValueError(f"Schema {self.key} does not contain declared axis {name}")
        if self.truth_capable != (self.truth_flavour_axis is not None):
            raise ValueError(f"Inconsistent truth contract for {self.key}")

    @property
    def ndim(self) -> int:
        return len(self.axes)

    @property
    def parent_name(self) -> str:
        return "hist_nd_" + "_vs_".join(self.axes) + "_" + self.region

    def axis_index(self, name_or_role: str) -> int:
        axis = self.roles.get(name_or_role, name_or_role)
        try:
            return self.axes.index(axis)
        except ValueError as exc:
            raise KeyError(f"Schema {self.key} has no axis or role {name_or_role!r}") from exc

    def root_key(self, systematic: str = "NOSYS") -> str:
        return f"{systematic}/{self.region}/{self.parent_name}"


RAW_CORE = (
    "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt_compact",
    "jet_bLep_HyPER_GN2_quantile", "jet_bLep_HyPER_mLB_compact",
    W_RANK_AXIS,
    "jet_bLep_HyPER_GN2_pb", "jet_bLep_HyPER_GN2_pc",
    "jet_bLep_HyPER_GN2_plight", STATUS_AXIS,
)
SCORE_CORE = (
    "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt_compact",
    "jet_bLep_HyPER_GN2_quantile", "jet_bLep_HyPER_mLB_compact",
    W_RANK_AXIS,
)
COMMON_ROLES = MappingProxyType({
    "sv_mass": "jet_bLep_HyPER_SV_mass",
    "pt": "jet_bLep_HyPER_pt_compact",
    "pcbt": "jet_bLep_HyPER_GN2_quantile",
    "mlb": "jet_bLep_HyPER_mLB_compact",
    "w_rank": W_RANK_AXIS,
})


def _roles(**extra: str) -> Mapping[str, str]:
    return MappingProxyType({**COMMON_ROLES, **extra})


BLEP_GN2_RAW_RECO = DiagnosticSchema(
    "BLEP_GN2_RAW_RECO", "Electron_basic_final_HyPER_BGN2ProbabilitiesReco",
    RAW_CORE, _roles(pb=RAW_CORE[5], pc=RAW_CORE[6], plight=RAW_CORE[7], status=STATUS_AXIS),
    False, ("data", "nominal", "alternative", "background"),
    "bLep raw GN2 probabilities (reconstructed)", probability_status_axis=STATUS_AXIS,
)
BLEP_GN2_RAW_TRUTH = DiagnosticSchema(
    "BLEP_GN2_RAW_TRUTH", "Electron_basic_final_HyPER_BGN2ProbabilitiesTruth",
    RAW_CORE + (TRUTH_FLAVOUR_AXIS,),
    _roles(pb=RAW_CORE[5], pc=RAW_CORE[6], plight=RAW_CORE[7], status=STATUS_AXIS,
           truth_flavour=TRUTH_FLAVOUR_AXIS),
    True, ("nominal", "alternative"), "bLep raw GN2 probabilities (truth)",
    probability_status_axis=STATUS_AXIS, truth_flavour_axis=TRUTH_FLAVOUR_AXIS,
)

SCORE_VARIABLES = MappingProxyType({
    "pc": "jet_bLep_HyPER_GN2_pc",
    "cvsb": "jet_bLep_HyPER_GN2_cvsb",
    "log_c_over_b": "jet_bLep_HyPER_GN2_log_c_over_b",
    "c_vs_light": "jet_bLep_HyPER_GN2_c_vs_light",
})
DERIVED_SCORE_VARIABLES = MappingProxyType({
    key: value for key, value in SCORE_VARIABLES.items() if key != "pc"
})


def _score_schema(score: str, truth: bool) -> DiagnosticSchema:
    variable = SCORE_VARIABLES[score]
    region = (
        "Electron_basic_final_HyPER_BGN2ProbabilitiesTruth" if truth
        else "Electron_basic_final_HyPER_BGN2ProbabilitiesReco"
    )
    axes = SCORE_CORE + (variable, STATUS_AXIS) + ((TRUTH_FLAVOUR_AXIS,) if truth else ())
    return DiagnosticSchema(
        f"BLEP_GN2_SCORE_{'TRUTH' if truth else 'RECO'}:{score}", region, axes,
        _roles(score=variable, status=STATUS_AXIS,
               **({"truth_flavour": TRUTH_FLAVOUR_AXIS} if truth else {})),
        truth, ("nominal", "alternative") if truth else
        ("data", "nominal", "alternative", "background"),
        f"bLep {score} diagnostic ({'truth' if truth else 'reconstructed'})",
        score_axis=variable, probability_status_axis=STATUS_AXIS,
        truth_flavour_axis=TRUTH_FLAVOUR_AXIS if truth else None,
    )


BLEP_GN2_SCORE_RECO = MappingProxyType({key: _score_schema(key, False) for key in DERIVED_SCORE_VARIABLES})
BLEP_GN2_SCORE_TRUTH = MappingProxyType({key: _score_schema(key, True) for key in DERIVED_SCORE_VARIABLES})

BLEP_GN2_MONITOR_RECO = DiagnosticSchema(
    "BLEP_GN2_MONITOR_RECO", "Electron_basic_final_HyPER_BGN2ProbabilitiesReco",
    (
        W_RANK_AXIS, "jet_bLep_HyPER_GN2_pu", "jet_bLep_HyPER_GN2_ptau",
        "jet_bLep_HyPER_GN2_probability_sum", STATUS_AXIS,
    ),
    MappingProxyType({
        "w_rank": W_RANK_AXIS, "pu": "jet_bLep_HyPER_GN2_pu",
        "ptau": "jet_bLep_HyPER_GN2_ptau",
        "probability_sum": "jet_bLep_HyPER_GN2_probability_sum", "status": STATUS_AXIS,
    }),
    False, ("data", "nominal", "alternative", "background"),
    "bLep GN2 probability monitoring", probability_status_axis=STATUS_AXIS,
)

WPROBE_ORIGIN = DiagnosticSchema(
    "WPROBE_ORIGIN", "Muon_basic_final_HyPER_WOriginDiagnostics",
    (
        "jet_W1_HyPER_pt_origin", "jet_W2_HyPER_pt_origin",
        "jet_W1_HyPER_flavour_origin", "jet_W2_HyPER_flavour_origin",
        W_RANK_AXIS, "wprobe_primary_origin", "wprobe_ambiguity_reason",
    ),
    MappingProxyType({
        "leading_pt": "jet_W1_HyPER_pt_origin", "subleading_pt": "jet_W2_HyPER_pt_origin",
        "w1_flavour": "jet_W1_HyPER_flavour_origin", "w2_flavour": "jet_W2_HyPER_flavour_origin",
        "w_rank": W_RANK_AXIS, "primary_origin": "wprobe_primary_origin",
        "ambiguity_reason": "wprobe_ambiguity_reason",
    }),
    False, ("nominal", "alternative"), "W-pair flavour and exact-origin matrix",
)

PROBABILITY_STATUS_LABELS = MappingProxyType({
    0: "valid", 1: "invalid_bLep_index", 2: "missing_probability_entry",
    3: "nonfinite_probability", 4: "out_of_range_probability", 5: "zero_or_invalid_sum",
})
BLEP_TRUTH_FLAVOURS = MappingProxyType({0: "light", 1: "c", 2: "b"})
W_HADRON_CONE_FLAVOURS = MappingProxyType({4: "c", 5: "b"})
W_PRIMARY_ORIGINS = MappingProxyType({
    0: "both_W_daughters", 1: "one_W_daughter", 2: "leptonic_top_b_in_W",
    3: "hadronic_top_b_in_W", 4: "additional_b_in_W", 5: "additional_c_in_W",
    6: "radiation_or_unmatched", 7: "ambiguous",
})
W_AMBIGUITY_REASONS = MappingProxyType({
    0: "not_ambiguous", 1: "invalid_W1_index", 2: "invalid_W2_index",
    3: "unavailable_down_W_daughter", 4: "unavailable_up_W_daughter",
    5: "duplicated_W_daughter_index", 6: "unavailable_hadronic_top_b",
    7: "unavailable_leptonic_top_b", 8: "overlapping_truth_role_indices",
    9: "unavailable_truth_matching_input", 10: "data_not_applicable",
    11: "other_inconsistent_input",
})

SCORE_DEFINITIONS = MappingProxyType({
    "pc": {"display_name": r"$p_c$", "domain": (0.0, 1.0), "inputs": ("pc",)},
    "cvsb": {"display_name": r"$p_c/(p_b+p_c)$", "domain": (0.0, 1.0), "inputs": ("pb", "pc")},
    "log_c_over_b": {"display_name": r"$\log(p_c/p_b)$", "domain": (-12.0, 12.0), "inputs": ("pb", "pc")},
    "c_vs_light": {"display_name": r"$p_c/(p_c+p_{light})$", "domain": (0.0, 1.0), "inputs": ("pc", "plight")},
})
CANDIDATE_CUTS = MappingProxyType({
    "pc": (0.2, 0.4, 0.6, 0.8), "cvsb": (0.2, 0.4, 0.6, 0.8),
    "log_c_over_b": (-2.0, 0.0, 2.0), "c_vs_light": (0.2, 0.4, 0.6, 0.8),
})
OUTPUT_STEMS = MappingProxyType({key: f"blep_{key}" for key in SCORE_VARIABLES})

SAMPLE_ROLE_CAPABILITIES = MappingProxyType({
    "data": frozenset({"reconstructed"}),
    "nominal": frozenset({"reconstructed", "truth_flavour", "exact_origin"}),
    "alternative": frozenset({"reconstructed", "truth_flavour", "exact_origin"}),
    "background": frozenset({"reconstructed"}),
    "zll_nominal": frozenset({"zll_reconstructed", "zll_truth_flavour"}),
    "zll_alternative": frozenset({"zll_reconstructed", "zll_truth_flavour"}),
    "zll_data": frozenset({"zll_reconstructed"}),
    "zll_background": frozenset({"zll_reconstructed"}),
})

ZLL_PT_AXIS = "jet_Zll_probe_pt_interval"
ZLL_PCBT_AXIS = "jet_Zll_probe_GN2_pcbt_rank"
ZLL_STATUS_AXIS = "jet_Zll_probe_GN2_probability_status"
ZLL_TRUTH_FLAVOUR_AXIS = "jet_Zll_probe_fit_flavour"
ZLL_RAW_VARIABLES = MappingProxyType({
    key: f"jet_Zll_probe_GN2_{key}" for key in ("pb", "pc", "pu", "ptau")
})
ZLL_SCORE_VARIABLES = MappingProxyType({
    key: f"jet_Zll_probe_GN2_{key}"
    for key in ("pc", "c_vs_u", "c_vs_light", "log_c_over_light")
})
ZLL_RECO_ROLES = MappingProxyType({
    "sv_mass": "jet1_SV_mass", "pt": ZLL_PT_AXIS,
    "pcbt": ZLL_PCBT_AXIS, "status": ZLL_STATUS_AXIS,
})


def _zll_roles(**extra: str) -> Mapping[str, str]:
    return MappingProxyType({**ZLL_RECO_ROLES, **extra})


def _zll_raw_schema(truth: bool) -> DiagnosticSchema:
    region = f"Zll_basic_final_GN2Diagnostics{'Truth' if truth else 'Reco'}"
    axes = (
        "jet1_SV_mass", ZLL_PT_AXIS, ZLL_PCBT_AXIS,
        *(ZLL_RAW_VARIABLES[key] for key in ("pb", "pc", "pu", "ptau")),
        ZLL_STATUS_AXIS,
        *((ZLL_TRUTH_FLAVOUR_AXIS,) if truth else ()),
    )
    return DiagnosticSchema(
        f"ZLL_GN2_RAW_{'TRUTH' if truth else 'RECO'}", region, axes,
        _zll_roles(
            **ZLL_RAW_VARIABLES, status=ZLL_STATUS_AXIS,
            **({"truth_flavour": ZLL_TRUTH_FLAVOUR_AXIS} if truth else {}),
        ),
        truth,
        ("zll_nominal", "zll_alternative") if truth else
        ("zll_data", "zll_nominal", "zll_alternative", "zll_background"),
        f"Zll probe raw GN2 probabilities ({'truth' if truth else 'reconstructed'})",
        probability_status_axis=ZLL_STATUS_AXIS,
        truth_flavour_axis=ZLL_TRUTH_FLAVOUR_AXIS if truth else None,
        w_rank_axis=None,
    )


def _zll_score_schema(score: str, truth: bool) -> DiagnosticSchema:
    region = f"Zll_basic_final_GN2Diagnostics{'Truth' if truth else 'Reco'}"
    variable = ZLL_SCORE_VARIABLES[score]
    axes = (
        "jet1_SV_mass", ZLL_PT_AXIS, ZLL_PCBT_AXIS, variable,
        ZLL_STATUS_AXIS,
        *((ZLL_TRUTH_FLAVOUR_AXIS,) if truth else ()),
    )
    return DiagnosticSchema(
        f"ZLL_GN2_SCORE_{'TRUTH' if truth else 'RECO'}:{score}", region, axes,
        _zll_roles(
            score=variable, status=ZLL_STATUS_AXIS,
            **({"truth_flavour": ZLL_TRUTH_FLAVOUR_AXIS} if truth else {}),
        ),
        truth,
        ("zll_nominal", "zll_alternative") if truth else
        ("zll_data", "zll_nominal", "zll_alternative", "zll_background"),
        f"Zll probe {score} ({'truth' if truth else 'reconstructed'})",
        score_axis=variable, probability_status_axis=ZLL_STATUS_AXIS,
        truth_flavour_axis=ZLL_TRUTH_FLAVOUR_AXIS if truth else None,
        w_rank_axis=None,
    )


ZLL_GN2_RAW_RECO = _zll_raw_schema(False)
ZLL_GN2_RAW_TRUTH = _zll_raw_schema(True)
ZLL_GN2_MONITOR_RECO = DiagnosticSchema(
    "ZLL_GN2_MONITOR_RECO", "Zll_basic_final_GN2DiagnosticsReco",
    (
        ZLL_PT_AXIS, ZLL_PCBT_AXIS, "jet_Zll_probe_GN2_plight",
        "jet_Zll_probe_GN2_probability_sum", ZLL_STATUS_AXIS,
    ),
    MappingProxyType({
        "pt": ZLL_PT_AXIS, "pcbt": ZLL_PCBT_AXIS,
        "plight": "jet_Zll_probe_GN2_plight",
        "probability_sum": "jet_Zll_probe_GN2_probability_sum",
        "status": ZLL_STATUS_AXIS,
    }),
    False, ("zll_data", "zll_nominal", "zll_alternative", "zll_background"),
    "Zll probe GN2 probability monitoring",
    probability_status_axis=ZLL_STATUS_AXIS, w_rank_axis=None,
)
ZLL_GN2_SCORE_RECO = MappingProxyType({
    key: _zll_score_schema(key, False) for key in ZLL_SCORE_VARIABLES
})
ZLL_GN2_SCORE_TRUTH = MappingProxyType({
    key: _zll_score_schema(key, True) for key in ZLL_SCORE_VARIABLES
})

# ---------------------------------------------------------------------------
# Shared continuous-pT Zll parent
# ---------------------------------------------------------------------------
#
# The ordinary Zll diagnostic parents above are retained as compatibility
# schemas for already-produced files.  New production uses one parent for the
# selected probe jet and keeps both physical rank coordinates in that parent.
# A diagnostic selects ``pcbt`` through the explicit physical-tagger mapping;
# the c-vs-light and raw-b axes are always nominal-GN2v01 auxiliaries.
ZLL_SHARED_RECO_VARIABLES = (
    "jet1_SV_mass", "jet1_pt", "jet1_abs_eta",
    "jet_Zll_probe_GN2Flip_pcbt_rank",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_b_discriminant",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)
ZLL_SHARED_TRUTH_VARIABLES = ZLL_SHARED_RECO_VARIABLES + (
    "jet_Zll_probe_fit_flavour",
)
ZLL_SHARED_RANK_AXES = ZLL_PHYSICAL_RANK_AXES


def _zll_shared_schema(physical_tagger: str, truth: bool) -> DiagnosticSchema:
    try:
        rank_axis = ZLL_SHARED_RANK_AXES[physical_tagger]
    except KeyError as exc:
        raise ValueError(
            f"Unknown Zll physical tagger {physical_tagger!r}; "
            f"expected {ZLL_PHYSICAL_TAGGERS}"
        ) from exc
    region = "ZllCalibrationTaggerTruth" if truth else "ZllCalibrationTaggerReco"
    axes = ZLL_SHARED_TRUTH_VARIABLES if truth else ZLL_SHARED_RECO_VARIABLES
    roles = {
        "sv_mass": "jet1_SV_mass",
        "pt": "jet1_pt",
        "abs_eta": "jet1_abs_eta",
        "pcbt": rank_axis,
        "flip_pcbt": "jet_Zll_probe_GN2Flip_pcbt_rank",
        "nominal_pcbt": "jet_Zll_probe_GN2_pcbt_rank",
        "raw_b": "jet_Zll_probe_GN2_b_discriminant",
        "score": "jet_Zll_probe_GN2_c_vs_light",
        "status": "jet_Zll_probe_GN2_probability_status",
    }
    if truth:
        roles["truth_flavour"] = "jet_Zll_probe_fit_flavour"
    return DiagnosticSchema(
        f"ZLL_SHARED_{'TRUTH' if truth else 'RECO'}:{physical_tagger}",
        region, axes, MappingProxyType(roles), truth,
        ("zll_nominal", "zll_alternative") if truth else
        ("zll_data", "zll_nominal", "zll_alternative", "zll_background"),
        f"Zll {physical_tagger} physical probe ({'truth' if truth else 'reconstructed'})",
        score_axis="jet_Zll_probe_GN2_c_vs_light",
        probability_status_axis="jet_Zll_probe_GN2_probability_status",
        truth_flavour_axis="jet_Zll_probe_fit_flavour" if truth else None,
        w_rank_axis=None,
    )


ZLL_SHARED_RECO = MappingProxyType({
    tagger: _zll_shared_schema(tagger, False) for tagger in ZLL_PHYSICAL_TAGGERS
})
ZLL_SHARED_TRUTH = MappingProxyType({
    tagger: _zll_shared_schema(tagger, True) for tagger in ZLL_PHYSICAL_TAGGERS
})


def all_schemas() -> tuple[DiagnosticSchema, ...]:
    return (
        BLEP_GN2_RAW_RECO, BLEP_GN2_RAW_TRUTH, BLEP_GN2_MONITOR_RECO,
        *BLEP_GN2_SCORE_RECO.values(), *BLEP_GN2_SCORE_TRUTH.values(),
        WPROBE_ORIGIN,
        ZLL_GN2_RAW_RECO, ZLL_GN2_RAW_TRUTH, ZLL_GN2_MONITOR_RECO,
        *ZLL_GN2_SCORE_RECO.values(), *ZLL_GN2_SCORE_TRUTH.values(),
        *ZLL_SHARED_RECO.values(), *ZLL_SHARED_TRUTH.values(),
    )


def schemas_for_sample_role(role: str) -> tuple[DiagnosticSchema, ...]:
    """Return only diagnostic parents that the physical sample role can fill."""
    try:
        capabilities = SAMPLE_ROLE_CAPABILITIES[role]
    except KeyError as exc:
        raise ValueError(
            f"Unknown diagnostic sample role {role!r}; expected "
            + ", ".join(SAMPLE_ROLE_CAPABILITIES)
        ) from exc

    selected = []
    for schema in all_schemas():
        required = (
            "exact_origin" if schema is WPROBE_ORIGIN else
            "zll_truth_flavour" if schema.key.startswith("ZLL_") and schema.truth_capable else
            "zll_reconstructed" if schema.key.startswith("ZLL_") else
            "truth_flavour" if schema.truth_capable else
            "reconstructed"
        )
        if required in capabilities:
            if role not in schema.valid_samples:
                raise RuntimeError(
                    f"Schema {schema.key} capability {required!r} is inconsistent "
                    f"with valid sample roles {schema.valid_samples}"
                )
            selected.append(schema)
    return tuple(selected)
