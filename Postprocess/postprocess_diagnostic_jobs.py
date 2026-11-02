"""Optional diagnostic commands, excluded from production imports."""

from postprocess_jobs import JobSpec
from postprocess_diagnostics import (
    _alt_nom,
    _b_enhanced_diagnostics,
    _flavour_fractions,
    _flavour_yields,
    _per_flavour,
    _probe_diagnostics,
    _probe_score_plots,
    _score_study,
    _sv_mass,
)

DIAGNOSTIC_JOBS = {
    spec.name: spec
    for spec in (
        JobSpec(
            "flavour-fractions",
            "flavour_fractions",
            "Read all/; write diagnostics tables/plots; no ROOT modification; truth required.",
            frozenset({"ttbar", "zll"}),
            _flavour_fractions,
        ),
        JobSpec(
            "sv-mass",
            "sv_mass",
            "Read all/; write diagnostics plots; no ROOT modification; truth required.",
            frozenset({"ttbar", "zll"}),
            _sv_mass,
        ),
        JobSpec(
            "per-flavour-plots",
            "per_flavour",
            "Read all/; write per-flavour plots; no ROOT modification; truth required.",
            frozenset({"ttbar", "zll"}),
            _per_flavour,
        ),
        JobSpec(
            "alt-nom",
            "alt_nom_plots",
            "Read all/; write nominal/alternative plots; no ROOT modification; truth required.",
            frozenset({"ttbar", "zll"}),
            _alt_nom,
        ),
        JobSpec(
            "flavour-yields",
            "flavour_yields",
            "Read all/; write Zll flavour-yield plots; no ROOT modification; truth required.",
            frozenset({"zll"}),
            _flavour_yields,
        ),
        JobSpec(
            "b-enh-diagnostics",
            "b_enhanced_diagnostics",
            "Produce b-enhanced selection, flavour-composition, generator-modelling and continuous W anti-tag score diagnostics.",
            frozenset({"ttbar"}),
            _b_enhanced_diagnostics,
        ),
        JobSpec(
            "probe-diagnostics",
            "probe_diagnostics",
            "Project compact GN2 diagnostic parents and exact selection/score partitions.",
            frozenset({"ttbar", "zll"}),
            _probe_diagnostics,
        ),
        JobSpec(
            "probe-score-plots",
            "probe_diagnostics",
            "Render compact TREx-like probe score composition and threshold-selection plots.",
            frozenset({"ttbar", "zll"}),
            _probe_score_plots,
        ),
        JobSpec(
            "score-study",
            "probe_diagnostics",
            "Read compact parents once per sample and write charm/light score-study plots and tables; never modifies ROOT inputs.",
            frozenset({"ttbar", "zll"}),
            _score_study,
        ),
    )
}
