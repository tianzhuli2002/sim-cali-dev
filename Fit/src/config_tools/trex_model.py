"""Build the complete resolved TREx model from physical Fit settings."""

from __future__ import annotations

from dataclasses import dataclass

from . import line_filler, normfactor_renderer, region_renderer, sample_renderer


@dataclass(frozen=True)
class ResolvedTrexModel:
    job: dict
    fit: dict
    regions: list[dict]
    samples: list[dict]
    norm_factors: list[dict]


def _job_template(args) -> dict:
    is_run2 = bool(getattr(args, "isRun2", False))
    tagger = str(getattr(args, "zll_parent_tagger", "GN2v01")).strip() or "GN2v01"
    template = {
        "Job": f"SIM_CAL_{tagger}{{WP}}",
        # The label follows the configured data-taking period, not the
        # topology.  All maintained settings are Run 3, so ttbar, Zll and
        # combined models must present the same 13.6 TeV/166 fb^{-1} context.
        "CmeLabel": "13 TeV" if is_run2 else "13.6 TeV",
        "LumiLabel": "140 fb^{-1}" if is_run2 else "166 fb^{-1}",
        "POI": "SF", "ReadFrom": "HIST", "HistoPath": "{input_dir}",
        "DebugLevel": 1, "SystControlPlots": True, "UseGammaPulls": True,
        "Label": f"{tagger} {{WP}}% OP", "MCstatThreshold": getattr(args, "mcstat_threshold", 0.02),
        "SystErrorBars": True, "RatioYmax": 1.2, "RatioYmin": 0.8,
        "HistoChecks": "NOCRASH", "SuppressNegativeBinWarnings": args.calibration_profile == "zll",
        "SystCategoryTables": True, "RankingMaxNP": 20,
        "RankingPOIName": "SF", "DoTables": True,
        "CorrelationThreshold": 0.1 if args.calibration_profile == "ttbar_sl" else 0.2,
        "PlotOptions": "CHI2", "OutputDir": "{fit_dir}",
        "SystPruningNorm": 0.005, "SystPruningShape": 0.005,
        "LegendNColumns": 1, "WorkspaceCreationType": "FORFIT",
        "SplitHistoFiles": True,
    }
    if args.calibration_profile == "ttbar_sl":
        template["UseFolderStructure"] = False
    # Keep the finite-MC treatment explicit and identical for standalone and
    # combined comparisons.  This avoids a topology-dependent TREx default.
    template["MCstatConstraint"] = "GAUSSIAN"
    return template


def _fit_template(args) -> dict:
    template = {
        "Fit": "SIMCALIB", "FitType": "SPLUSB", "FitRegion": "CRSR",
        "NumCPU": 16,
    }
    fixed = tuple(getattr(args, "fixed_gammas", ()))
    if fixed:
        template["FixNPs"] = ",".join(f"{g}:{v:.9g}" for g, v in fixed)
    # Preserve the maintained Zll template's active likelihood scan setting.
    if args.calibration_profile == "zll":
        template["doLHscan"] = "SF"
    return template


def build_model(args) -> ResolvedTrexModel:
    regions = region_renderer.build_regions(args)
    samples = sample_renderer.build_samples(args)
    norm_factors = normfactor_renderer.build_norm_factors(args, sample_blocks=samples)
    model = ResolvedTrexModel(
        job=line_filler.fill_job_block(_job_template(args), args),
        fit=line_filler.fill_fit_block(_fit_template(args), args),
        regions=regions,
        samples=samples,
        norm_factors=norm_factors,
    )
    from .source_model import apply_source_roles
    model = apply_source_roles(args, model)
    from .bottom_subinterval import apply as apply_bottom_subinterval
    model = apply_bottom_subinterval(args, model)
    _check_fixed_gammas(args, model)
    return model


def _check_fixed_gammas(args, model) -> None:
    """Every fixed gamma must name an existing bin of a rendered region."""
    nbins = {r["Region"]: len(str(r["Binning"]).split(",")) - 1 for r in model.regions if "Binning" in r}
    for g, _ in getattr(args, "fixed_gammas", ()):
        region, k = g[len("gamma_stat_"):].rsplit("_bin_", 1)
        if region not in nbins:
            raise ValueError(f"fixed gamma {g}: region {region!r} is not in the rendered model")
        if int(k) >= nbins[region]:
            raise ValueError(f"fixed gamma {g}: bin {k} outside {region} ({nbins[region]} bins)")
