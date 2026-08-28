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
    zll_only = args.calibration_profile == "zll"
    template = {
        "Job": "SIM_CAL_GN2v01{WP}",
        "CmeLabel": "13.6 TeV" if zll_only else "13 TeV",
        "LumiLabel": "166 fb^{-1}" if zll_only else "140 fb^{-1}",
        "POI": "SF", "ReadFrom": "HIST", "HistoPath": "{input_dir}",
        "DebugLevel": 1, "SystControlPlots": True, "UseGammaPulls": True,
        "Label": "GN2v01 {WP}% OP", "MCstatThreshold": 0.02,
        "SystErrorBars": True, "RatioYmax": 1.2, "RatioYmin": 0.8,
        "HistoChecks": "NOCRASH", "SuppressNegativeBinWarnings": zll_only,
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
    if zll_only:
        template["MCstatConstraint"] = "GAUSSIAN"
    return template


def _fit_template(args) -> dict:
    template = {
        "Fit": "SIMCALIB", "FitType": "SPLUSB", "FitRegion": "CRSR",
        "NumCPU": 16,
    }
    # Preserve the maintained Zll template's active likelihood scan setting.
    if args.calibration_profile == "zll":
        template["doLHscan"] = "SF"
    return template


def build_model(args) -> ResolvedTrexModel:
    regions = region_renderer.build_regions(args)
    samples = sample_renderer.build_samples(args)
    # Truth-reference calculations use the exact HistoFiles emitted here.
    args.generated_sample_blocks = samples
    norm_factors = normfactor_renderer.build_norm_factors(args)
    return ResolvedTrexModel(
        job=line_filler.fill_job_block(_job_template(args), args),
        fit=line_filler.fill_fit_block(_fit_template(args), args),
        regions=regions,
        samples=samples,
        norm_factors=norm_factors,
    )
