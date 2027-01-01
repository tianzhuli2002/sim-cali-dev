"""Render the model and its parameters as one TRExFitter configuration.

The static Job and Fit settings are listed here; `[trex]` in the settings may override the few presentation and
execution keys in `settings.TREX_KEYS`. Everything else follows from the physics settings.
"""

from __future__ import annotations

from .efficiency import Efficiencies, check_inputs, drop_empty_tau_parts, sf_name
from .fit_paths import resolve_trex_output_dir
from .model import Model, build_model
from .parameters import build_parameters
from .settings import TAGGED, Settings


def floating_sfs(settings: Settings) -> list[str]:
    """The fitted SF parameters, which TREx reports as POIs (a tied or fixed light 65-0 is not one of them)."""
    return [sf_name(f, k, pt) for k in TAGGED for pt in settings.pt_bins for f in ("b", "l", "c")
            if settings.scale_factors[f].mode in ("float", "gaussian")
            and not (f == "l" and k == "65" and settings.light_65 is not None)]


def is_free_normfactor(block: dict) -> bool:
    """A NormFactor block that the fit floats: neither constant nor defined by an expression."""
    return not {"Expression", "Formula"} & block.keys() and str(block.get("Constant", "")).lower() not in ("true", "1")


def job_block(settings: Settings, parameters=()) -> dict:
    # TREx needs a POI. A fit with every SF fixed (e.g. to the CDI) names its first free NormFactor instead; the POI
    # choice does not change the likelihood or its minimum.
    pois = ",".join(floating_sfs(settings)) or next(
        (block["NormFactor"] for block in parameters if is_free_normfactor(block)), "")
    block = {
        "Job": settings.fit_tag,
        "CmeLabel": "13 TeV" if settings.is_run2 else "13.6 TeV",
        "LumiLabel": "140 fb^{-1}" if settings.is_run2 else "166 fb^{-1}",
        "POI": pois, "ReadFrom": "HIST", "HistoPath": settings.split_dir, "DebugLevel": 1,
        "SystControlPlots": True, "UseGammaPulls": True, "Label": f"{settings.tagger} 90% OP",
        "MCstatThreshold": settings.mcstat_threshold, "SystErrorBars": True, "RatioYmax": 1.2, "RatioYmin": 0.8,
        "HistoChecks": "NOCRASH", "SuppressNegativeBinWarnings": settings.topology == "zll",
        "SystCategoryTables": True, "RankingMaxNP": 20, "RankingPOIName": pois, "DoTables": True,
        "CorrelationThreshold": 0.1 if settings.topology == "ttbar" else 0.2, "PlotOptions": "CHI2",
        "OutputDir": settings.fit_dir, "SystPruningNorm": 0.005, "SystPruningShape": 0.005, "LegendNColumns": 1,
        "WorkspaceCreationType": "FORFIT", "SplitHistoFiles": True,
    }
    if settings.topology == "ttbar":
        block["UseFolderStructure"] = False
    block["MCstatConstraint"] = "GAUSSIAN"
    block.update({k: v for k, v in settings.trex.items() if k != "NumCPU"})
    return block


def fit_block(settings: Settings) -> dict:
    return {"Fit": "SIMCALIB", "FitType": "SPLUSB", "FitRegion": "CRSR",
            "NumCPU": settings.trex.get("NumCPU", 16)}


def region_blocks(settings: Settings, model: Model) -> list[dict]:
    blocks = []
    for region in model.regions:
        block = {"Region": region.name, "Type": "SIGNAL", "Label": region.label, "VariableTitle": region.variable}
        if region.log_scale:
            block["LogScale"] = True
        block["Binning"] = ",".join(map(str, region.binning))
        block["DataType"] = "DATA"
        blocks.append(block)
    return blocks


def sample_blocks(model: Model) -> list[dict]:
    blocks = []
    for sample in model.samples:
        block = {"Sample": sample.name,
                 "Type": "DATA" if sample.is_data else ("SIGNAL" if sample.signal else "BACKGROUND"),
                 "HistoFiles": ",".join(sample.files), "Title": sample.title,
                 "HistoNames": ",".join(sample.histograms)}
        if sample.colour is not None:
            block["FillColor"] = block["LineColor"] = sample.colour
        block["Regions"] = sample.region.name
        if sample.group:
            block["Group"] = sample.group
        blocks.append(block)
    return blocks


def render(blocks) -> str:
    lines = []
    for block in blocks:
        for index, (key, value) in enumerate(block.items()):
            if isinstance(value, bool):
                value = "TRUE" if value else "FALSE"
            lines.append(f"{key}: {value}" if index == 0 else f"  {key}: {value}")
        lines.append("")
    return "\n".join(lines)


def build_config(settings: Settings) -> tuple[str, dict]:
    """The TREx configuration text and a summary; reads the ROOT inputs."""
    model = build_model(settings)
    eff = Efficiencies(settings, model)
    try:
        checked = check_inputs(settings, model, eff.histograms)
        if settings.tau:        # the efficiencies keep every part; the fit has no empty tau sample
            model = drop_empty_tau_parts(model, eff.histograms)
        parameters = build_parameters(settings, model, eff)
    finally:
        eff.close()
    blocks = [job_block(settings, parameters), fit_block(settings), *region_blocks(settings, model),
              *sample_blocks(model), *parameters]
    summary = {"regions": len(model.regions), "samples": len(model.samples), "norm_factors": len(parameters),
               "histograms": checked, "output": str(resolve_trex_output_dir(settings))}
    return render(blocks), summary


def settings_blocks(settings, model):
    """The Job (name, HistoPath), Region and Sample blocks of the settings' fit as genconfig writes them, built in
    memory (rendered and parsed like the generated config): no generated config and no ROOT input are needed."""
    job = {"Job": getattr(settings, "fit_tag", "inputs"), "HistoPath": settings.split_dir}
    return parse_config(render([job, *region_blocks(settings, model), *sample_blocks(model)]))


def parse_config(text: str) -> list[dict]:
    """The blocks of a generated config, each a dict with `_kind` (Job, Fit, Region, Sample, NormFactor)."""
    blocks = []
    for raw in text.splitlines():
        line = raw.strip()
        key, separator, value = line.partition(":")
        if not line or line.startswith("#") or not separator:
            continue
        key, value = key.strip(), value.strip()
        if not raw.startswith(" "):
            blocks.append({"_kind": key, key: value})
        elif blocks:
            blocks[-1][key] = value
    return blocks
