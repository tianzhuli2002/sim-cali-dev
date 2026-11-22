"""Resolve explicit calibrated/fixed source roles before rendering the model."""

from dataclasses import replace
from fnmatch import fnmatchcase
from .fit_model import resolved_source_stem


def apply_source_roles(settings, model):
    owners = getattr(settings, "sample_owners", {})
    if "ttbar_calibrated" not in owners:
        return model
    merged = resolved_source_stem(
        settings.fit_model.ttbar_sl.nominal_source, settings.isRun2
    )
    calibrated = resolved_source_stem(owners["ttbar_calibrated"], settings.isRun2)
    fixed = resolved_source_stem(owners["ttbar_fixed"], settings.isRun2)
    samples = []
    fixed_names = []
    for sample in model.samples:
        files = [s.strip() for s in sample["HistoFiles"].split(",")]
        if merged not in files or sample["Type"] == "DATA":
            samples.append(sample)
            continue
        samples.append(
            {
                **sample,
                "HistoFiles": ", ".join(
                    calibrated if s == merged else s for s in files
                ),
            }
        )
        name = "fixed_ppdl__" + sample["Sample"]
        fixed_names.append(name)
        samples.append(
            {
                **sample,
                "Sample": name,
                "Type": "BACKGROUND",
                "HistoFiles": fixed,
                "Title": "PP-DL fixed | " + sample.get("Title", sample["Sample"]),
            }
        )
    if not fixed_names:
        raise ValueError(
            "Explicit ttbar calibrated/fixed roles have no nominal model samples"
        )
    for factor in model.norm_factors:
        for pattern in factor.get("Samples", "").split(","):
            matches = [n for n in fixed_names if fnmatchcase(n, pattern.strip())]
            if matches:
                raise ValueError(
                    f"{factor['NormFactor']} would affect fixed ttbar source: {matches[:3]}"
                )
    return replace(model, samples=samples)
