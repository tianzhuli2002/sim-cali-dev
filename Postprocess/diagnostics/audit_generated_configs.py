"""Inventory generated TREx configs and flag Zll parent-replacement issues.

This is intentionally a read-only text audit.  It complements the generic
config audit with the physical Zll interval checks needed to distinguish an
old generated config from a corrected one.
"""

from __future__ import annotations

import argparse
import configparser
import csv
import fnmatch
import json
import re
import sys
from collections import defaultdict
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
FIT_SRC = REPO / "Fit" / "src"
if str(FIT_SRC) not in sys.path:
    sys.path.insert(0, str(FIT_SRC))

ROOTS = (
    REPO / "Postprocess" / "diagnostics_output" / "fullstat_run3" / "fit_comparisons" / "zll",
    REPO / "Postprocess" / "diagnostics_output" / "fullstat_run3" / "fit_comparisons" / "ttbar",
    REPO / "Postprocess" / "diagnostics_output" / "fullstat_run3" / "fit_comparisons" / "combined",
)

FIELDS = (
    "candidate", "config_path", "settings_path", "fit_topology", "zll_enabled",
    "ttbar_enabled", "physical_zll_tagger", "pt_grid", "zll_nf_model",
    "cvslight_enabled", "cvslight_threshold", "cvslight_parents", "raw65_enabled",
    "raw65_threshold", "ordinary_failwp90", "score_100_90_children",
    "ordinary_pcbt65", "raw65_children", "sfl65_policy",
    "score_100_90_antisf", "normal_score_sf", "raw65_pcbt65_sf",
    "zll_nf_on_children", "parent_child_overlap", "generic_audit", "classification",
    "notes",
)


def _blocks(text: str):
    regions = []
    samples = []
    normfactors = []
    job = {}
    current = None
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or ":" not in line:
            continue
        key, value = (part.strip() for part in line.split(":", 1))
        if key == "Job":
            job["name"] = value
            current = job
        elif key == "Region":
            current = {"name": value, "kind": "Region"}
            regions.append(current)
        elif key == "Sample":
            current = {"name": value, "kind": "Sample"}
            samples.append(current)
        elif key == "NormFactor":
            current = {"name": value, "kind": "NormFactor"}
            normfactors.append(current)
        elif current is not None:
            current[key] = value
    return job, regions, samples, normfactors


def _settings_index():
    paths = list((REPO / "Fit").glob("*.ini"))
    paths.extend((REPO / "Fit" / "settings" / "fullstat_run3").glob("*.ini"))
    index = defaultdict(list)
    details = {}
    for path in sorted(set(paths)):
        parser = configparser.ConfigParser(interpolation=None)
        try:
            parser.read(path)
            name = parser.get("fit", "name", fallback="").strip()
        except (configparser.Error, OSError):
            continue
        if name:
            index[name].append(path)
            details[name] = parser
    return index, details


def _settings_for(config_path: Path, job_name: str, index):
    candidates = []
    for name, paths in index.items():
        if name in job_name or name in config_path.name or name in str(config_path.parent.parent):
            candidates.extend((len(name), path) for path in paths)
    if not candidates:
        return "", None
    _, path = max(candidates, key=lambda item: item[0])
    return str(path), path


def _float_token(token: str):
    if not token:
        return ""
    return token.removeprefix("t").replace("p", ".")


def _join(values):
    return ";".join(sorted(set(values)))


def _normfactor_map(normfactors):
    result = defaultdict(list)
    for block in normfactors:
        result[block["name"]].extend(
            token.strip() for token in block.get("Samples", "").split(",") if token.strip()
        )
    return result


def _contains_sample(norm_map, prefix: str, sample: str) -> bool:
    return any(
        fnmatch.fnmatch(sample, pattern)
        for name, samples in norm_map.items()
        if name.startswith(prefix)
        for pattern in samples
    )


def _bool_status(value: bool | None) -> str:
    if value is None:
        return "unknown"
    return "yes" if value else "no"


def _lightweight_audit(regions, samples, normfactors):
    """Check names and direct/prefix references without quadratic expansion.

    The maintained full config audit resolves every NormFactor wildcard against
    every Sample.  That is the right finalist check, but is unnecessarily
    expensive for an inventory containing many 40k-line combined configs.
    """
    region_names = [block["name"] for block in regions]
    sample_names = [block["name"] for block in samples]
    normfactor_names = [block["name"] for block in normfactors]
    if len(region_names) != len(set(region_names)):
        return "fail: duplicate Region names"
    if len(sample_names) != len(set(sample_names)):
        return "fail: duplicate Sample names"
    if len(normfactor_names) != len(set(normfactor_names)):
        return "fail: duplicate NormFactor names"
    sample_set = set(sample_names)
    for block in samples:
        for region in block.get("Regions", "").split(","):
            region = region.strip()
            if region and region not in set(region_names):
                return f"fail: missing Region {region}"
    prefixes = {ref.strip().split("*", 1)[0] for block in normfactors for ref in block.get("Samples", "").split(",") if "*" in ref}
    prefix_matches = {prefix: any(sample.startswith(prefix) for sample in sample_names) for prefix in prefixes}
    for block in normfactors:
        for ref in (part.strip() for part in block.get("Samples", "").split(",")):
            if not ref:
                continue
            exists = prefix_matches.get(ref.split("*", 1)[0], False) if "*" in ref else ref in sample_set
            if not exists:
                return f"fail: missing Sample {ref} for {block['name']}"
    return "pass"


def audit_config(config_path: Path, settings_index, settings_details):
    text = config_path.read_text(errors="replace")
    job, regions, samples, normfactors = _blocks(text)
    region_names = [block["name"] for block in regions]
    sample_names = [block["name"] for block in samples]
    histo_names = "\n".join(block.get("HistoNames", "") for block in samples)
    settings_path, settings_path_obj = _settings_for(config_path, job.get("name", ""), settings_index)
    settings = settings_details.get(
        next((name for name in settings_details if name in job.get("name", "")), "")
    )

    zll_regions = [name for name in region_names if name.startswith("Zll_")]
    zll_enabled = bool(zll_regions or any(name.startswith("Zll_") for name in sample_names))
    ttbar_enabled = any(name.startswith(("B_ENHANCED_", "CL_ENHANCED_")) for name in region_names)
    taggers = sorted(set(re.findall(r"Zll_basic_final_(GN2v01|GN2Flip)", histo_names)))
    if not taggers and settings is not None:
        taggers = [settings.get("zll", "tagger", fallback="").strip()] if settings.has_section("zll") else []
        taggers = [tagger for tagger in taggers if tagger]

    score_matches = re.findall(
        r"Zll_SCORE_(\d+_\d+)_C_(?:low|high|invalid)_t([0-9p]+)_",
        "\n".join(region_names),
    )
    score_parents = [match[0].replace("_", "-") for match in score_matches]
    score_thresholds = [_float_token(match[1]) for match in score_matches]
    raw_matches = re.findall(
        r"Zll_PASSPCBT65_RAWGN2_GN2(?:lt|ge|invalid)([0-9p]+)_",
        "\n".join(region_names),
    )
    pt_matches = re.findall(r"Zll_[^\s]+_(\d+)_(\d+)$", "\n".join(zll_regions), re.MULTILINE)
    pt_grid = _join(f"{low}-{high}" for low, high in pt_matches)

    ordinary_fail = any(re.fullmatch(r"Zll_FAILWP90_\d+_\d+", name) for name in region_names)
    score_100 = any(parent == "100-90" for parent in score_parents)
    ordinary_65 = any(re.fullmatch(r"Zll_PASSPCBT65_\d+_\d+", name) for name in region_names)
    raw_children = bool(raw_matches)
    sample_text = "\n".join(sample_names)
    norm_map = _normfactor_map(normfactors)

    score_100_samples = [
        name for name in sample_names
        if re.match(r"^Zll_(?:b|c|light)_jets_pass_pcbt100_.*_C_(?:low|high|invalid)_", name)
    ]
    score_100_antisf = (
        None if not score_100_samples else all(
            _contains_sample(norm_map, f"AntiSF{ {'b':'b','c':'c','light':'l'}[re.match(r'^Zll_(b|c|light)', sample).group(1)] }", sample)
            for sample in score_100_samples
        )
    )

    normal_samples = [
        name for name in sample_names
        if re.match(r"^Zll_(?:b|c|light)_jets_pass_pcbt(?:90|85|77|70)_.*_C_(?:low|high|invalid)_", name)
    ]
    normal_score_sf = None if not normal_samples else all(
        bool(re.search(r"_pass_pcbt(90|85|77|70)_", sample)) and any(
            sample in values for name, values in norm_map.items()
            if name.startswith("SF") and "_pcbt" in name
        )
        for sample in normal_samples
    )
    raw_samples = [
        name for name in sample_names
        if re.match(r"^Zll_(?:b|c|light)_jets_pass_pcbt65_GN2", name)
    ]
    raw65_sf = None if not raw_samples else all(
        _contains_sample(norm_map, "SF", sample)
        for sample in raw_samples
    )
    zll_child_samples = score_100_samples + normal_samples + raw_samples
    zll_nf_children = None if not zll_child_samples else all(
        _contains_sample(norm_map, "Norm_Zll_", sample)
        for sample in zll_child_samples
    )

    sfl65 = [block for block in normfactors if re.match(r"^SFl_pcbt65(?:_|$)", block["name"])]
    if not sfl65:
        sfl65_policy = "absent"
    elif all(block.get("Constant", "").upper() == "TRUE" for block in sfl65):
        sfl65_policy = "fixed"
    elif any(block.get("Constant", "").upper() == "TRUE" for block in sfl65):
        sfl65_policy = "mixed"
    else:
        sfl65_policy = "free"

    overlap = (ordinary_fail and score_100) or (ordinary_65 and raw_children)
    notes = []
    if settings_path_obj is None:
        notes.append("settings path not recovered")
    if settings is not None and settings.has_section("normalisation.zll"):
        zll_nf_model = settings.get("normalisation.zll", "model", fallback="unknown")
    else:
        zll_nf_model = "factorised" if any(name.startswith(("Norm_Zll_rate", "Ratio_Zll")) for name in norm_map) else (
            "independent" if any(name.startswith("Norm_Zll_") for name in norm_map) else "unknown"
        )

    generic_audit = _lightweight_audit(regions, samples, normfactors)
    if generic_audit != "pass":
        notes.append("lightweight config audit failed")

    if overlap and score_100 and not score_100_antisf:
        classification = "both"
    elif overlap and score_100:
        classification = "100-90 parent/child overlap"
    elif score_100 and score_100_antisf is False:
        classification = "100-90 missing AntiSF"
    elif raw_children and not ordinary_65 and raw65_sf is True:
        classification = "raw65 structurally correct"
    elif overlap:
        classification = "parent/child overlap"
    elif generic_audit != "pass":
        classification = "unable to classify"
    else:
        classification = "unaffected"

    if settings is not None and settings.has_section("region_split.zll_c_vs_light"):
        cvslight_enabled = settings.getboolean("region_split.zll_c_vs_light", "enabled", fallback=False)
    else:
        cvslight_enabled = bool(score_matches)

    record = {
        "candidate": config_path.parent.parent.name + "/" + config_path.stem,
        "config_path": str(config_path),
        "settings_path": settings_path,
        "fit_topology": "combined" if ttbar_enabled and zll_enabled else "zll" if zll_enabled else "ttbar" if ttbar_enabled else "unknown",
        "zll_enabled": str(zll_enabled).lower(),
        "ttbar_enabled": str(ttbar_enabled).lower(),
        "physical_zll_tagger": ";".join(taggers),
        "pt_grid": pt_grid,
        "zll_nf_model": zll_nf_model,
        "cvslight_enabled": str(bool(cvslight_enabled)).lower(),
        "cvslight_threshold": _join(score_thresholds),
        "cvslight_parents": _join(score_parents),
        "raw65_enabled": str(raw_children).lower(),
        "raw65_threshold": _join(_float_token(token) for token in raw_matches),
        "ordinary_failwp90": _bool_status(ordinary_fail),
        "score_100_90_children": _bool_status(score_100),
        "ordinary_pcbt65": _bool_status(ordinary_65),
        "raw65_children": _bool_status(raw_children),
        "sfl65_policy": sfl65_policy,
        "score_100_90_antisf": _bool_status(score_100_antisf),
        "normal_score_sf": _bool_status(normal_score_sf),
        "raw65_pcbt65_sf": _bool_status(raw65_sf),
        "zll_nf_on_children": _bool_status(zll_nf_children),
        "parent_child_overlap": "yes" if overlap else "no",
        "generic_audit": generic_audit,
        "classification": classification,
        "notes": "; ".join(notes),
    }
    return record


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=REPO / "Postprocess" / "diagnostics_output" / "fullstat_run3" / "config_audit")
    parser.add_argument("--root", action="append", type=Path, dest="roots")
    args = parser.parse_args(argv)
    roots = tuple(args.roots) if args.roots else ROOTS
    configs = sorted(path for root in roots if root.exists() for path in root.rglob("*.config"))
    settings_index, settings_details = _settings_index()
    records = [audit_config(path, settings_index, settings_details) for path in configs]
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "existing_candidate_inventory.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(records)
    (args.output / "existing_candidate_inventory.json").write_text(json.dumps(records, indent=2, sort_keys=True) + "\n")
    print(f"scanned_configs={len(records)}")
    counts = defaultdict(int)
    for record in records:
        counts[record["classification"]] += 1
    for key in sorted(counts):
        print(f"{key}: {counts[key]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
