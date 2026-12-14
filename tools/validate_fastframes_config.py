#!/usr/bin/env python3
from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path

import yaml


class UniqueKeyLoader(yaml.SafeLoader):
    pass


def _construct_mapping(loader, node, deep=False):
    mapping = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if key in mapping:
            raise ValueError(f"duplicate YAML key {key!r} at line {key_node.start_mark.line + 1}")
        mapping[key] = loader.construct_object(value_node, deep=deep)
    return mapping


UniqueKeyLoader.add_constructor(
    yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _construct_mapping
)


EXPECTED_PT_AXIS = {"min": 20, "max": 500, "number_of_bins": 96}
PROFILE_VARIABLES = {
    "ttbar": {"jet_bLep_HyPER_pt", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt"},
    "zll": {"jet1_pt"},
}


def validate(path: Path, profile: str) -> dict:
    data = yaml.load(path.read_text(), Loader=UniqueKeyLoader)
    if not isinstance(data, dict):
        raise ValueError(f"{path}: top level is not a mapping")
    regions = data.get("regions")
    if not isinstance(regions, list) or not regions:
        raise ValueError(f"{path}: regions must be a non-empty list")
    region_names = [region.get("name") for region in regions if isinstance(region, dict)]
    duplicates = sorted(name for name, count in Counter(region_names).items() if count > 1)
    if duplicates:
        raise ValueError(f"{path}: duplicate region names: {duplicates}")

    expected_names = PROFILE_VARIABLES[profile]
    found = Counter()
    errors = []
    histogram_count = 0
    for region in regions:
        name = region.get("name", "<unnamed>")
        variables = region.get("variables", []) or []
        variable_names = [item.get("name") for item in variables if isinstance(item, dict)]
        duplicate_variables = sorted(
            variable for variable, count in Counter(variable_names).items() if count > 1
        )
        if duplicate_variables:
            errors.append(f"region {name}: duplicate variable names {duplicate_variables}")
        histogram_count += len(region.get("histograms", []) or [])
        histogram_count += len(region.get("histograms_2d", []) or [])
        histogram_count += len(region.get("histograms_3d", []) or [])
        histogram_count += len(region.get("histograms_nd", []) or [])
        for variable in variables:
            variable_name = variable.get("name") if isinstance(variable, dict) else None
            if variable_name not in expected_names:
                continue
            found[variable_name] += 1
            binning = variable.get("binning", {})
            actual = {key: binning.get(key) for key in EXPECTED_PT_AXIS}
            if actual != EXPECTED_PT_AXIS:
                errors.append(
                    f"region {name}, variable {variable_name}: expected pT axis "
                    f"{EXPECTED_PT_AXIS}, got {actual}"
                )
    missing = sorted(expected_names - set(found))
    if missing:
        errors.append(f"required pT parent variables not found: {missing}")
    if errors:
        raise ValueError(f"{path} validation failed:\n" + "\n".join(f"  {item}" for item in errors))

    general = data.get("general", {})
    samples = data.get("samples", []) or []
    report = {
        "profile": profile,
        "source": str(path.resolve()),
        "regions": len(regions),
        "samples": len(samples),
        "histogram_declarations": histogram_count,
        "pt_parent_axis": EXPECTED_PT_AXIS,
        "pt_parent_variable_occurrences": dict(found),
        "input_filelist_path": general.get("input_filelist_path"),
        "input_sumweights_path": general.get("input_sumweights_path"),
        "default_event_weights": general.get("default_event_weights"),
        "xsection_files": general.get("xsection_files"),
        "luminosity": general.get("luminosity"),
    }
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description="Validate an active FastFrames profile and its pT parent axes.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--profile", choices=sorted(PROFILE_VARIABLES), required=True)
    args = parser.parse_args()
    report = validate(Path(args.config), args.profile)
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
