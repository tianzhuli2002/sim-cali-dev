#!/usr/bin/env python3
"""Build the corrected Sherpa-SL + fixed PP-DL C2 model from a generated config."""

from __future__ import annotations

import argparse
import csv
from fnmatch import fnmatchcase
import hashlib
import json
from pathlib import Path


MERGED = "ttbar_nonallhad_SherpaSL_PPy8DL_run3"
SHERPA_SL = "ttbar_nonallhad_SherpaSL_run3"
FIXED_PPDL = "ttbar_dilep_PPy8_fixed_run3"


def sample_blocks(lines: list[str]):
    blocks = []
    for start, line in enumerate(lines):
        if not line.startswith("Sample: "):
            continue
        end = start + 1
        while end < len(lines):
            current = lines[end]
            if current and not current[0].isspace() and not current.startswith("#"):
                break
            end += 1
        blocks.append((start, end, lines[start:end]))
    return blocks


def fields(block: list[str]) -> dict[str, str]:
    result = {"Sample": block[0].split(":", 1)[1].strip()}
    for line in block[1:]:
        stripped = line.strip()
        if ":" in stripped:
            key, value = stripped.split(":", 1)
            result[key.strip()] = value.strip()
    return result


def replace_property(block: list[str], key: str, value: str) -> None:
    for index, line in enumerate(block):
        if line.strip().startswith(f"{key}:"):
            indent = line[: len(line) - len(line.lstrip())]
            block[index] = f"{indent}{key}: {value}"
            return
    raise ValueError(f"sample block is missing {key}: {block[0]}")


def object_blocks(lines: list[str]):
    for start, line in enumerate(lines):
        if not line or line[0].isspace() or line.startswith("#") or ": " not in line:
            continue
        end = start + 1
        while end < len(lines):
            current = lines[end]
            if current and not current[0].isspace() and not current.startswith("#"):
                break
            end += 1
        yield line.split(": ", 1)[0], line.split(": ", 1)[1], lines[start:end]


def matching_factors(lines: list[str], sample_names: set[str]) -> list[dict[str, str]]:
    matches = []
    for kind, name, block in object_blocks(lines):
        if kind not in {"NormFactor", "Systematic"}:
            continue
        for line in block[1:]:
            stripped = line.strip()
            if not stripped.startswith("Samples:"):
                continue
            for pattern in stripped.split(":", 1)[1].split(","):
                pattern = pattern.strip()
                for sample in sorted(sample_names):
                    if fnmatchcase(sample, pattern):
                        matches.append({"kind": kind, "name": name.strip(), "pattern": pattern, "sample": sample})
    return matches


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_config", type=Path)
    parser.add_argument("output_config", type=Path)
    parser.add_argument("--job-name", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--audit", type=Path, required=True)
    args = parser.parse_args()

    if not args.source_config.is_file():
        raise FileNotFoundError(args.source_config)
    if args.output_config.exists() or args.audit.exists():
        raise FileExistsError("Refusing to overwrite an existing split config or audit")

    original = args.source_config.read_text()
    lines = original.splitlines()
    blocks = sample_blocks(lines)
    matching = []
    for start, end, block in blocks:
        values = fields(block)
        files = [item.strip() for item in values.get("HistoFiles", "").split(",") if item.strip()]
        if MERGED in files:
            matching.append((start, end, block, values, files))
    if not matching:
        raise RuntimeError(f"No generated sample block references the required C2 source {MERGED}")

    fixed_names = {f"fixed_ppdl__{item[3]['Sample']}" for item in matching}
    if len(fixed_names) != len(matching) or any(name in original for name in fixed_names):
        raise RuntimeError("Fixed PP-DL sample names are duplicated or already present")
    factor_matches = matching_factors(lines, fixed_names)
    if factor_matches:
        raise RuntimeError(f"A fit factor or systematic would affect fixed PP-DL: {factor_matches[:10]}")

    output_lines = []
    audit_rows = []
    cursor = 0
    for start, end, block, values, files in matching:
        output_lines.extend(lines[cursor:start])
        calibrated = list(block)
        replace_property(calibrated, "HistoFiles", ", ".join(SHERPA_SL if item == MERGED else item for item in files))
        fixed = list(calibrated)
        fixed[0] = f"Sample: fixed_ppdl__{values['Sample']}"
        replace_property(fixed, "Type", "BACKGROUND")
        replace_property(fixed, "HistoFiles", FIXED_PPDL)
        if "Title" in fields(fixed):
            replace_property(fixed, "Title", f"PP-DL fixed | {fields(block).get('Title', values['Sample'])}")
        output_lines.extend(calibrated)
        output_lines.append("")
        output_lines.extend(fixed)
        output_lines.append("")
        audit_rows.append({
            "original_sample": values["Sample"],
            "type_before_split": values.get("Type", ""),
            "region": values.get("Regions", ""),
            "histogram": values.get("HistoNames", ""),
            "calibrated_source": SHERPA_SL,
            "fixed_background_sample": f"fixed_ppdl__{values['Sample']}",
            "fixed_source": FIXED_PPDL,
            "fixed_sample_factor_matches": 0,
        })
        cursor = end
    output_lines.extend(lines[cursor:])

    for index, line in enumerate(output_lines):
        stripped = line.lstrip()
        indent = line[: len(line) - len(stripped)]
        if stripped.startswith("Job:"):
            output_lines[index] = f"{indent}Job: {args.job_name}"
        elif stripped.startswith("OutputDir:"):
            output_lines[index] = f"{indent}OutputDir: {args.output_dir}"
        elif stripped.startswith("NumCPU:"):
            output_lines[index] = f"{indent}NumCPU: 1"

    result = "\n".join(output_lines) + "\n"
    if MERGED in result or SHERPA_SL not in result or FIXED_PPDL not in result:
        raise RuntimeError("The output does not have the exact split C2 source contract")
    if result.count(f"Job: {args.job_name}") != 1 or result.count(f"OutputDir: {args.output_dir}") != 1:
        raise RuntimeError("The fit output namespace was not updated uniquely")

    args.output_config.parent.mkdir(parents=True, exist_ok=True)
    args.audit.parent.mkdir(parents=True, exist_ok=True)
    args.output_config.write_text(result)
    with args.audit.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(audit_rows[0]))
        writer.writeheader()
        writer.writerows(audit_rows)
    metadata = {
        "source_config": str(args.source_config.resolve()),
        "source_sha256": hashlib.sha256(original.encode()).hexdigest(),
        "output_config": str(args.output_config.resolve()),
        "output_sha256": hashlib.sha256(result.encode()).hexdigest(),
        "job_name": args.job_name,
        "output_dir": args.output_dir,
        "merged_blocks_split": len(audit_rows),
        "calibrated_source": SHERPA_SL,
        "fixed_background_source": FIXED_PPDL,
        "fixed_background_factor_matches": factor_matches,
        "fit_evaluation_num_cpu": 1,
        "block_audit_csv": str(args.audit.resolve()),
    }
    args.audit.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Split {len(audit_rows)} nominal blocks into calibrated Sherpa-SL plus fixed PP-DL")
    print(f"Config: {args.output_config}")
    print(f"Audit: {args.audit}")


if __name__ == "__main__":
    main()
