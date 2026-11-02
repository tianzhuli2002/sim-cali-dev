#!/usr/bin/env python3
"""Set matched SFl65 starts and audit the generated MG/Powheg TREx configs."""

from __future__ import annotations

import csv
from pathlib import Path
import re
import sys


FIT_STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_18_10_causal")
CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
REPORT = CAMPAIGN / "ZLL_CONFIG_EQUIVALENCE.md"
ALT_SAMPLES = (
    "Zll_Z_jets_MadGraph_run3",
    "Zll_Z_jets_Powheg_Pythia_run3",
)
STARTS = (("0p75", "0.75"), ("1p0", "1"), ("1p5", "1.5"))
DIRECT_SF_RE = re.compile(r"SF[bc]_pcbt\d+_\d+_\d+")
SFL65_RE = re.compile(r"SFl_pcbt65_\d+_\d+")


def fit_id(generator: str, start_label: str) -> str:
    return f"zll_causal_sherpa_{generator}_cvslall_hier3_sf65_start_{start_label}"


def config_path(generator: str, start_label: str) -> Path:
    name = fit_id(generator, start_label)
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_{name}"
    return FIT_STORAGE / name / "trex" / "configs" / f"config_{job}.config"


def set_sfl65_start(path: Path, value: str) -> dict[str, str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    current_normfactor = ""
    found: dict[str, str] = {}
    for index, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("NormFactor:"):
            current_normfactor = stripped.split(":", 1)[1].strip()
        elif SFL65_RE.fullmatch(current_normfactor) and stripped.startswith("Nominal:"):
            if current_normfactor in found:
                raise RuntimeError(f"Duplicate SFl65 NormFactor {current_normfactor} in {path}")
            prefix = line[: len(line) - len(line.lstrip())]
            lines[index] = f"{prefix}Nominal: {value}"
            found[current_normfactor] = value
            current_normfactor = ""
    if len(found) != 4:
        raise RuntimeError(f"Expected four SFl65 start values in {path}, found {found}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return found


def normalized_lines(path: Path) -> tuple[list[str], dict[str, str], int, int]:
    lines = path.read_text(encoding="utf-8").splitlines()
    output: list[str] = []
    direct_values: dict[str, str] = {}
    current_normfactor = ""
    region_count = sample_count = 0
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("NormFactor:"):
            current_normfactor = stripped.split(":", 1)[1].strip()
        elif stripped.startswith("Region:"):
            region_count += 1
        elif stripped.startswith("Sample:"):
            sample_count += 1

        if stripped.startswith("Job:"):
            line = "Job: <JOB>"
        elif stripped.startswith("OutputDir:"):
            line = "  OutputDir: <OUTPUT_ROOT>"
        for sample in ALT_SAMPLES:
            line = line.replace(sample, "<ALTERNATIVE_ZJETS>")
        if DIRECT_SF_RE.fullmatch(current_normfactor) and stripped.startswith("Nominal:"):
            direct_values[current_normfactor] = stripped.split(":", 1)[1].strip()
            prefix = line[: len(line) - len(line.lstrip())]
            line = f"{prefix}Nominal: <GENERATOR_DIRECT_TRUTH>"
            current_normfactor = ""
        output.append(line)
    return output, direct_values, region_count, sample_count


def settings_signature(path: Path) -> list[str]:
    output = []
    section = ""
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped
        if not stripped or stripped.startswith("["):
            output.append(line)
            continue
        key, separator, value = line.partition("=")
        if not separator:
            output.append(line)
            continue
        key = key.strip()
        if section == "[fit]" and key == "name":
            value = " <FIT_NAME>"
        elif section == "[paths]" and key == "output_root":
            value = " <OUTPUT_ROOT>"
        elif section == "[zll_samples]" and key == "alternative":
            value = " <ALTERNATIVE_ZJETS>"
        output.append(f"{key}={value.strip()}")
    return output


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    rows = []
    report_lines = [
        "# Zll generator config equivalence audit",
        "",
        "The six settings use one common template and campaign-local overlay of explicit Postprocess inputs. Each MadGraph/Powheg pair shares the same start, nominal Sherpa, six backgrounds, region model, direct-truth policy, normalisations, minimiser, MC-stat/pruning and systematics. Only fit name/output root and the alternative Z+jets sample differ in the INIs.",
        "",
        "The generated TREx configs were compared line-by-line after normalising `Job`, `OutputDir`, the alternative sample token, and generator-derived fixed `SFb`/`SFc` `Nominal` values. Direct-truth values are expected to differ because each alternative is fixed to its own source truth and are independently checked by `audit_zll_direct_truth.py`.",
        "",
        "| Start | TREx lines | Regions | Sample blocks | Fixed direct-truth SFs | Derived SF values differing | Unexplained config lines | Result |",
        "|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    total_unexplained = 0
    for label, value in STARTS:
        mg_id = fit_id("madgraph", label)
        pw_id = fit_id("powheg", label)
        mg_config = config_path("madgraph", label)
        pw_config = config_path("powheg", label)
        for path in (mg_config, pw_config):
            if not path.is_file():
                raise FileNotFoundError(path)
        mg_start = set_sfl65_start(mg_config, value)
        pw_start = set_sfl65_start(pw_config, value)
        expected_start = {name: value for name in mg_start}
        if mg_start != expected_start or pw_start != expected_start:
            raise RuntimeError(f"Mismatched requested SFl65 starts for {label}: {mg_start}, {pw_start}")

        mg_lines, mg_truth, mg_regions, mg_samples = normalized_lines(mg_config)
        pw_lines, pw_truth, pw_regions, pw_samples = normalized_lines(pw_config)
        if settings_signature(CAMPAIGN / "settings" / f"{mg_id}.ini") != settings_signature(
            CAMPAIGN / "settings" / f"{pw_id}.ini"
        ):
            raise RuntimeError(f"INI physics settings differ after normalization at start {label}")
        if len(mg_lines) != len(pw_lines):
            raise RuntimeError(f"Generated config line counts differ for start {label}")
        differences = [
            (index + 1, left, right)
            for index, (left, right) in enumerate(zip(mg_lines, pw_lines, strict=True))
            if left != right
        ]
        total_unexplained += len(differences)
        if mg_regions != pw_regions or mg_samples != pw_samples:
            raise RuntimeError(
                f"Region/sample inventory differs for start {label}: "
                f"regions={mg_regions}/{pw_regions}, samples={mg_samples}/{pw_samples}"
            )
        if set(mg_truth) != set(pw_truth):
            raise RuntimeError(f"Direct-truth parameter inventories differ for start {label}")
        different_truth_values = sum(mg_truth[key] != pw_truth[key] for key in mg_truth)
        status = "PASS" if not differences else "FAIL"
        report_lines.append(
            f"| {value} | {len(mg_lines)} | {mg_regions} | {mg_samples} | {len(mg_truth)} | {different_truth_values} | {len(differences)} | {status} |"
        )
        rows.append({
            "start": value,
            "madgraph_fit_id": mg_id,
            "powheg_fit_id": pw_id,
            "madgraph_config": str(mg_config),
            "powheg_config": str(pw_config),
            "postprocess_root": str(CAMPAIGN / "inputs/postprocess_16_10_symmetric"),
            "regions_madgraph": mg_regions,
            "regions_powheg": pw_regions,
            "sample_blocks_madgraph": mg_samples,
            "sample_blocks_powheg": pw_samples,
            "normalized_config_lines": len(mg_lines),
            "direct_truth_sf_parameters": len(mg_truth),
            "generator_derived_sf_values_differing": different_truth_values,
            "unexplained_line_differences": len(differences),
            "status": status,
        })
        if differences:
            report_lines.extend(["", f"## Unexplained differences at start {value}", ""])
            report_lines.extend(
                f"- line {index}: MadGraph `{left}`; Powheg `{right}`"
                for index, left, right in differences
            )
            report_lines.append("")

    csv_path = RESULTS / "ZLL_GENERATOR_SYMMETRY_AUDIT.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    REPORT.write_text("\n".join(report_lines) + "\n", encoding="utf-8")
    print(f"Wrote {csv_path}")
    print(f"Wrote {REPORT}")
    if total_unexplained:
        print(f"FAIL: {total_unexplained} unexplained config lines remain", file=sys.stderr)
        return 1
    print("PASS: all three same-start configs are line-equivalent after declared normalisation.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
