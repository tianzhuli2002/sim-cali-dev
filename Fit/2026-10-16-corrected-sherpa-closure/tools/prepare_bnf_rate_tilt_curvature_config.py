#!/usr/bin/env python3
"""Replace four independent b-parent factors with a total-preserving B1 or B2 basis."""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import numpy as np


FIT_DIR = Path(__file__).resolve().parents[2]
RESULTS = FIT_DIR / "2026-10-16-corrected-sherpa-closure" / "results"
PT_BINS = ("20_40", "40_60", "60_140", "140_400")
PT_CENTRES = np.array([math.sqrt(20 * 40), math.sqrt(40 * 60), math.sqrt(60 * 140), math.sqrt(140 * 400)])
SOURCE_CSV = RESULTS / "TTBAR_BLEP_STAGE_TRANSFER.csv"


def input_fractions(generator: str) -> tuple[np.ndarray, str]:
    comparison = {
        "corrected_sherpa": "Pythia_full_over_corrected_Sherpa_hybrid",
        "herwig": "Pythia_full_over_Herwig_full",
    }[generator]
    rows = list(csv.DictReader(SOURCE_CSV.open(newline="")))
    selected = [
        row for row in rows
        if row["comparison"] == comparison and row["assigned_candidate_flavour"] == "bottom"
    ]
    selected.sort(key=lambda row: float(row["pT_low"]))
    if len(selected) != len(PT_BINS):
        raise RuntimeError(f"Expected four exact bottom-candidate pT rows for {comparison}; found {len(selected)}")
    edges = [(float(row["pT_low"]), float(row["pT_high"])) for row in selected]
    expected_edges = [(20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0)]
    if edges != expected_edges:
        raise RuntimeError(f"Unexpected selected-b candidate pT grid in {SOURCE_CSV}: {edges}")
    nominal = np.array([float(row["denominator_sumw"]) for row in selected], dtype=float)
    if not np.all(np.isfinite(nominal)) or np.any(nominal <= 0):
        raise RuntimeError(f"Invalid exact nominal selected-b yields for {comparison}: {nominal}")
    fraction = nominal / float(nominal.sum())
    return fraction, comparison


def block_range(text: str, name: str) -> tuple[int, int, str]:
    marker = f"NormFactor: {name}\n"
    if text.count(marker) != 1:
        raise RuntimeError(f"Expected exactly one config block {name}; found {text.count(marker)}")
    start = text.index(marker)
    following = text.find("\nNormFactor:", start + len(marker))
    if following < 0:
        raise RuntimeError(f"Could not find the next NormFactor after {name}")
    end = following + 1
    return start, end, text[start:end]


def samples_from_block(block: str, name: str) -> list[str]:
    lines = [line for line in block.splitlines() if line.startswith("  Samples:")]
    if len(lines) != 1:
        raise RuntimeError(f"Expected one Samples field in {name}; found {len(lines)}")
    samples = [sample.strip() for sample in lines[0].split(":", 1)[1].split(",") if sample.strip()]
    if not samples or len(samples) != len(set(samples)):
        raise RuntimeError(f"Empty or duplicate sample attachment in {name}")
    return samples


def coordinates(fraction: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    log_pt = np.log(PT_CENTRES)
    x = log_pt - float(fraction @ log_pt)
    x /= math.sqrt(float(fraction @ (x * x)))
    q = x * x
    q -= float(fraction @ q)
    q -= x * float(fraction @ (x * q))
    q /= math.sqrt(float(fraction @ (q * q)))
    if not math.isclose(float(fraction @ x), 0.0, abs_tol=1e-12):
        raise RuntimeError("BNF tilt coordinate is not centred under the nominal selected-b fractions")
    if not math.isclose(float(fraction @ q), 0.0, abs_tol=1e-12):
        raise RuntimeError("BNF curvature coordinate is not centred under the nominal selected-b fractions")
    if not math.isclose(float(fraction @ (x * q)), 0.0, abs_tol=1e-12):
        raise RuntimeError("BNF curvature coordinate is not orthogonal to the tilt under the nominal fractions")
    return x, q


def weight_at(fraction: np.ndarray, x: np.ndarray, q: np.ndarray,
              beta: float, gamma: float) -> np.ndarray:
    exponent = beta * x + gamma * q
    normalizer = float(fraction @ np.exp(exponent))
    return np.exp(exponent) / normalizer


def make_blocks(samples_by_bin: dict[str, list[str]], fraction: np.ndarray,
                x: np.ndarray, q: np.ndarray, *, model: str, initial_rate: float,
                initial_slope: float, initial_curvature: float) -> str:
    if model not in {"b1", "b2"}:
        raise ValueError(f"Unknown BNF basis: {model}")
    all_samples = [sample for pt in PT_BINS for sample in samples_by_bin[pt]]
    if len(all_samples) != len(set(all_samples)):
        raise RuntimeError("A b-parent sample is attached to more than one pT bin")
    lines = [
        "NormFactor: Norm_bLep_b_rate",
        f"  Expression: BNFRate: BNFRate[{initial_rate:.17g},0.3,2.0]",
        "  Samples: " + ", ".join(all_samples),
        "",
    ]
    for index, pt_bin in enumerate(PT_BINS):
        terms = [
            f"{fraction[j]:.17g}*exp(BNFslope*({x[j]:.17g})"
            + (f"+BNFcurv*({q[j]:.17g})" if model == "b2" else "")
            + ")"
            for j in range(len(PT_BINS))
        ]
        denominator = "+".join(terms)
        exponent = f"BNFslope*({x[index]:.17g})"
        if model == "b2":
            exponent += f"+BNFcurv*({q[index]:.17g})"
        expression = f"exp({exponent})/({denominator})"
        parameters = f"BNFslope[{initial_slope:.17g},-1.0,1.0]"
        if model == "b2":
            parameters += f",BNFcurv[{initial_curvature:.17g},-1.0,1.0]"
        lines.extend([
            f"NormFactor: Norm_bLep_b_weight_{pt_bin}",
            f"  Expression: {expression}: {parameters}",
            "  Samples: " + ", ".join(samples_by_bin[pt_bin]),
            "",
        ])
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path, help="Fresh config from config_tools.generate_config")
    parser.add_argument("--generator", required=True, choices=("corrected_sherpa", "herwig"))
    parser.add_argument("--model", choices=("b1", "b2"), default="b2")
    parser.add_argument("--output", required=True, type=Path, help="Separate customized TREx config output path")
    parser.add_argument("--output-dir", type=Path, help="Override TREx OutputDir for an isolated candidate run")
    parser.add_argument("--initial-rate", type=float, default=1.0)
    parser.add_argument("--initial-slope", type=float, default=0.0)
    parser.add_argument("--initial-curvature", type=float, default=0.0)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    if not args.config.is_file():
        raise FileNotFoundError(f"Generated TREx config does not exist: {args.config}")
    if args.output.exists():
        raise FileExistsError(f"Refusing to overwrite BNF model config: {args.output}")
    fraction, comparison = input_fractions(args.generator)
    if not (0.3 <= args.initial_rate <= 2.0):
        raise RuntimeError(f"BNFRate start is outside configured bounds: {args.initial_rate}")
    if not (-1.0 <= args.initial_slope <= 1.0 and -1.0 <= args.initial_curvature <= 1.0):
        raise RuntimeError(
            f"BNF shape starts are outside configured bounds: "
            f"slope={args.initial_slope}, curvature={args.initial_curvature}"
        )
    x, q = coordinates(fraction)
    text = args.config.read_text()
    samples_by_bin: dict[str, list[str]] = {}
    ranges = []
    for pt_bin in PT_BINS:
        name = f"Norm_bLep_b_{pt_bin}"
        start, end, block = block_range(text, name)
        ranges.append((start, end, name))
        samples = samples_from_block(block, name)
        for sample in samples:
            if not re.search(rf"(?:^|_){pt_bin}(?:_|$)", sample):
                raise RuntimeError(f"Sample {sample} in {name} does not carry the exact {pt_bin} pT bin")
        samples_by_bin[pt_bin] = samples
    # Remove from the end so the original generated config remains otherwise byte-identical.
    for start, end, _ in sorted(ranges, reverse=True):
        text = text[:start] + text[end:]
    insert_at = min(start for start, _, _ in ranges)
    replacement = make_blocks(
        samples_by_bin, fraction, x, q,
        model=args.model,
        initial_rate=args.initial_rate,
        initial_slope=args.initial_slope,
        initial_curvature=args.initial_curvature,
    )
    customized = text[:insert_at] + replacement + text[insert_at:]
    if args.output_dir:
        output_directive = re.compile(r"(?m)^  OutputDir:.*$")
        if len(output_directive.findall(customized)) != 1:
            raise RuntimeError("Expected exactly one TREx OutputDir in the generated config")
        customized = output_directive.sub(f"  OutputDir: {args.output_dir}", customized)
    for pt_bin in PT_BINS:
        if f"NormFactor: Norm_bLep_b_{pt_bin}\n" in customized:
            raise RuntimeError(f"Independent BNF factor remained after transform: {pt_bin}")
    if customized.count("NormFactor: Norm_bLep_b_rate\n") != 1:
        raise RuntimeError("The global BNF rate factor is not unique")
    for pt_bin in PT_BINS:
        if customized.count(f"NormFactor: Norm_bLep_b_weight_{pt_bin}\n") != 1:
            raise RuntimeError(f"Missing or repeated shape factor for {pt_bin}")
    closure_points = (
        ((0.0, 0.0), (0.047808091164755595, 0.020427114546137784), (0.5, -0.5), (-0.5, 0.5))
        if args.model == "b2"
        else ((0.0, 0.0), (0.047808091164755595, 0.0), (0.5, 0.0), (-0.5, 0.0))
    )
    for beta, gamma in closure_points:
        weights = weight_at(fraction, x, q, beta, gamma)
        if not math.isclose(float(fraction @ weights), 1.0, rel_tol=0.0, abs_tol=2e-14):
            raise RuntimeError(f"BNF shape does not preserve the parent total: beta={beta}, gamma={gamma}")
    if args.dry_run:
        print(f"generator={args.generator} comparison={comparison}")
        print(f"nominal selected-b fractions={fraction.tolist()}")
        print(f"centred tilt x={x.tolist()}")
        print(f"orthogonal curvature q={q.tolist()}")
        print(f"generated sample groups={ {pt: len(samples_by_bin[pt]) for pt in PT_BINS} }")
        print(f"{args.model.upper()} total-preserving closure: PASS at four shape points")
        print(f"customized config would be written to {args.output}")
        return
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(customized)
    description = "rate, tilt and curvature" if args.model == "b2" else "rate and tilt"
    print(f"Wrote {args.output}; {comparison}; total-preserving BNF {args.model.upper()} {description}")


if __name__ == "__main__":
    main()
