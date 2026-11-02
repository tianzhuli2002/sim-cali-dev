#!/usr/bin/env python3
"""Test the missing total-preserving C+V source oracle for Zll.

This is a source-level counterfactual.  It first standardizes the CvsLight
child fractions (C), then standardizes the no-usable-SV fraction within each
child (V), leaving the valid-SV conditional mass shape unchanged.  It does not
create or recommend an exact-fit nuisance.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


CAMPAIGN = Path(__file__).resolve().parents[1]
TOOLS = CAMPAIGN / "tools"
RESULTS = CAMPAIGN / "continuation/zll/results"
sys.path.insert(0, str(TOOLS))

import analyze_zll_causal_oracles as oracle  # noqa: E402
import analyze_zll_joint_response_geometry as geometry  # noqa: E402


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty table: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def pull_rms(summary: dict) -> float:
    pulls = [
        values["delta"] / values["sigma"]
        for values in summary["shifts"].values()
    ]
    return math.sqrt(math.fsum(value * value for value in pulls) / len(pulls))


def main() -> None:
    output_paths = (
        RESULTS / "ZLL_C_PLUS_V_ORACLE.csv",
        RESULTS / "ZLL_C_PLUS_V_SFL_COORDINATES.csv",
        RESULTS / "ZLL_C_PLUS_V_GEOMETRY.csv",
        RESULTS / "ZLL_C_PLUS_V_PROVENANCE.json",
    )
    if any(path.exists() for path in output_paths):
        raise FileExistsError(f"Existing C+V result found; refusing overwrite: {output_paths}")

    prior_provenance_path = RESULTS / "ZLL_JOINT_RESPONSE_PROVENANCE.json"
    prior_provenance = json.loads(prior_provenance_path.read_text(encoding="utf-8"))
    expected_hashes = prior_provenance["input_root_sha256"]
    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        templates = oracle.load_templates(files)
        truth = oracle.load_direct_truth()
        configs = {generator: oracle.config_path(generator) for generator in oracle.GENERATORS}
        for config in configs.values():
            if not config.is_file():
                raise FileNotFoundError(f"Missing exact generated fit config: {config}")

        actual_hashes = {}
        for sample in (*oracle.PRIMARY.values(), *oracle.COMMON):
            root_path = oracle.INPUTS / f"{sample}_run3.root"
            actual_hash = sha256(root_path)
            actual_hashes[root_path.name] = actual_hash
            if expected_hashes.get(root_path.name) != actual_hash:
                raise RuntimeError(f"Staged input differs from the audited lineage: {root_path}")

        geometry_groups, _support_rows = geometry.response_groups(templates)
        _geometry_rows, _joint_rows, _components, _white, white_components, _keys = \
            geometry.geometry_vectors(geometry_groups)
        mode_rows = []
        for mode in ("C", "V", "S"):
            mg = white_components["MadGraph"][mode]
            pw = white_components["Powheg"][mode]
            norm_product = float(np.linalg.norm(mg) * np.linalg.norm(pw))
            cosine = float(np.dot(mg, pw) / norm_product) if norm_product > 0 else math.nan
            singular = np.linalg.svd(np.vstack([mg, pw]), full_matrices=False)[1]
            total = float(np.sum(singular * singular))
            one_fraction = float(singular[0] ** 2 / total) if total > 0 else math.nan
            mode_rows.append({
                "metric": f"covariance_whitened_{mode}_component",
                "scope": "sequential C/V/S source residual component across 60 truth-flavour × pT × exclusive-PCBT parents",
                "MG_Powheg_cosine": f"{cosine:.17g}",
                "one_mode_fraction_two_generator_matrix": f"{one_fraction:.17g}",
                "MadGraph_norm_squared": f"{np.dot(mg, mg):.17g}",
                "Powheg_norm_squared": f"{np.dot(pw, pw):.17g}",
                "interpretation_limit": "pooled Sumw2-whitened source geometry; sequential components can interfere; one-mode fraction is descriptive, not a fit test",
            })

        all_metrics = {}
        all_support = {}
        coordinate_rows = []
        candidate_rows = []
        for generator in oracle.GENERATORS:
            sample = oracle.PRIMARY[generator]
            source = {
                (region.key, flavour, low, high): tuple(
                    array.copy() for array in templates[(sample, region.key, flavour, low, high)]
                )
                for region in oracle.REGIONS for flavour in oracle.FLAVOURS
                for low, high in oracle.PT_BINS
            }
            sherpa = {
                (region.key, flavour, low, high): templates[(oracle.PRIMARY["Sherpa"], region.key, flavour, low, high)]
                for region in oracle.REGIONS for flavour in oracle.FLAVOURS
                for low, high in oracle.PT_BINS
            }
            transformed = {}
            support = defaultdict(float)
            for low, high in oracle.PT_BINS:
                pt = (low, high)
                c_only, _ = oracle.make_oracle(
                    generator, source, sherpa, pt, "Z1_child_migration"
                )
                for flavour in oracle.FLAVOURS:
                    for wp in ("100", "90", "85", "77", "70"):
                        siblings = [r for r in oracle.REGIONS
                                    if r.kind == "normal" and r.wp == wp]
                        before = math.fsum(
                            math.fsum(source[(r.key, flavour, low, high)][0]) for r in siblings
                        )
                        after = math.fsum(
                            math.fsum(c_only[(r.key, flavour, low, high)][0]) for r in siblings
                        )
                        if not math.isclose(before, after, rel_tol=2e-10, abs_tol=1e-8):
                            raise RuntimeError(
                                f"C migration changed normal parent yield for {generator}/{flavour}/"
                                f"{wp}/{pt}: {before} -> {after}"
                            )
                    hier3 = [r for r in oracle.REGIONS if r.kind == "hier3"]
                    before = math.fsum(
                        math.fsum(source[(r.key, flavour, low, high)][0]) for r in hier3
                    )
                    after = math.fsum(
                        math.fsum(c_only[(r.key, flavour, low, high)][0]) for r in hier3
                    )
                    if not math.isclose(before, after, rel_tol=2e-10, abs_tol=1e-8):
                        raise RuntimeError(
                            f"C migration changed HIER3 parent yield for {generator}/{flavour}/"
                            f"{pt}: {before} -> {after}"
                        )
                cv, one_support = geometry.make_v_oracle(
                    generator, c_only, sherpa, pt
                )
                transformed.update(cv)
                for name, value in one_support.items():
                    support[name] += value
            # Confirm the sequential transform preserves every fitted parent
            # total, while allowing the two child fractions within that parent
            # to migrate under C.
            for low, high in oracle.PT_BINS:
                for flavour in oracle.FLAVOURS:
                    for kind, wp in (("normal", wp) for wp in ("100", "90", "85", "77", "70")):
                        siblings = [r for r in oracle.REGIONS if r.kind == kind and r.wp == wp]
                        before = math.fsum(
                            math.fsum(source[(r.key, flavour, low, high)][0]) for r in siblings
                        )
                        after = math.fsum(
                            math.fsum(transformed[(r.key, flavour, low, high)][0]) for r in siblings
                        )
                        if not math.isclose(before, after, rel_tol=2e-10, abs_tol=1e-8):
                            raise RuntimeError(
                                f"C+V changed normal parent total for {generator}/{flavour}/{wp}/"
                                f"{low}-{high}: {before} -> {after}"
                            )
                    siblings = [r for r in oracle.REGIONS if r.kind == "hier3"]
                    before = math.fsum(
                        math.fsum(source[(r.key, flavour, low, high)][0]) for r in siblings
                    )
                    after = math.fsum(
                        math.fsum(transformed[(r.key, flavour, low, high)][0]) for r in siblings
                    )
                    if not math.isclose(before, after, rel_tol=2e-10, abs_tol=1e-8):
                        raise RuntimeError(
                            f"C+V changed HIER3 parent total for {generator}/{flavour}/"
                            f"{low}-{high}: {before} -> {after}"
                        )

            baseline_rows, baseline_summary = geometry.fit_source_metrics(
                generator, "baseline", source, templates, truth, configs[generator]
            )
            candidate_fit_rows, candidate_summary = geometry.fit_source_metrics(
                generator, "C+V", transformed, templates, truth, configs[generator]
            )
            all_metrics[generator] = {"baseline": baseline_summary, "C+V": candidate_summary}
            all_support[generator] = dict(support)
            raw_before = baseline_summary["raw_chi2_after_norm"]
            raw_after = candidate_summary["raw_chi2_after_norm"]
            leverage_before = baseline_summary["sf_leverage_chi2"]
            leverage_after = candidate_summary["sf_leverage_chi2"]
            rms_before, rms_after = pull_rms(baseline_summary), pull_rms(candidate_summary)
            for name in geometry.SF_NAMES:
                before = baseline_summary["shifts"][name]
                after = candidate_summary["shifts"][name]
                coordinate_rows.append({
                    "generator": generator,
                    "sfl_coordinate": name,
                    "baseline_delta_sf": f"{before['delta']:.17g}",
                    "candidate_delta_sf": f"{after['delta']:.17g}",
                    "baseline_sigma": f"{before['sigma']:.17g}",
                    "baseline_pull": f"{before['delta'] / before['sigma']:.17g}",
                    "candidate_pull_on_baseline_sigma": f"{after['delta'] / before['sigma']:.17g}",
                    "pull_removed": f"{(before['delta'] - after['delta']) / before['sigma']:.17g}",
                })
            candidate_rows.append({
                "topology": "Zll",
                "generator": generator,
                "physical_mode": "CvsLight migration + SV existence (C+V)",
                "conditioning": "truth flavour × probe pT × exclusive PCBT interval × CvsLight child; no-usable-SV state",
                "source_residual_chi2_reduction": f"{(raw_before - raw_after) / raw_before:.17g}" if raw_before else "",
                "SFl_driving_residual_chi2_reduction": f"{(leverage_before - leverage_after) / leverage_before:.17g}" if leverage_before else "",
                "SFl_pull_RMS_before": f"{rms_before:.17g}",
                "SFl_pull_RMS_after": f"{rms_after:.17g}",
                "affected_coordinates": ";".join(
                    f"{name}:{baseline_summary['shifts'][name]['delta'] / baseline_summary['shifts'][name]['sigma']:+.3f}->"
                    f"{candidate_summary['shifts'][name]['delta'] / baseline_summary['shifts'][name]['sigma']:+.3f}"
                    for name in geometry.SF_NAMES
                    if abs(baseline_summary["shifts"][name]["delta"] / baseline_summary["shifts"][name]["sigma"]) >= 2.0
                ),
                "candidate_support_groups": int(support["groups"]),
                "transformed_groups": int(support["transformed"]),
                "signed_or_invalid_groups": int(support["signed_or_invalid"]),
                "unsupported_groups": int(support["unsupported"]),
                "fit_status_covQual": "source_oracle_only_no_exact_fit",
                "data_control_handle": "CvsLight and SV-presence templates are observable; independent constraint and candidate-SFl Fisher correlation not yet assessed",
                "decision": "inconclusive_no_promotion_pending_exact_fit_and_control_test",
            })

        # Compare C+V correction vectors in the existing source-level SFl screen.
        movement = {}
        for generator in ("MadGraph", "Powheg"):
            b, a = all_metrics[generator]["baseline"], all_metrics[generator]["C+V"]
            movement[generator] = np.asarray([
                (b["shifts"][name]["delta"] - a["shifts"][name]["delta"])
                / b["shifts"][name]["sigma"]
                for name in geometry.SF_NAMES
            ])
        product = float(np.linalg.norm(movement["MadGraph"]) * np.linalg.norm(movement["Powheg"]))
        shift_cosine = float(np.dot(movement["MadGraph"], movement["Powheg"]) / product) if product > 0 else math.nan
        singular = np.linalg.svd(np.vstack([movement["MadGraph"], movement["Powheg"]]), full_matrices=False)[1]
        total = float(np.sum(singular * singular))
        shift_one = float(singular[0] ** 2 / total) if total > 0 else math.nan
        mode_rows.append({
            "metric": "source_SFl_influence_C_plus_V_correction",
            "scope": "baseline-minus-C+V linearized pull movements over 20 normal-WP SFl coordinates",
            "MG_Powheg_cosine": f"{shift_cosine:.17g}",
            "one_mode_fraction_two_generator_matrix": f"{shift_one:.17g}",
            "MadGraph_norm_squared": f"{np.dot(movement['MadGraph'], movement['MadGraph']):.17g}",
            "Powheg_norm_squared": f"{np.dot(movement['Powheg'], movement['Powheg']):.17g}",
            "interpretation_limit": "source-level diagonal-Sumw2 profile; not exact TREx Fisher or exact fit",
        })
        for row in candidate_rows:
            row["MG_Powheg_SFl_correction_cosine"] = f"{shift_cosine:.17g}"
            row["one_mode_fraction_two_generator_SFl_matrix"] = f"{shift_one:.17g}"

        write_csv(output_paths[0], candidate_rows)
        write_csv(output_paths[1], coordinate_rows)
        write_csv(output_paths[2], mode_rows)
        output_paths[3].write_text(json.dumps({
            "inputs": actual_hashes,
            "lineage_source": str(prior_provenance_path),
            "input_partitions_validated": True,
            "candidate_definition": "Z1 CvsLight child migration followed by V no-usable-SV fraction standardization within each child; valid-SV conditional mass left at generator source",
            "oracle_conservation": "C migration conserves parent yield; V preserves each post-C child total; Sumw2 is scaled by squared deterministic bin factors",
            "support": all_support,
            "fit_influence": "existing source-level diagonal-Sumw2 linear screen with Norm_Zll and other SFl coordinates profiled; not exact TREx fit",
            "exact_fit_performed": False,
            "independent_data_control_constraint_tested": False,
        }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    finally:
        for root_file in files.values():
            root_file.Close()


if __name__ == "__main__":
    main()
