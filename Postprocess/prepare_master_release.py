#!/usr/bin/env python3
"""Validate one staged master-input release and write its evidence files."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import uuid

BASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from mapped_templates import validate_mapped_file
from postprocess_context import load_context
from postprocess_jobs import RunOptions
from postprocess_validation import _check_outputs
from selection_catalogue import ZLL_PCBT_BY_LABEL
from template_mapping import MappedTemplate
from zll_shape_binning import require_shared_zll_binning


INPUT_ROOT = Path("/data/leet/FF/sim_cali_inputs")
DEFAULT_CONFIG = BASE_DIR / "configs" / "postprocess.yml"
TOPOLOGIES = ("ttbar", "zll")


def _expected_inventory(context) -> tuple[dict[str, tuple[str, ...]], dict]:
    merged = {
        topology: tuple(context.merge_output_names(topology))
        for topology in TOPOLOGIES
    }
    split = {
        topology: tuple(context.split_files(topology))
        for topology in TOPOLOGIES
    }
    mapping_outputs = {}
    mapping_sources = {}
    for name, settings in context.data.get("mappings", {}).items():
        topology = settings["topology"]
        contract = MappedTemplate(settings["yields"], settings["templates"])
        outputs = tuple(f"{contract.stem}_{period}.root" for period in settings["periods"])
        mapping_outputs.setdefault(topology, []).extend(outputs)
        mapping_sources[name] = {
            "topology": topology,
            "yield_source": settings["yields"],
            "template_source": settings["templates"],
            "statistics": settings["statistics"],
            "preserve": list(settings["preserve"]),
            "outputs": list(outputs),
        }
    all_names = tuple(sorted({name for names in merged.values() for name in names}))
    split_names = tuple(sorted({name for names in split.values() for name in names} | {
        name for names in mapping_outputs.values() for name in names
    }))
    return {"all": all_names, "splitByPt": split_names}, mapping_sources


def _check_inventory(directory: Path, expected: tuple[str, ...]) -> None:
    if directory.is_symlink() or not directory.is_dir():
        raise FileNotFoundError(f"Release directory is missing: {directory}")
    entries = sorted(directory.iterdir())
    names = tuple(path.name for path in entries)
    if names != tuple(sorted(expected)):
        expected_set, actual_set = set(expected), set(names)
        raise ValueError(
            f"Release inventory differs in {directory}: "
            f"missing={sorted(expected_set - actual_set)}, "
            f"unexpected={sorted(actual_set - expected_set)}"
        )
    for path in entries:
        if path.is_symlink() or not path.is_file() or path.suffix != ".root":
            raise ValueError(f"Release inventory contains a non-ROOT or symlink: {path}")


def _git_provenance() -> dict:
    commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True
    ).strip()
    status = subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=normal"],
        cwd=REPO_ROOT,
        text=True,
    )
    lines = [line for line in status.splitlines() if line]
    return {
        "commit": commit,
        "worktree_clean": not lines,
        "worktree_status_entries": len(lines),
        "worktree_status_sha256": hashlib.sha256(status.encode()).hexdigest(),
    }


def _write_atomic(path: Path, payload: bytes) -> None:
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    try:
        with temporary.open("xb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
        directory_fd = os.open(path.parent, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
        try:
            os.fsync(directory_fd)
        finally:
            os.close(directory_fd)
    finally:
        temporary.unlink(missing_ok=True)


def _projection_contract(context) -> dict:
    ttbar = context.split_settings("ttbar")
    zll = context.split_settings("zll")
    return {
        "ttbar": {
            "pt_schemes": {
                scheme.name: list(scheme.edges)
                for scheme in context.split_schemes("ttbar")
            },
            "derived_selections": list(context.split_selections("ttbar")),
            "raw_gn2_pairs": list(context.split_raw_gn2_pairs("ttbar")),
            "wprobe_auxiliary": list(ttbar.get("wprobe_auxiliary", ())),
            "blep_score_splits": ttbar.get("blep_score_splits", []),
            "blep_wmax_partitions": ttbar.get("blep_wmax_partitions", []),
        },
        "zll": {
            "pt_schemes": {
                scheme.name: list(scheme.edges)
                for scheme in context.split_schemes("zll")
            },
            "taggers": ["GN2v01", "GN2Flip"],
            "pcbt_intervals": [
                {
                    "label": label,
                    "rank": interval.rank,
                    "pass_wp": interval.pass_wp,
                    "fit_token": interval.fit_token,
                }
                for label, interval in sorted(ZLL_PCBT_BY_LABEL.items())
            ],
            "score_splits": zll.get("score_splits", {}),
            "raw_gn2_splits": zll.get("raw_gn2_splits", []),
            "joint_hier3": zll.get("joint_hier3", {}),
            "shared_sv_binning": "maximum_number_of_contiguous_nonnegative_bins",
        },
    }


def prepare_release(
    release_path: str | Path,
    *,
    input_root: str | Path = INPUT_ROOT,
    workers: int = 1,
) -> tuple[Path, Path]:
    """Run full configured checks, then atomically write passing evidence."""
    if workers < 1:
        raise ValueError("workers must be at least 1")
    root = Path(input_root).expanduser().resolve()
    releases = root / "releases"
    release_argument = Path(release_path).expanduser()
    if not release_argument.is_absolute():
        release_argument = (Path.cwd() / release_argument).resolve()
    if release_argument.is_symlink():
        raise ValueError(f"Release path must not be a symlink: {release_argument}")
    release = release_argument.resolve()
    if not releases.is_dir() or release.parent != releases.resolve():
        raise ValueError(
            f"Release must be a directory directly under {releases}: {release}"
        )
    if not release.is_dir():
        raise FileNotFoundError(f"Staged release directory is missing: {release}")
    manifest_path = release / "manifest.json"
    validation_path = release / "validation.json"
    if manifest_path.exists() or validation_path.exists():
        raise FileExistsError(
            f"Release evidence already exists under {release}; refusing to reuse it"
        )
    stale_temporary = sorted(
        path for path in release.rglob("*")
        if path.name.startswith(".") and ".tmp" in path.name
    )
    if stale_temporary:
        raise ValueError(f"Stale temporary files found in staged release: {stale_temporary}")
    top_level = {path.name for path in release.iterdir()}
    if top_level != {"all", "splitByPt"}:
        raise ValueError(
            "Staged release must contain only all/ and splitByPt/ before "
            f"validation; found={sorted(top_level)}"
        )

    context = load_context(DEFAULT_CONFIG, output_root_override=release)
    expected, mapping_sources = _expected_inventory(context)
    _check_inventory(release / "all", expected["all"])
    _check_inventory(release / "splitByPt", expected["splitByPt"])

    merged_reports = {}
    input_reports = {}
    for topology in TOPOLOGIES:
        merged = _check_outputs(
            context, topology, RunOptions(stage="merged", workers=workers)
        )
        inputs = _check_outputs(
            context, topology, RunOptions(stage="inputs", workers=workers)
        )
        expected_count = len(context.split_files(topology))
        if merged.get("checked") != len(context.merge_output_names(topology)):
            raise RuntimeError(f"Merged ROOT validation was incomplete for {topology}")
        if inputs.get("checked") != expected_count:
            raise RuntimeError(f"Projected ROOT validation was incomplete for {topology}")
        if len(inputs.get("validation_reports", {})) != expected_count:
            raise RuntimeError(f"Per-file closure validation was incomplete for {topology}")
        merged_reports[topology] = merged
        input_reports[topology] = inputs

    zll_names = context.split_files("zll")
    zll_files = tuple(release / "splitByPt" / name for name in zll_names)
    binning = require_shared_zll_binning(zll_files)
    binning_edges = binning.get("edges_by_parent", {})
    if not binning_edges:
        raise ValueError("Shared Zll SV-binning plan contains no fit parents")

    mapping_reports = {}
    for name, settings in context.data.get("mappings", {}).items():
        contract = MappedTemplate(settings["yields"], settings["templates"])
        for period in settings["periods"]:
            templates = release / "splitByPt" / f"{contract.templates}_{period}.root"
            yields = release / "splitByPt" / f"{contract.yields}_{period}.root"
            mapped = release / "splitByPt" / f"{contract.stem}_{period}.root"
            report = validate_mapped_file(
                templates, yields, mapped, require_binning=True
            )
            mapping_reports[mapped.name] = {
                "definition": name,
                "yield_source": str(yields),
                "template_source": str(templates),
                "statistics": settings["statistics"],
                "report": report,
            }

    hier3_config = context.split_settings("zll").get("joint_hier3", {})
    hier3_parent_files = tuple(hier3_config.get("parent_files", ()))
    hier3_reports = {}
    for filename in hier3_parent_files:
        file_report = input_reports["zll"]["validation_reports"].get(filename, {})
        closure = file_report.get("compact_closure", {})
        report = closure.get("joint_hier3")
        if not report:
            raise RuntimeError(
                f"Configured compact-parent HIER3 validation is missing: {filename}"
            )
        hier3_reports[filename] = report

    systematic_inventory = {
        "ttbar": {
            "status": input_reports["ttbar"].get("systematic_status"),
            "variations": input_reports["ttbar"].get("variations", []),
        },
        "zll": {
            "status": "nominal_only_by_current_FastFrames_config",
            "nominal_only_files": list(
                context.split_settings("zll").get("nominal_only_files", ())
            ),
        },
    }
    validation = {
        "status": "passed",
        "release_root": str(release),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "inventory": {
            "all": list(expected["all"]),
            "splitByPt": list(expected["splitByPt"]),
        },
        "merged_checks": merged_reports,
        "projection_checks": input_reports,
        "shared_zll_binning": {
            "algorithm": binning.get("algorithm"),
            "source_files": binning.get("source_files"),
            "parent_count": len(binning_edges),
            "negative_input_bins": binning.get("negative_input_bins"),
            "output_bin_counts": sorted({
                len(edges) - 1 for edges in binning_edges.values()
            }),
        },
        "hier3_checks": hier3_reports,
        "mapped_source_checks": mapping_reports,
        "systematic_inventory": systematic_inventory,
    }
    validation_bytes = (
        json.dumps(validation, indent=2, sort_keys=True, allow_nan=False) + "\n"
    ).encode()
    manifest = {
        "production_version": 1,
        "production_date_utc": datetime.now(timezone.utc).isoformat(),
        "release_root": str(release),
        "validation_status": "passed",
        "validation_report": "validation.json",
        "validation_report_sha256": hashlib.sha256(validation_bytes).hexdigest(),
        "repository": _git_provenance(),
        "postprocess_config": {
            "path": str(DEFAULT_CONFIG.resolve()),
            "sha256": hashlib.sha256(DEFAULT_CONFIG.read_bytes()).hexdigest(),
        },
        "compact_parent_files": {
            topology: [
                str(release / "all" / filename)
                for filename in context.merge_output_names(topology)
            ]
            for topology in TOPOLOGIES
        },
        "output_files": {
            directory: [str(release / directory / name) for name in names]
            for directory, names in expected.items()
        },
        "projection_contract": _projection_contract(context),
        "hier3_provenance": {
            "source": "configured compact joint raw-GN2 x CvsLight parent",
            "parent_files": list(hier3_parent_files),
            "checks": hier3_reports,
        },
        "mapped_sources": mapping_sources,
        "hybrid_statistical_contract": (
            "MG parent yield and Sumw2 own the denominator and statistical source; "
            "Sherpa contributes only the normalised conditional shape; MG parent "
            "Sumw2 is allocated across bins in proportion to mapped bin yield"
        ),
        "systematic_inventory": systematic_inventory,
    }
    manifest_bytes = (
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n"
    ).encode()

    # Validation is written first; manifest is the pair's commit marker because
    # the publisher requires both files and verifies the report digest.
    _write_atomic(validation_path, validation_bytes)
    _write_atomic(manifest_path, manifest_bytes)
    return manifest_path, validation_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run full Postprocess release checks and write matching manifest and "
            "validation evidence for a staged master-input release."
        )
    )
    parser.add_argument("release", help="Existing release directory under the canonical releases/ root")
    parser.add_argument("--workers", type=int, default=1, help="Bounded check workers per topology")
    args = parser.parse_args(argv)
    try:
        manifest, validation = prepare_release(args.release, workers=args.workers)
        print(f"Validated release evidence: {manifest}, {validation}")
        return 0
    except (FileExistsError, FileNotFoundError, OSError, RuntimeError, TypeError, ValueError) as exc:
        parser.exit(2, f"ERROR: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
