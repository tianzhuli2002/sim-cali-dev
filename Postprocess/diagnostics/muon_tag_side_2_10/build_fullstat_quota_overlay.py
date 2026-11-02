#!/usr/bin/env python3
"""Free the full-stat staging quota while preserving the logical shard path."""
from __future__ import annotations

import csv
from pathlib import Path
import shutil


DIAGNOSTICS = Path(__file__).resolve().parent
STAGE = Path("/home/leet/FF/tagSide_2_10_background_data_jobs/fullstat_stage")
STAGE_ARCHIVE = Path("/tmp/tagSide_2_10_stage_copy_3246647")
ORIGINAL_ARCHIVE = Path("/tmp/tagSide_2_10_prequota_data_3246647")
DATA_VALID = Path("/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat_valid_3246647")
FAILED_MARKERS = Path("/tmp/tagSide_2_10_stale_markers_3246647")
COPY_DIFF = Path("/tmp/tagSide_2_10_data_copy_checksum_3246647.log")
LOGICAL_ROOT = Path("/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat")
MIGRATION = DIAGNOSTICS / "FULLSTAT_STAGE_MIGRATION.csv"
RETRIES = DIAGNOSTICS / "FULLSTAT_RETRY_SHARDS.csv"
OUTPUT = DIAGNOSTICS / "FULLSTAT_STORAGE_OVERLAY.csv"


def file_map(directory: Path) -> dict[str, int]:
    return {path.name: path.stat().st_size for path in directory.glob("*.root")}


def csv_map(path: Path) -> dict[str, int]:
    with path.open(newline="") as stream:
        return {row["relative_file"]: int(row["source_bytes"]) for row in csv.DictReader(stream)}


def main() -> None:
    expected = csv_map(MIGRATION)
    with RETRIES.open(newline="") as stream:
        retry_rows = list(csv.DictReader(stream))
    retry_names = {Path(row["root_file"]).name for row in retry_rows}
    if len(expected) != 720 or len(retry_rows) != 218 or len(retry_names) != 218:
        raise RuntimeError("expected exact 720-file stage and 218 unique retries")
    if file_map(STAGE) != expected:
        raise RuntimeError("active stage no longer matches its checksummed inventory")
    if file_map(ORIGINAL_ARCHIVE) != expected:
        raise RuntimeError("preserved original archive no longer matches its checksummed inventory")
    if not COPY_DIFF.is_file() or COPY_DIFF.read_text().strip():
        raise RuntimeError("the /data copy checksum comparison is missing or nonempty")
    if not LOGICAL_ROOT.is_symlink() or LOGICAL_ROOT.resolve() != STAGE.resolve():
        raise RuntimeError("configured logical fullstat path does not point to the exact stage")
    valid_names = set(expected) - retry_names
    if len(valid_names) != 502:
        raise RuntimeError(f"expected 502 validated ROOT files, found {len(valid_names)}")
    if file_map(DATA_VALID) != {name: expected[name] for name in valid_names}:
        raise RuntimeError("/data validated store is not the exact 502-file inventory")
    if STAGE_ARCHIVE.exists() or FAILED_MARKERS.exists():
        raise FileExistsError("a /tmp archive destination already exists")

    marker_paths = [Path(row["stale_marker"]) for row in retry_rows]
    if any(path.parent != Path("/home/leet/FF/tagSide_2_10_background_data_jobs") for path in marker_paths):
        raise RuntimeError("retry manifest contains an unexpected marker directory")
    FAILED_MARKERS.mkdir()
    for marker in marker_paths:
        if marker.exists():
            shutil.move(str(marker), str(FAILED_MARKERS / marker.name))

    shutil.move(str(STAGE), str(STAGE_ARCHIVE))
    if file_map(STAGE_ARCHIVE) != expected:
        raise RuntimeError("preserved stage archive is incomplete or has changed file sizes")
    STAGE.mkdir()
    records = []
    for name in sorted(valid_names):
        link = STAGE / name
        target = DATA_VALID / name
        link.symlink_to(target)
        if not link.is_file() or link.stat().st_size != expected[name]:
            raise RuntimeError(f"invalid validated ROOT symlink: {link} -> {target}")
        records.append((name, "VALIDATED_DATA_SYMLINK", str(target), expected[name]))
    if set(file_map(STAGE)) != valid_names:
        raise RuntimeError("overlay contains missing or unexpected .root filenames")
    if any((STAGE / name).exists() for name in retry_names):
        raise RuntimeError("a failed shard output path still exists before retry")

    with OUTPUT.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("relative_file", "status", "target", "bytes"))
        writer.writerows(records)
        writer.writerows((name, "RETRY_OUTPUT_ABSENT", "", expected[name]) for name in sorted(retry_names))
    print(f"PASS: active overlay has 502 validated symlinks and 218 absent retry outputs; manifest={OUTPUT}")
    print(f"Preserved full original staging tree at {STAGE_ARCHIVE}")


if __name__ == "__main__":
    main()
