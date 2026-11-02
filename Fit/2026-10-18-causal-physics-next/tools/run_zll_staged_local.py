#!/usr/bin/env python3
"""Run one controlled Zll closure using locally staged ROOT inputs and outputs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


CAMPAIGN = Path(__file__).resolve().parents[1]
FIT_DIR = Path(__file__).resolve().parents[2]
FIT_STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_18_10_causal")
LOCAL_STORAGE = Path("/tmp/sim_cali_causal_physics_next")
ARCHIVE_STORAGE = Path(
    "/data/leet/FF/campaign_outputs/sim_cali_fit_18_10_causal_physics_next"
)
STAGED_INPUTS = CAMPAIGN / "inputs/splitByPt"
ALLOWED_FITS = tuple(
    f"zll_causal_sherpa_{generator}_cvslall_hier3_sf65_start_{start}"
    for generator in ("madgraph", "powheg")
    for start in ("1p0", "0p75", "1p5")
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(8 * 1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def write_archive_manifest(manifest_path: Path, fit_id: str, archive: Path) -> None:
    rows = []
    for path in sorted(item for item in archive.rglob("*") if item.is_file()):
        rows.append({
            "fit_id": fit_id,
            "archive_path": str(path),
            "relative_path": str(path.relative_to(archive)),
            "bytes": str(path.stat().st_size),
            "sha256": sha256_file(path),
        })
    previous = []
    if manifest_path.is_file():
        with manifest_path.open(newline="", encoding="utf-8") as stream:
            previous = list(csv.DictReader(stream))
        if any(row["fit_id"] == fit_id for row in previous):
            raise FileExistsError(f"Archive manifest already contains {fit_id}")
    fields = ["fit_id", "archive_path", "relative_path", "bytes", "sha256"]
    temporary = manifest_path.with_suffix(manifest_path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(previous + rows)
    temporary.replace(manifest_path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit_id", choices=ALLOWED_FITS)
    parser.add_argument("--histo-path", type=Path, default=STAGED_INPUTS)
    parser.add_argument("--output-root", type=Path, default=LOCAL_STORAGE)
    parser.add_argument("--archive-root", type=Path, default=ARCHIVE_STORAGE)
    parser.add_argument("--log-dir", type=Path, default=CAMPAIGN / "logs")
    parser.add_argument("--trex-binary", type=Path)
    parser.add_argument("--trex-support-dir", type=Path)
    args = parser.parse_args()

    fit_id = args.fit_id
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}"
    source_config = (
        FIT_STORAGE / fit_id / "trex" / "configs" / f"config_{job}.config"
    )
    if not source_config.is_file():
        raise FileNotFoundError(source_config)
    histo_path = args.histo_path.resolve()
    if not histo_path.is_dir():
        raise FileNotFoundError(histo_path)

    local_trex = args.output_root.resolve() / fit_id / "trex"
    if local_trex.exists():
        raise FileExistsError(f"Refusing to overwrite local run products: {local_trex}")
    archive_trex = args.archive_root.resolve() / fit_id / "trex"
    if archive_trex.exists():
        raise FileExistsError(f"Refusing to overwrite archived run products: {archive_trex}")
    log_dir = args.log_dir.resolve()

    original = source_config.read_text(encoding="utf-8")
    def replace_config_value(text: str, key: str, value: str) -> tuple[str, str, int]:
        pattern = re.compile(rf"(?m)^([ \t]*{re.escape(key)}:[ \t]*)(.*?)(\r?\n|$)")
        found = list(pattern.finditer(text))
        if len(found) != 1:
            return text, "", len(found)
        match = found[0]
        rewritten = text[:match.start()] + match.group(1) + value + match.group(3) + text[match.end():]
        return rewritten, match.group(2), 1

    local_config_text, source_histo_path, histo_count = replace_config_value(
        original, "HistoPath", str(histo_path)
    )
    local_config_text, source_output_dir, output_count = replace_config_value(
        local_config_text, "OutputDir", str(local_trex)
    )
    if histo_count != 1 or output_count != 1:
        raise RuntimeError(
            f"Expected one HistoPath and one OutputDir; got {histo_count} and {output_count}"
        )
    restored, _, _ = replace_config_value(local_config_text, "HistoPath", source_histo_path)
    restored, _, _ = replace_config_value(restored, "OutputDir", source_output_dir)
    if restored != original:
        raise RuntimeError("Local run config changed fields beyond HistoPath and OutputDir")

    config_path = local_trex / "configs" / f"config_{job}.config"
    config_path.parent.mkdir(parents=True, exist_ok=False)
    config_path.write_text(local_config_text, encoding="utf-8")
    histogram_dir = local_trex / job / "Histograms"
    roostats_dir = local_trex / job / "RooStats"
    workspace = roostats_dir / f"{job}_combined_{job}_model.root"
    result = local_trex / job / "Fits" / f"{job}.root"

    wrapper = FIT_DIR / "trex-fit.sh"

    def trex_command(steps: str) -> list[str]:
        if args.trex_binary is None:
            return [str(wrapper), str(config_path), steps]
        binary = args.trex_binary.resolve()
        if not binary.is_file() or not os.access(binary, os.X_OK):
            raise FileNotFoundError(f"TREx executable is missing or not executable: {binary}")
        if args.trex_support_dir is None:
            raise ValueError("--trex-support-dir is required with --trex-binary")
        support_dir = args.trex_support_dir.resolve()
        support_files = ("version.txt", "jobSchema.config")
        missing = [name for name in support_files if not (support_dir / name).is_file()]
        if missing:
            raise FileNotFoundError(
                f"TREx support files are missing from {support_dir}: {', '.join(missing)}"
            )
        for name in support_files:
            shutil.copy2(support_dir / name, local_trex / name)
        return [str(binary), steps, str(config_path)]

    stages = [
        ("h", trex_command("h")),
        (
            "pseudodata",
            [
                sys.executable,
                "-m",
                "root_tools.trex_pseudodata",
                "--histograms-dir",
                str(histogram_dir),
                "--config",
                str(config_path),
                "--mode",
                "round",
            ],
        ),
        ("w", trex_command("w")),
        (
            "validate_workspace",
            [
                sys.executable,
                "-m",
                "root_tools.trex_pseudodata",
                "--validate-only",
                "--validate-xml",
                str(roostats_dir),
                "--xml-base-dir",
                str(FIT_DIR),
                "--workspace",
                str(workspace),
            ],
        ),
        ("f", trex_command("f")),
    ]

    for name, command in stages:
        log = log_dir / f"{fit_id}_{name}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open("x", encoding="utf-8") as stream:
            stream.write("COMMAND: " + " ".join(command) + "\n")
            stream.flush()
            subprocess.run(
                command,
                cwd=local_trex,
                stdout=stream,
                stderr=subprocess.STDOUT,
                check=True,
            )
        print(f"{fit_id}: {name} completed; log={log}", flush=True)

    expected_products = (
        (histogram_dir, "directory"),
        (workspace, "file"),
        (result, "file"),
    )
    for path, kind in expected_products:
        if kind == "directory":
            valid = path.is_dir() and any(path.iterdir())
        else:
            valid = path.is_file() and path.stat().st_size > 0
        if not valid:
            raise RuntimeError(f"Expected nonempty fit product is missing: {path}")

    archive_trex.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(local_trex, archive_trex)
    write_archive_manifest(
        CAMPAIGN / "results/ZLL_LOCAL_RUN_ARCHIVE.csv", fit_id, archive_trex
    )
    print(f"Fit complete and archived: {archive_trex}", flush=True)
    print(f"Local working products retained: {local_trex}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
