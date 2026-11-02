"""Atomically point the canonical master path at one validated release."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import uuid


INPUT_ROOT = Path("/data/leet/FF/sim_cali_inputs")


def _read_json(path: Path) -> dict:
    try:
        value = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"Cannot read publication evidence {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise ValueError(f"Publication evidence must be a JSON object: {path}")
    return value


def publish_release(release_path: str | Path, *, input_root: str | Path = INPUT_ROOT) -> Path:
    """Atomically replace ``input_root/master`` with a validated release link."""
    root = Path(input_root).expanduser().resolve()
    releases = root / "releases"
    release = Path(release_path).expanduser().resolve()
    if not root.is_dir() or not releases.is_dir():
        raise FileNotFoundError(f"Master input root/release directory is missing: {root}")
    if not release.is_dir() or release.parent != releases.resolve():
        raise ValueError(
            f"Release must be a directory directly under {releases}: {release}"
        )
    for required in (release / "all", release / "splitByPt"):
        if not required.is_dir():
            raise FileNotFoundError(f"Release is missing required directory: {required}")

    manifest = _read_json(release / "manifest.json")
    validation = _read_json(release / "validation.json")
    validation_hash = hashlib.sha256((release / "validation.json").read_bytes()).hexdigest()
    if manifest.get("release_root") != str(release):
        raise ValueError(
            f"Manifest release_root does not match the staged release: {release}"
        )
    if validation.get("release_root") != str(release):
        raise ValueError(
            f"Validation release_root does not match the staged release: {release}"
        )
    if manifest.get("validation_status") != "passed" or validation.get("status") != "passed":
        raise ValueError(
            f"Refusing to publish an unvalidated release: {release}"
        )
    if manifest.get("validation_report_sha256") != validation_hash:
        raise ValueError(
            f"Manifest does not identify this validation report: {release / 'validation.json'}"
        )

    master = root / "master"
    if master.exists() and not master.is_symlink():
        raise FileExistsError(
            f"Refusing to replace a non-symlink master path: {master}"
        )
    temporary_link = root / f".master-{uuid.uuid4().hex}"
    relative_target = os.path.relpath(release, root)
    try:
        os.symlink(relative_target, temporary_link)
        os.replace(temporary_link, master)
        directory_fd = os.open(root, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
        try:
            os.fsync(directory_fd)
        finally:
            os.close(directory_fd)
    finally:
        temporary_link.unlink(missing_ok=True)

    if master.resolve() != release:
        raise RuntimeError(
            f"Atomic master publication did not resolve to the release: {master}"
        )
    return master


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Publish one fully validated master calibration-input release."
    )
    parser.add_argument("release", help="Validated directory under /data/leet/FF/sim_cali_inputs/releases")
    args = parser.parse_args(argv)
    try:
        master = publish_release(args.release)
        print(f"Published {master} -> {master.resolve()}")
        return 0
    except (FileExistsError, FileNotFoundError, OSError, ValueError, RuntimeError) as exc:
        parser.exit(2, f"ERROR: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
