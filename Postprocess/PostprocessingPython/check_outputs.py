"""Small, strict configured-output check used by Postprocess job 6."""
from __future__ import annotations

from pathlib import Path


def check_outputs(directory: str | Path, required: tuple[str, ...], optional: tuple[str, ...] = ()) -> None:
    base = Path(directory)
    if not base.is_dir():
        raise FileNotFoundError(f"Configured output directory does not exist: {base}")
    missing = []
    for name in required:
        status = "present" if (base / name).is_file() else "MISSING"
        print(f"{status:7} required {base / name}")
        if status == "MISSING":
            missing.append(name)
    for name in optional:
        status = "present" if (base / name).is_file() else "optional missing"
        print(f"{status:16} {base / name}")
    if missing:
        raise RuntimeError(f"{len(missing)} required output file(s) are missing from {base}")

