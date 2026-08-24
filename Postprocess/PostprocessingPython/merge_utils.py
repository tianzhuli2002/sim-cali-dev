from __future__ import annotations

import os
from pathlib import Path
import shlex
import subprocess
import uuid


def verify_root_file(path: str | Path) -> None:
    candidate = Path(path)
    if not candidate.is_file() or candidate.stat().st_size < 100:
        raise RuntimeError(f"hadd did not create a non-empty ROOT file: {candidate}")
    with candidate.open("rb") as handle:
        if handle.read(4) != b"root":
            raise RuntimeError(f"hadd output does not have a ROOT file header: {candidate}")


def run_hadd_atomic(output: str | Path, inputs: list[str | Path], *, jobs: int = 8) -> Path:
    output = Path(output)
    sources = [Path(item) for item in inputs]
    if not sources:
        raise ValueError(f"Cannot merge zero inputs into {output}")
    missing = [str(path) for path in sources if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing hadd inputs for {output}: {missing}")
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.parent / f".{output.name}.tmp-{os.getpid()}-{uuid.uuid4().hex}"
    command = ["hadd", "-f", "-j", str(jobs), str(temporary), *map(str, sources)]
    print("hadd command: " + shlex.join(command))
    print("hadd inputs:")
    for source in sources:
        print(f"  {source}")
    try:
        subprocess.run(command, check=True)
        verify_root_file(temporary)
        os.replace(temporary, output)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    return output


def atomic_hadd_shell_lines(output: str, inputs: list[str], *, jobs: int = 8) -> list[str]:
    output_path = Path(output)
    temporary_prefix = str(
        output_path.parent / f".{output_path.name}.tmp-"
    )
    rendered_command = " ".join(
        ["hadd", "-f", "-j", str(jobs), '"$tmp"']
        + [shlex.quote(item) for item in inputs]
    )
    return [
        "set -euo pipefail",
        f'tmp={shlex.quote(temporary_prefix)}"${{BASHPID}}"',
        "trap 'rm -f \"$tmp\"' EXIT",
        f'echo "hadd command: {rendered_command}"',
        *["echo " + shlex.quote(f"hadd input: {item}") for item in inputs],
        rendered_command,
        "test -s \"$tmp\"",
        "test \"$(head -c 4 \"$tmp\")\" = root",
        f"mv -f \"$tmp\" {shlex.quote(output)}",
        "trap - EXIT",
    ]
