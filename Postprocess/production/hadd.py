"""Atomic hadd and the check of a merged file against its inputs; also run standalone by the Condor merge jobs:

    python3 hadd.py OUTPUT INPUT...
"""
from __future__ import annotations

import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import uuid


# hadd keeps at most 128 input files open in the maintained StatAnalysis 0.8.0
# ROOT (6.40); `-n` cannot raise this.  A longer source list is merged in
# incremental batches ("hadd Opening the next N files"), and that path drops
# every batch after the first and can leave unreadable THnSparse keys while
# hadd still exits 0.  Each hadd call therefore gets at most this many sources;
# longer lists are merged hierarchically through temporary partial files.
HADD_MAX_INPUTS = 100


def verify_root_file(path: str | Path) -> None:
    candidate = Path(path)
    if not candidate.is_file() or candidate.stat().st_size < 100:
        raise RuntimeError(f"hadd did not create a non-empty ROOT file: {candidate}")
    with candidate.open("rb") as handle:
        if handle.read(4) != b"root":
            raise RuntimeError(f"hadd output does not have a ROOT file header: {candidate}")


def _object_entries(path: str | Path) -> tuple[dict[str, float | None], list[str]]:
    """Read every key of a ROOT file.

    Returns the entries of each TH1/THnBase (None for other objects and
    directories), keyed by object path and taken from the highest cycle as hadd
    does, and the keys that could not be read.
    """
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"cannot open ROOT file: {path}")
    entries: dict[str, float | None] = {}
    unreadable: list[str] = []
    try:
        directories = [(root_file, "")]
        while directories:
            directory, prefix = directories.pop()
            for key in directory.GetListOfKeys():
                name = prefix + key.GetName()
                key_class = ROOT.TClass.GetClass(key.GetClassName())
                if key_class and key_class.InheritsFrom("TDirectory"):
                    subdirectory = directory.GetDirectory(key.GetName())
                    if not subdirectory:
                        unreadable.append(f"{name};{key.GetCycle()}")
                    elif name not in entries:
                        entries[name] = None
                        directories.append((subdirectory, name + "/"))
                    continue
                obj = key.ReadObj()
                if not obj:
                    unreadable.append(f"{name};{key.GetCycle()}")
                    continue
                ROOT.SetOwnership(obj, True)
                if name in entries:
                    continue
                if obj.InheritsFrom("TH1") or obj.InheritsFrom("THnBase"):
                    entries[name] = float(obj.GetEntries())
                else:
                    entries[name] = None
    finally:
        root_file.Close()
    return entries, unreadable


def verify_merged_root_file(output: str | Path, inputs: list[str | Path]) -> None:
    """Fail unless a hadd output is complete.

    Every key of the output must be readable, the output must contain exactly
    the union of the input objects, and each TH1/THnBase (including THnSparse)
    must have the summed entries of the inputs.
    """
    import ROOT

    verify_root_file(output)
    if not inputs:
        raise ValueError(f"Cannot verify {output} against zero inputs")
    add_directory = ROOT.TH1.AddDirectoryStatus()
    ROOT.TH1.AddDirectory(False)
    try:
        expected: dict[str, float | None] = {}
        for source in inputs:
            source_entries, unreadable = _object_entries(source)
            if unreadable:
                raise RuntimeError(
                    f"hadd input has unreadable key(s) {unreadable[:5]}: {source}"
                )
            for name, value in source_entries.items():
                if value is None:
                    expected.setdefault(name, None)
                else:
                    expected[name] = (expected.get(name) or 0.0) + value
        merged, unreadable = _object_entries(output)
    finally:
        ROOT.TH1.AddDirectory(add_directory)

    problems = [f"unreadable key {label}" for label in unreadable]
    unreadable_names = {label.rsplit(";", 1)[0] for label in unreadable}
    problems += [
        f"missing object {name}"
        for name in sorted(expected.keys() - merged.keys() - unreadable_names)
    ]
    problems += [f"unexpected object {name}" for name in sorted(merged.keys() - expected.keys())]
    for name in sorted(expected.keys() & merged.keys()):
        want, got = expected[name], merged[name]
        if want is None:
            continue
        if got is None or not math.isclose(got, want, rel_tol=1e-12, abs_tol=0.0):
            problems.append(f"{name}: entries {got} != sum of input entries {want}")
    if problems:
        shown = problems[:20] + ([f"... {len(problems) - 20} more"] if len(problems) > 20 else [])
        raise RuntimeError(
            f"hadd output {output} is incomplete or unreadable against its "
            f"{len(inputs)} input(s) ({len(problems)} problem(s)):\n  "
            + "\n  ".join(shown)
        )


def hadd_steps(target: str, sources: list[str]) -> list[list[str]]:
    """Return ``[target, *sources]`` lists for successive hadd calls.

    Each call has at most HADD_MAX_INPUTS sources.  Longer lists go through
    intermediate files named ``target + ".part<level>-<index>"``; the last call
    writes ``target``.  Items are used verbatim, so shell words may be passed.
    """
    if not sources:
        raise ValueError(f"Cannot merge zero inputs into {target}")
    steps: list[list[str]] = []
    layer, level = list(sources), 0
    while len(layer) > HADD_MAX_INPUTS:
        partials = []
        for start in range(0, len(layer), HADD_MAX_INPUTS):
            partial = f"{target}.part{level}-{start // HADD_MAX_INPUTS}"
            steps.append([partial, *layer[start:start + HADD_MAX_INPUTS]])
            partials.append(partial)
        layer, level = partials, level + 1
    steps.append([target, *layer])
    return steps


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
    steps = hadd_steps(str(temporary), [str(source) for source in sources])
    partials = [Path(step[0]) for step in steps[:-1]]
    print("hadd inputs:")
    for source in sources:
        print(f"  {source}")
    try:
        for step in steps:
            command = ["hadd", "-f", "-j", str(jobs), *step]
            print("hadd command: " + shlex.join(command))
            subprocess.run(command, check=True)
        verify_merged_root_file(temporary, sources)
        os.replace(temporary, output)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    finally:
        for partial in partials:
            partial.unlink(missing_ok=True)
    return output


def atomic_hadd_shell_lines(output: str, inputs: list[str], *, jobs: int = 8) -> list[str]:
    output_path = Path(output)
    temporary_prefix = str(
        output_path.parent / f".{output_path.name}.tmp-"
    )
    quoted_inputs = [shlex.quote(item) for item in inputs]
    steps = hadd_steps('"$tmp"', quoted_inputs)
    lines = [
        "set -euo pipefail",
        f'tmp={shlex.quote(temporary_prefix)}"${{BASHPID}}"',
        "trap 'rm -f \"$tmp\" \"$tmp\".part*' EXIT",
        *["echo " + shlex.quote(f"hadd input: {item}") for item in inputs],
    ]
    for step in steps:
        rendered_command = " ".join(["hadd", "-f", "-j", str(jobs), *step])
        lines += [f'echo "hadd command: {rendered_command}"', rendered_command]
    if len(steps) > 1:
        lines.append("rm -f " + " ".join(step[0] for step in steps[:-1]))
    return lines + [
        "test -s \"$tmp\"",
        "test \"$(head -c 4 \"$tmp\")\" = root",
        " ".join(
            ["python3", shlex.quote(str(Path(__file__).resolve())), '"$tmp"', *quoted_inputs]
        ),
        f"mv -f \"$tmp\" {shlex.quote(output)}",
        "trap - EXIT",
    ]


if __name__ == "__main__":
    # Condor merge scripts verify their hadd output with the same check as the
    # local merge: python3 hadd.py OUTPUT INPUT...
    if len(sys.argv) < 3:
        raise SystemExit("usage: hadd.py OUTPUT INPUT...")
    verify_merged_root_file(sys.argv[1], sys.argv[2:])
    print(f"verified hadd output {sys.argv[1]} against {len(sys.argv) - 2} input(s)")
