from __future__ import annotations

from pathlib import Path
import uuid


FOLDERS = {
    "light": "Zll_basic_final_l",
    "bottom": "Zll_basic_final_b",
    "charm": "Zll_basic_final_c",
}


def _strip_flavour_suffix(name: str) -> str:
    for suffix in ("_l", "_b", "_c"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def _copy_and_rename(source, target) -> None:
    for key in source.GetListOfKeys():
        obj = key.ReadObj()
        output_name = _strip_flavour_suffix(key.GetName())
        if obj.InheritsFrom("TDirectory"):
            child = target.mkdir(output_name)
            if not child:
                raise RuntimeError(f"Failed to create ROOT directory {output_name!r}")
            _copy_and_rename(obj, child)
        else:
            target.cd()
            clone = obj.Clone(output_name)
            if obj.InheritsFrom("TH1"):
                clone.SetDirectory(target)
            if clone.Write(output_name) <= 0:
                raise RuntimeError(f"Failed to write ROOT object {output_name!r}")


def _validate_output(ROOT, path: Path) -> None:
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot open extracted ROOT output: {path}")
    try:
        directory = handle.Get("NOSYS/Zll_basic_final")
        if not directory or not directory.GetListOfKeys().GetSize():
            raise RuntimeError(
                f"Extracted ROOT output has no NOSYS/Zll_basic_final objects: {path}"
            )
    finally:
        handle.Close()


def extract_flavours(input_file: Path, output_files: dict[str, str]) -> None:
    import ROOT  # type: ignore

    input_file = Path(input_file).resolve()
    missing = sorted(set(FOLDERS) - set(output_files))
    unknown = sorted(set(output_files) - set(FOLDERS))
    if missing or unknown:
        raise ValueError(
            f"Zll extracted_flavour_files must define exactly {sorted(FOLDERS)}; "
            f"missing={missing}, unknown={unknown}"
        )
    source = ROOT.TFile.Open(str(input_file), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open configured Zll extraction input: {input_file}")
    try:
        for flavour, folder in FOLDERS.items():
            source_dir = source.Get(f"NOSYS/{folder}")
            if not source_dir or not source_dir.InheritsFrom("TDirectory"):
                raise RuntimeError(
                    f"Missing required ROOT directory NOSYS/{folder} in {input_file}"
                )
            target = input_file.parent / output_files[flavour]
            temporary = target.with_name(f".{target.name}.tmp-{uuid.uuid4().hex}")
            output = ROOT.TFile.Open(str(temporary), "RECREATE")
            if not output or output.IsZombie():
                raise RuntimeError(f"Cannot create temporary ROOT output: {temporary}")
            try:
                nosys = output.mkdir("NOSYS")
                destination = nosys.mkdir("Zll_basic_final") if nosys else None
                if not destination:
                    raise RuntimeError(f"Cannot create ROOT directories in {temporary}")
                _copy_and_rename(source_dir, destination)
            finally:
                output.Close()
            try:
                _validate_output(ROOT, temporary)
                temporary.replace(target)
            finally:
                if temporary.exists():
                    temporary.unlink()
            print(f"Extracted {flavour}: {target}")
    finally:
        source.Close()
