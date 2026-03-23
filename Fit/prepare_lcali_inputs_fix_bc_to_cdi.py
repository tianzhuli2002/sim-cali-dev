#!/usr/bin/env python3

import argparse
import configparser
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from typing import Iterable, List, Optional, Sequence, Set, Tuple


def _parse_working_points(cfg: configparser.ConfigParser) -> List[str]:
    if "working_points" not in cfg or "wp" not in cfg["working_points"]:
        return ["90", "85", "77", "70", "65"]
    raw = cfg["working_points"]["wp"]
    # expected: ["90","85",...]
    return re.findall(r"\d+", raw)


# def _bin_matches_wp(bin_descriptor: str, wp: str) -> bool:
#     expr = (bin_descriptor or "").replace(" ", "")
#     wp = str(wp)

#     if wp == "90":
#         return "tagweight<FixedCutBEff_90" in expr
#     if wp == "85":
#         return "FixedCutBEff_90<tagweight<FixedCutBEff_85" in expr or "tagweight<FixedCutBEff_85" in expr
#     if wp == "77":
#         return "FixedCutBEff_85<tagweight<FixedCutBEff_77" in expr or "tagweight<FixedCutBEff_77" in expr
#     if wp == "70":
#         return "FixedCutBEff_77<tagweight<FixedCutBEff_70" in expr or "tagweight<FixedCutBEff_70" in expr
#     if wp == "65":
#         return "FixedCutBEff_70<tagweight<FixedCutBEff_65" in expr or "tagweight<FixedCutBEff_65" in expr
#     return False


def _bin_matches_wp(bin_descriptor: str, wp: str) -> bool:
    expr = (bin_descriptor or "").replace(" ", "")
    wp = str(wp)

    if wp == "65":
        return "FixedCutBEff_65<tagweight" in expr

    if wp == "70":
        return "FixedCutBEff_70<tagweight<FixedCutBEff_65" in expr

    if wp == "77":
        return "FixedCutBEff_77<tagweight<FixedCutBEff_70" in expr

    if wp == "85":
        return "FixedCutBEff_85<tagweight<FixedCutBEff_77" in expr

    if wp == "90":
        return "FixedCutBEff_90<tagweight<FixedCutBEff_85" in expr

    if wp == "100":
        return "tagweight<FixedCutBEff_90" in expr

    return False

def _cdi_txt_path(cfg: configparser.ConfigParser, flav: str) -> str:
    base = cfg["cdi_tools"].get("cdi_txt", "").strip()
    rel = cfg["cdi_tools"].get({"b": "b_jets_cdi", "c": "c_jets_cdi"}[flav], "").strip()
    if not base:
        raise ValueError("Missing [cdi_tools].cdi_txt")
    if not rel:
        raise ValueError(f"Missing [cdi_tools].{flav}_jets_cdi")

    if os.path.isabs(rel):
        return rel
    # ini path is in the Fit/ folder; cdi_txt is relative to that current repo root in practice.
    return os.path.join(os.path.dirname(__file__), base, rel)


def _extract_cdi_pt_edges(cdi_txt: str, wps: Sequence[str]) -> List[int]:
    if not os.path.exists(cdi_txt):
        raise FileNotFoundError(f"CDI txt not found: {cdi_txt}")

    # Robust parsing: CDI blocks can span multiple lines.
    # Match: bin(ptmin<pt<ptmax, <descriptor>) { <body> }
    bin_pattern = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")
    edges: Set[int] = set()
    with open(cdi_txt, "r", encoding="utf-8") as handle:
        content = handle.read()

    bins = bin_pattern.findall(content)
    for pt_min, pt_max, desc, _body in bins:
        if any(_bin_matches_wp(desc, wp) for wp in wps):
            edges.add(int(pt_min))
            edges.add(int(pt_max))
    if not edges:
        raise RuntimeError(f"No pT edges parsed from {cdi_txt} (wps={list(wps)})")
    return sorted(edges)


def _cap_edges(edges: Iterable[int], pt_min: int, pt_max: int) -> List[int]:
    s = set(int(e) for e in edges)
    s.add(pt_min)
    s.add(pt_max)
    capped = sorted(e for e in s if pt_min <= e <= pt_max)
    if len(capped) < 2:
        raise RuntimeError(f"Bad capped edges: {capped}")
    return capped


def _extract_lcali_pt_edges(cfg: configparser.ConfigParser) -> List[int]:
    """Extract the LCali pT bin boundaries from the settings.ini [jet_pt] section."""

    if "jet_pt" not in cfg:
        return []

    edges: Set[int] = set()
    for _k, raw in cfg["jet_pt"].items():
        # expected values like: [20, 50]
        nums = [int(x) for x in re.findall(r"-?\d+", raw)]
        if len(nums) >= 2:
            edges.add(nums[0])
            edges.add(nums[1])
    return sorted(edges)


def _find_inputs(input_dir: str, pattern: str) -> List[str]:
    if not os.path.isdir(input_dir):
        raise NotADirectoryError(input_dir)
    rx = re.compile(pattern)
    files = sorted([f for f in os.listdir(input_dir) if rx.match(f)])
    if not files:
        raise RuntimeError(f"No inputs matching /{pattern}/ in {input_dir}")
    return files


def _safe_mkdir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def _symlink_inputs(src_dir: str, filenames: Sequence[str], dst_dir: str) -> None:
    _safe_mkdir(dst_dir)
    for fn in filenames:
        src = os.path.join(src_dir, fn)
        dst = os.path.join(dst_dir, fn)
        if os.path.islink(dst) or os.path.exists(dst):
            os.remove(dst)
        os.symlink(src, dst)


def _run(cmd: List[str], cwd: Optional[str] = None, env: Optional[dict] = None) -> None:
    subprocess.run(cmd, cwd=cwd, env=env, check=True)


def main() -> None:
    ap = argparse.ArgumentParser(
        description=(
            "Prepare LCali inputs with SFb/SFc fixed to CDI despite binning mismatch: "
            "split into CDI pT bins, apply CDI SF/AntiSF, then merge back to LCali pT bins."
        )
    )
    ap.add_argument("--settings", required=True, help="LCali settings ini (must contain [cdi_tools] and [jet_pt])")
    ap.add_argument(
        "--input-all-dir",
        required=True,
        help="Directory containing input Zll*.root files (the FastFrames output 'all/' directory)",
    )
    ap.add_argument(
        "--output-dir",
        required=True,
        help="Output directory to create (will contain all/, splitByPt_fine/, splitByPt_fine_scaled/, splitByPt/)",
    )
    ap.add_argument(
        "--inputs-regex",
        default=r"Zll_.*_run2\.root",
        help="Regex for which files to process inside input-all-dir (default: Zll_*_run2.root)",
    )
    ap.add_argument(
        "--pt-min",
        type=int,
        default=20,
        help="Minimum pT edge to consider (default: 20)",
    )
    ap.add_argument(
        "--pt-max",
        type=int,
        default=300,
        help="Maximum pT edge to consider (default: 300)",
    )
    ap.add_argument(
        "--fail-wp",
        default="90",
        help="WP used for fail templates in the fit (default: 90)",
    )
    ap.add_argument(
        "--keep-existing",
        action="store_true",
        help="Do not delete existing output-dir contents; will overwrite files selectively",
    )
    args = ap.parse_args()

    cfg = configparser.ConfigParser()
    cfg.read(args.settings)
    if "cdi_tools" not in cfg:
        raise ValueError(f"Missing [cdi_tools] in {args.settings}")

    wps = _parse_working_points(cfg)
    b_txt = _cdi_txt_path(cfg, "b")
    c_txt = _cdi_txt_path(cfg, "c")

    b_edges = _extract_cdi_pt_edges(b_txt, wps)
    c_edges = _extract_cdi_pt_edges(c_txt, wps)

    # Important: fine split edges must include *both* CDI edges and LCali bin boundaries,
    # otherwise some LCali bins (e.g. 50-100) may be impossible to reconstruct by merging.
    lcali_edges = _extract_lcali_pt_edges(cfg)
    edges = _cap_edges(sorted(set(b_edges + c_edges + lcali_edges)), args.pt_min, args.pt_max)
    edges_csv_commas = ",".join(str(e) for e in edges)
    edges_cli = ":".join(str(e) for e in edges)

    out = os.path.abspath(args.output_dir)
    if os.path.exists(out) and not args.keep_existing:
        shutil.rmtree(out)
    _safe_mkdir(out)

    out_all = os.path.join(out, "all")
    out_fine = os.path.join(out, "splitByPt_fine")
    out_fine_scaled = os.path.join(out, "splitByPt_fine_scaled")
    out_final = os.path.join(out, "splitByPt")

    inputs = _find_inputs(args.input_all_dir, args.inputs_regex)
    _symlink_inputs(args.input_all_dir, inputs, out_all)

    # 1) split into CDI pT bins (writes to out/splitByPt)
    postprocess_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "Postprocess"))
    postprocess_env = dict(os.environ)
    postprocess_env["POSTPROCESS_RESULTS_DIR"] = out
    postprocess_env["POSTPROCESS_ROOTFILES_CSV"] = ",".join(inputs)

    _run(
        [
            "python",
            os.path.join(postprocess_dir, "runPostprocessingZll.py"),
            "--jobs",
            f"9-true-{edges_cli}",
        ],
        cwd=postprocess_dir,
        env=postprocess_env,
    )

    # Move produced splitByPt -> splitByPt_fine
    produced = os.path.join(out, "splitByPt")
    if not os.path.isdir(produced):
        raise RuntimeError(f"Expected pT split outputs in {produced}")
    if os.path.exists(out_fine):
        shutil.rmtree(out_fine)
    os.rename(produced, out_fine)

    # 2) apply CDI scaling on fine bins
    _safe_mkdir(out_fine_scaled)
    fine_files = [os.path.join(out_fine, fn) for fn in inputs]
    _run(
        [
            "python",
            os.path.join(os.path.dirname(__file__), "apply_fixed_sfs_to_mc.py"),
            "--config",
            os.path.abspath(args.settings),
            "--output-dir",
            out_fine_scaled,
            "--fail-wp",
            str(args.fail_wp),
            "--input",
            *fine_files,
        ],
        cwd=os.path.dirname(__file__),
    )

    # 3) merge fine bins back to LCali bins from settings ini
    _safe_mkdir(out_final)
    for fn in inputs:
        inp = os.path.join(out_fine_scaled, fn)
        outp = os.path.join(out_final, fn)
        _run(
            [
                "python",
                os.path.join(os.path.dirname(__file__), "merge_pt_bins.py"),
                "--input",
                inp,
                "--output",
                outp,
                "--ini",
                os.path.abspath(args.settings),
            ],
            cwd=os.path.dirname(__file__),
        )

    # Convenience symlinks at top-level (matches older directories layout)
    for fn in inputs:
        top = os.path.join(out, fn)
        src = os.path.join(out_final, fn)
        if os.path.islink(top) or os.path.exists(top):
            os.remove(top)
        os.symlink(src, top)

    print("Prepared LCali inputs (b/c fixed to CDI on CDI binning, merged to LCali bins):")
    print(f"  output_dir: {out}")
    print(f"  inputs: {len(inputs)} files")
    print(f"  CDI edges used (capped): {edges_csv_commas}")
    print("Next: set [defaults].input_dir in your LCali settings ini to output_dir.")


if __name__ == "__main__":
    main()
