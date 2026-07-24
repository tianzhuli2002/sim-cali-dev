#!/usr/bin/env python3
"""Lightweight alt-MC closure workflow."""

from __future__ import annotations

import argparse
import shlex
import subprocess
from pathlib import Path

from config_tools import arguments_utils
from config_tools.fit_model import get_fit_model
from config_tools.fit_paths import fit_tag, input_dir_for_args, resolve_generated_config, resolve_histograms_dir


def _cmd_text(cmd: list[str]) -> str:
    return " ".join(shlex.quote(str(part)) for part in cmd)


def _run(cmd: list[str], *, dry_run: bool) -> None:
    print(_cmd_text(cmd))
    if dry_run:
        return
    subprocess.run(cmd, check=True)


def _settings_args(settings: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(settings)])
    return arguments_utils.args_from_config(cli, parser)


def _alternative_sources(args) -> list[Path]:
    model = get_fit_model(args)
    suffix = "run2" if args.isRun2 else "run3"
    names = []
    if model.ttbar_sl.enabled and model.alt_mc_source in {"auto", "herwig"}:
        names.append(f"ttbar_nonallhad_herwig_{suffix}.root")
    if model.zll.enabled and model.alt_mc_source in {"auto", "madgraph"}:
        names.append(f"Zll_Z_jets_MadGraph_{suffix}.root")
    return [Path(input_dir_for_args(args)) / name for name in names]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Generate an alt-MC closure config and deterministic pseudo-data.")
    parser.add_argument("--settings", required=True, help="Settings INI file")
    parser.add_argument("--pseudodata-mode", choices=["round", "asimov"], default="round")
    parser.add_argument("--trex-wrapper", default="./trex-fit.sh")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--run-wf", action="store_true")
    parser.add_argument("--debug", action="store_true")
    parser.add_argument("--fit-plot", action="store_true", help="Run trex-fit wf and plotsf to plot fit results")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    settings = Path(args.settings)
    settings_args = _settings_args(settings)
    tag = fit_tag(settings_args)
    model = get_fit_model(settings_args)
    if model.fit_target != "alt_mc":
        raise RuntimeError(
            f"genconfigalt requires fit.target=alt_mc; got {model.fit_target!r} in {settings}"
        )
    alternative_sources = _alternative_sources(settings_args)
    missing_sources = [str(path) for path in alternative_sources if not path.is_file()]
    if missing_sources and not args.dry_run:
        raise FileNotFoundError(f"Configured alternative-MC source files are missing: {missing_sources}")
    generated_config = resolve_generated_config(settings_args)
    histograms_dir = resolve_histograms_dir(settings_args, must_exist=False)

    genconfig_cmd = ["genconfig", "--settings", str(settings)]
    trex_h_cmd = [args.trex_wrapper, str(generated_config), "h"]
    pseudodata_cmd = [
        "trexpseudodata",
        "--histograms-dir",
        str(histograms_dir),
        "--mode",
        args.pseudodata_mode,
    ]
    if args.force:
        pseudodata_cmd.append("--force")

    trex_wf_cmd = [args.trex_wrapper, str(generated_config), "wf"]

    if args.dry_run:
        print(f"fit name: {tag}")
        for source in alternative_sources:
            print(f"alternative source: {source} exists={source.is_file()}")
        print("genconfig command")
        _run(genconfig_cmd, dry_run=True)
        print("trex-fit h command")
        _run(trex_h_cmd, dry_run=True)
        print("trexpseudodata command")
        _run(pseudodata_cmd, dry_run=True)
        if args.run_wf:
            print("trex-fit wf command")
            _run(trex_wf_cmd, dry_run=True)
        return 0

    if args.debug:
        print(f"INFO: generated_config={generated_config}")
        print(f"INFO: histograms_dir={histograms_dir}")

    _run(genconfig_cmd, dry_run=False)
    generated_config = resolve_generated_config(settings_args)
    if not generated_config.is_file():
        raise RuntimeError(f"genconfig completed but generated config is missing: {generated_config}")
    _run(trex_h_cmd, dry_run=False)
    histograms_dir = resolve_histograms_dir(settings_args, must_exist=True)
    pseudodata_cmd[2] = str(histograms_dir)
    _run(pseudodata_cmd, dry_run=False)
    if args.run_wf:
        _run(trex_wf_cmd, dry_run=False)
    if args.fit_plot:
        _run(trex_wf_cmd, dry_run=False)
        _run(["plotsf", "--settings", str(settings)], dry_run=False)
    return 0
    


if __name__ == "__main__":
    raise SystemExit(main())
