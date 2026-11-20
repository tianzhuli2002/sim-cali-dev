#!/usr/bin/env python3
"""Lightweight alt-MC closure workflow."""

from __future__ import annotations

import argparse
import shlex
import subprocess
import sys
from pathlib import Path

from config_tools import arguments_utils
from config_tools.fit_model import get_fit_model, resolve_source_path
from config_tools.fit_paths import (
    fit_tag,
    input_dir_for_args,
    split_dir_for_args,
    resolve_generated_config,
    resolve_histograms_dir,
    resolve_roostats_dir,
    resolve_trex_output_dir,
    resolve_workspace_file,
)


FIT_DIR = Path(__file__).resolve().parents[2]


def _cmd_text(cmd: list[str]) -> str:
    return " ".join(shlex.quote(str(part)) for part in cmd)


def _run(cmd: list[str], *, dry_run: bool, cwd: Path | None = None) -> None:
    print(_cmd_text(cmd))
    if dry_run:
        return
    subprocess.run(cmd, check=True, cwd=cwd)


def _resolve_trex_wrapper(value: str | None) -> Path:
    """Resolve the wrapper used for every TREx stage.

    The default is anchored to this checkout, not to the caller's cwd.  An
    explicitly supplied wrapper is still accepted for controlled development
    tests, but it must be an executable file; Python never invokes a bare
    ``trex-fitter`` binary or sets up a second ROOT environment.
    """
    wrapper = Path(value).expanduser() if value else FIT_DIR / "trex-fit.sh"
    if not wrapper.is_absolute():
        wrapper = Path.cwd() / wrapper
    wrapper = wrapper.resolve()
    if not wrapper.is_file():
        raise FileNotFoundError(f"TREx wrapper does not exist: {wrapper}")
    if not wrapper.stat().st_mode & 0o111:
        raise PermissionError(f"TREx wrapper is not executable: {wrapper}")
    return wrapper


def _trex_stage_command(wrapper: Path, config: Path, stage: str) -> list[str]:
    """Build one repository-wrapper TREx invocation."""
    if not stage or any(char.isspace() for char in stage):
        raise ValueError(f"Invalid TREx stage argument: {stage!r}")
    return [str(wrapper), str(config), stage]


def _settings_args(settings: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(settings)])
    return arguments_utils.args_from_config(cli, parser)


def _source_pairs(args) -> list[tuple[str, Path, Path, Path, Path]]:
    """Return exact merged and split paths for each enabled source pair."""
    model = get_fit_model(args)
    pairs = []
    for topology, regime in (("ttbar", model.ttbar_sl), ("zll", model.zll)):
        if regime.enabled:
            pairs.append(
                (
                    topology,
                    resolve_source_path(input_dir_for_args(args), getattr(args, "sample_owners", {}).get("zll_yields", regime.nominal_source) if topology == "zll" else regime.nominal_source, args.isRun2),
                    resolve_source_path(input_dir_for_args(args), regime.alternative_source, args.isRun2),
                    resolve_source_path(split_dir_for_args(args), regime.nominal_source, args.isRun2),
                    resolve_source_path(split_dir_for_args(args), regime.alternative_source, args.isRun2),
                )
            )
    return pairs


def _missing_source_files(source_pairs) -> list[Path]:
    """Return missing merged/split inputs without changing their explicit order."""
    return [
        path
        for _, nominal_merged, alternative_merged, nominal_split, alternative_split in source_pairs
        for path in (nominal_merged, alternative_merged, nominal_split, alternative_split)
        if not path.is_file()
    ]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Generate an alt-MC closure config and deterministic pseudo-data.")
    parser.add_argument("--settings", required=True, help="Settings INI file")
    parser.add_argument("--pseudodata-mode", choices=["round", "asimov"], default="round")
    parser.add_argument(
        "--trex-wrapper",
        default=None,
        help="Optional executable wrapper for controlled tests; defaults to Fit/trex-fit.sh",
    )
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
    source_pairs = _source_pairs(settings_args)
    missing_sources = [str(path) for path in _missing_source_files(source_pairs)]
    if missing_sources and not args.dry_run:
        raise FileNotFoundError("Configured source files are missing:\n  " + "\n  ".join(missing_sources))
    generated_config = resolve_generated_config(settings_args)
    trex_wrapper = _resolve_trex_wrapper(args.trex_wrapper)
    histograms_dir = resolve_histograms_dir(settings_args, must_exist=False)
    output_dir = resolve_trex_output_dir(settings_args)
    roostats_dir = resolve_roostats_dir(settings_args)
    workspace = resolve_workspace_file(settings_args)

    genconfig_cmd = [
        sys.executable, "-m", "config_tools.generate_config", "--settings", str(settings)
    ]
    trex_h_cmd = _trex_stage_command(trex_wrapper, generated_config, "h")
    pseudodata_cmd = [
        sys.executable,
        "-m",
        "root_tools.trex_pseudodata",
        "--histograms-dir",
        str(histograms_dir),
        "--config",
        str(generated_config),
        "--mode",
        args.pseudodata_mode,
    ]
    trex_w_cmd = _trex_stage_command(trex_wrapper, generated_config, "w")
    trex_f_cmd = _trex_stage_command(trex_wrapper, generated_config, "f")
    validation_cmd = [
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
    ]

    if args.dry_run:
        print(f"fit name: {tag}")
        print(f"target: {model.fit_target}")
        for topology, nominal_merged, alternative_merged, nominal_split, alternative_split in source_pairs:
            print(f"topology: {topology}")
            print(f"nominal merged source: {nominal_merged} exists={nominal_merged.is_file()}")
            print(f"alternative merged source: {alternative_merged} exists={alternative_merged.is_file()}")
            print(f"nominal split source: {nominal_split} exists={nominal_split.is_file()}")
            print(f"alternative split source: {alternative_split} exists={alternative_split.is_file()}")
        print(f"generated config: {generated_config}")
        print(f"histogram directory: {histograms_dir}")
        print(f"RooStats directory: {roostats_dir}")
        print(f"workspace: {workspace}")
        print("stage order: genconfig -> TREx h -> deterministic pseudo-data -> TREx w -> optional f/d")
        print("genconfig command")
        _run(genconfig_cmd, dry_run=True)
        print("trex-fit h command")
        _run(trex_h_cmd, dry_run=True)
        print("trexpseudodata command")
        _run(pseudodata_cmd, dry_run=True)
        if args.run_wf or args.fit_plot:
            print("trex-fit w command")
            _run(trex_w_cmd, dry_run=True)
            print("pseudo-data XML/workspace validation command")
            _run(validation_cmd, dry_run=True)
            print("trex-fit f command")
            _run(trex_f_cmd, dry_run=True)
        if args.fit_plot:
            _run([
                sys.executable, "-m", "plot_tools.all_in_one_scale_factor",
                "--settings", str(settings),
            ], dry_run=True)
        return 0

    if args.debug:
        print(f"INFO: generated_config={generated_config}")
        print(f"INFO: histograms_dir={histograms_dir}")

    output_dir.mkdir(parents=True, exist_ok=True)
    _run(genconfig_cmd, dry_run=False)
    generated_config = resolve_generated_config(settings_args)
    if not generated_config.is_file():
        raise RuntimeError(f"genconfig completed but generated config is missing: {generated_config}")
    _run(trex_h_cmd, dry_run=False, cwd=output_dir)
    histograms_dir = resolve_histograms_dir(settings_args, must_exist=True)
    pseudodata_cmd[pseudodata_cmd.index("--histograms-dir") + 1] = str(histograms_dir)
    _run(pseudodata_cmd, dry_run=False, cwd=output_dir)
    if args.run_wf or args.fit_plot:
        _run(trex_w_cmd, dry_run=False, cwd=output_dir)
        _run(validation_cmd, dry_run=False, cwd=output_dir)
        _run(trex_f_cmd, dry_run=False, cwd=output_dir)
    if args.fit_plot:
        _run([
            sys.executable, "-m", "plot_tools.all_in_one_scale_factor",
            "--settings", str(settings),
        ], dry_run=False)
    return 0
    





def run_closure(settings, config, *, fit=False, plot=False, pseudodata_mode="round"):
    """Target-aware execution shared by the normal generator and closure diagnostics."""
    if settings.fit_target != "alt_mc":
        raise ValueError("Closure preparation requires target=alt_mc")
    missing = _missing_source_files(_source_pairs(settings))
    if missing:
        raise FileNotFoundError("Configured closure inputs missing: " + ", ".join(map(str, missing)))
    wrapper = _resolve_trex_wrapper(None)
    output = resolve_trex_output_dir(settings)
    output.mkdir(parents=True, exist_ok=True)
    _run(_trex_stage_command(wrapper, Path(config), "h"), dry_run=False, cwd=output)
    _run([sys.executable, "-m", "root_tools.trex_pseudodata", "--histograms-dir",
          str(resolve_histograms_dir(settings, must_exist=True)), "--config", str(config),
          "--mode", pseudodata_mode], dry_run=False, cwd=output)
    if fit:
        _run(_trex_stage_command(wrapper, Path(config), "w"), dry_run=False, cwd=output)
        _run([sys.executable, "-m", "root_tools.trex_pseudodata", "--validate-only",
              "--validate-xml", str(resolve_roostats_dir(settings)), "--xml-base-dir", str(FIT_DIR),
              "--workspace", str(resolve_workspace_file(settings))], dry_run=False, cwd=output)
        _run(_trex_stage_command(wrapper, Path(config), "f"), dry_run=False, cwd=output)
    if plot:
        # `genconfig --fit-plot` stops at the scale-factor plots (the documented fit-and-plot stage); the explicit
        # diagnostics are a separate command: python -m workflow_tools.plot_diagnostics --fit-dir <fit dir>
        _run([sys.executable, "-m", "plot_tools.all_in_one_scale_factor", "--settings", settings.settings_file], dry_run=False, cwd=FIT_DIR)

if __name__ == "__main__":
    raise SystemExit(main())
