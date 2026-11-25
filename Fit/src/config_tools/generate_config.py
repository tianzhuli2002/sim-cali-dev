"""genconfig: write the TRExFitter configuration of one fit settings file."""

from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
import uuid
from pathlib import Path

from . import fit_paths, settings as settings_module
from .settings import SettingsError

FIT_DIR = fit_paths.FIT_ROOT


def main(argv=None) -> int:
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__))
    parser.add_argument("--explain", action="store_true", help="describe the resolved model; reads no ROOT input")
    parser.add_argument("--dry-run", action="store_true", help="check the settings and the input files only")
    parser.add_argument("--fit-plot", action="store_true",
                        help="then run TREx h, w, f and plotsf (the conventional TREx minimiser)")
    cli = parser.parse_args(argv)
    try:
        settings = settings_module.from_arguments(cli)
        print(f"Fit: {settings.fit_name} ({settings.topology}, target {settings.fit_target})")
        print(f"Config: {fit_paths.resolve_generated_config(settings)}")
        print(f"Output: {fit_paths.resolve_trex_output_dir(settings)}")
        if cli.explain:
            from .explain import explain_text
            print("\n" + explain_text(settings))
            return 0
        require_input_files(settings)
        if cli.dry_run:
            from .efficiency import Histograms, check_mapping_provenance
            if any(s and (s.mapped_nominal or s.mapped_alternative) for s in (settings.ttbar, settings.zll)):
                histograms = Histograms(settings.split_dir)
                try:
                    check_mapping_provenance(settings, histograms)
                finally:
                    histograms.close()
            return 0
        refuse_existing_fit(settings)
        config = write_config(settings)
        if cli.fit_plot:
            run_fit_plot(settings, config)
        return 0
    except (SettingsError, ValueError, FileNotFoundError, FileExistsError, RuntimeError,
            subprocess.CalledProcessError) as error:
        if cli.verbose:
            raise
        print(f"ERROR: {error}", file=sys.stderr)
        return 2


def require_input_files(settings):
    """Every ROOT file of the fit exists; a missing mapped source names the command that prepares it."""
    from .model import build_model

    files = sorted({stem for sample in build_model(settings).samples for stem in sample.files})
    missing = [stem for stem in files if not (Path(settings.split_dir) / f"{stem}.root").is_file()]
    if not missing:
        return
    message = f"{len(missing)} input file(s) missing in {settings.split_dir}:\n  " + "\n  ".join(
        f"{stem}.root" for stem in missing)
    for sources in (settings.ttbar, settings.zll):
        if not sources:
            continue
        for mapping in (sources.mapped_nominal, sources.mapped_alternative):
            if mapping and settings.stem(mapping.stem) in missing:
                message += ("\nPrepare this mapped product from its owners in the same splitByPt/ "
                            "(run from the repository root):\n  "
                            + shlex.join(mapping.command(settings.run_period, settings.postprocess_root)))
    raise FileNotFoundError(message)


def refuse_existing_fit(settings):
    """Do not regenerate the config of a TREx job that already holds a workspace or a fit result."""
    existing = [p for p in (fit_paths.resolve_workspace_file(settings), fit_paths.resolve_fit_result_file(settings))
                if p.exists()]
    if existing:
        raise FileExistsError("refusing to regenerate the config of an existing fit:\n  "
                              + "\n  ".join(map(str, existing))
                              + "\nGive a new or repeated fit its own output_root (or --output-root).")


def write_config(settings) -> Path:
    from .trex_config import build_config

    text, summary = build_config(settings)
    path = fit_paths.resolve_generated_config(settings)
    path.parent.mkdir(parents=True, exist_ok=True)
    staged = path.with_name(f".{path.name}.{uuid.uuid4().hex}")
    staged.write_text(text)
    os.replace(staged, path)
    print(f"Model: {summary['regions']} regions, {summary['samples']} samples, {summary['norm_factors']} NormFactors")
    print(f"Inputs: {summary['histograms']} histogram references checked")
    print(f"Wrote {path}")
    return path


def run_fit_plot(settings, config: Path):
    """The conventional TREx route: histograms, (alt_mc: rounded pseudo-data), workspace, fit, then plotsf."""
    output = fit_paths.resolve_trex_output_dir(settings)
    output.mkdir(parents=True, exist_ok=True)
    trex = lambda step: ([str(FIT_DIR / "trex-fit.sh"), str(config), step], output)
    commands = [trex("hwf")]
    if settings.fit_target == "alt_mc":
        commands = [trex("h"),
                    ([sys.executable, "-m", "root_tools.trex_pseudodata", "--histograms-dir",
                      str(fit_paths.resolve_histograms_dir(settings)), "--config", str(config), "--mode", "round"],
                     output),
                    trex("w"),
                    ([sys.executable, "-m", "root_tools.trex_pseudodata", "--validate-only", "--validate-xml",
                      str(fit_paths.resolve_roostats_dir(settings)), "--xml-base-dir", str(FIT_DIR), "--workspace",
                      str(fit_paths.resolve_workspace_file(settings))], output),
                    trex("f")]
    commands.append(([sys.executable, "-m", "plot_tools.all_in_one_scale_factor", "--settings",
                      settings.settings_file, "--postprocess-root", settings.postprocess_root, "--output-root",
                      settings.output_root], FIT_DIR))
    for command, cwd in commands:
        print(f"$ {shlex.join(command)}", flush=True)
        subprocess.run(command, check=True, cwd=cwd)


if __name__ == "__main__":
    raise SystemExit(main())
