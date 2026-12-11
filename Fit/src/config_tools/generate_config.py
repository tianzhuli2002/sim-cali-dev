"""genconfig: write the TRExFitter configuration of one fit settings file."""

from __future__ import annotations

import argparse
import os
import shlex
import sys
import uuid
from pathlib import Path

from . import fit_paths, settings as settings_module
from .settings import SettingsError


def main(argv=None) -> int:
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__))
    parser.add_argument("--explain", action="store_true", help="describe the resolved model; reads no ROOT input")
    parser.add_argument("--dry-run", action="store_true", help="check the settings and the input files only")
    parser.add_argument("--fit-plot", action="store_true",
                        help="then run the fit (runfit) and, if it is accepted, the standard fit plots (plotfit)")
    cli = parser.parse_args(argv)
    if cli.fit_plot:
        if cli.explain or cli.dry_run:
            parser.error("--fit-plot cannot be combined with --explain or --dry-run")
        return fit_and_plot(cli)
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
        write_config(settings)
        return 0
    except (SettingsError, ValueError, FileNotFoundError, FileExistsError, RuntimeError) as error:
        if cli.verbose:
            raise
        print(f"ERROR: {error}", file=sys.stderr)
        return 2


def fit_and_plot(cli) -> int:
    """runfit with the same settings and paths (it generates the config as its first stage), then plotfit.
    A fit that fails or is not accepted stops here (runfit exits with the reason; its logs stay in <output_root>/logs)."""
    from workflow_tools import plot_fit, run_fit

    paths = ["--settings", cli.settings_file]
    for option, value in (("--postprocess-root", cli.postprocess_root), ("--output-root", cli.output_root)):
        if value:
            paths += [option, value]
    status = run_fit.main(paths)
    if status:
        return status
    return plot_fit.main(paths)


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


if __name__ == "__main__":
    raise SystemExit(main())
