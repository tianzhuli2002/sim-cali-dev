"""Run the standard single-fit plotting diagnostics with one command."""

from __future__ import annotations

import argparse
import shlex
import subprocess
import sys
from pathlib import Path

from config_tools import arguments_utils


def _settings_args(settings: str):
    parser = arguments_utils.parser_arguments()
    namespace = parser.parse_args(["--settings", settings])
    return arguments_utils.args_from_config(namespace, parser)


def build_commands(
    settings: str,
    *,
    formats: str | None = None,
    corr_profile: str | None = None,
    nf_plot_types: str = "default",
    corr_plots: str | None = None,
    skip_sf: bool,
    skip_nftruth: bool,
    skip_corr: bool,
) -> list[tuple[str, list[str]]]:
    # corr_plots is retained for callers of the first workflow version.
    if corr_plots not in (None, "default"):
        corr_profile = "full"
    args = _settings_args(settings)
    formats = formats or ",".join(args.output_formats)
    corr_profile = corr_profile or args.correlation_profile
    commands = []
    if not skip_sf:
        commands.append(("plotsf", [sys.executable, "-m", "plot_tools.all_in_one_scale_factor", "--settings", settings]))
    if not skip_nftruth and args.fit_target == "alt_mc":
        commands.append(("plotnftruth", [sys.executable, "-m", "plot_tools.normfactor_truth", "--settings", settings, "--formats", formats, "--plot-types", nf_plot_types]))
    elif not skip_nftruth:
        print(f"Skipping plotnftruth: fit.target={args.fit_target!r}; native NF truth closure is defined only for alt_mc fits.")
    if not skip_corr:
        commands.append(("plotcorr", [sys.executable, "-m", "plot_tools.correlation", "--settings", settings, "--formats", formats, "--profile", corr_profile]))
    return commands


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", required=True)
    parser.add_argument("--formats", default=None, help="Override [plotting].formats")
    parser.add_argument("--corr-profile", choices=("compact", "standard", "full"), default=None, help="Override [plotting].correlation_profile")
    parser.add_argument("--nf-plot-types", default=None, help="Override [plotting] NF truth suite")
    parser.add_argument("--skip-sf", action="store_true")
    parser.add_argument("--skip-nftruth", action="store_true")
    parser.add_argument("--skip-corr", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    namespace = parser.parse_args(argv)
    settings = str(Path(namespace.settings).expanduser().resolve())
    if not Path(settings).is_file():
        raise FileNotFoundError(f"Settings file does not exist: {settings}")
    commands = build_commands(
        settings,
        formats=namespace.formats,
        corr_profile=namespace.corr_profile,
        nf_plot_types=namespace.nf_plot_types or "default",
        skip_sf=namespace.skip_sf,
        skip_nftruth=namespace.skip_nftruth,
        skip_corr=namespace.skip_corr,
    )
    if not commands:
        raise ValueError("All diagnostic stages were disabled")
    for label, command in commands:
        print(f"\n[{label}] {shlex.join(command)}", flush=True)
        if not namespace.dry_run:
            subprocess.run(command, check=True)
    print("\nDiagnostic plotting completed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
