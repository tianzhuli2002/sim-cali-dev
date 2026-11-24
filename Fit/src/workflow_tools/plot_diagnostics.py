"""Run the standard plots of one fit: plotsf, plotcorr and plotnftruth."""

from __future__ import annotations

import argparse
import shlex
import subprocess
import sys

from config_tools import settings as settings_module


def main(argv=None) -> int:
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__))
    parser.add_argument("--formats", default=None, help="override [plotting] formats")
    parser.add_argument("--corr-profile", choices=("compact", "standard", "full"), default=None,
                        help="override [plotting] correlation_profile")
    parser.add_argument("--skip-sf", action="store_true")
    parser.add_argument("--skip-corr", action="store_true")
    parser.add_argument("--skip-nftruth", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    namespace = parser.parse_args(argv)
    settings = settings_module.from_arguments(namespace)
    paths = ["--settings", settings.settings_file, "--postprocess-root", settings.postprocess_root,
             "--output-root", settings.output_root]
    formats = namespace.formats or ",".join(settings.plotting.formats)
    commands = []
    if not namespace.skip_sf:
        commands.append([sys.executable, "-m", "plot_tools.all_in_one_scale_factor", *paths, "--formats", formats])
    if not namespace.skip_corr:
        commands.append([sys.executable, "-m", "plot_tools.correlation", *paths,
                         "--formats", formats,
                         "--profile", namespace.corr_profile or settings.plotting.correlation_profile])
    if not namespace.skip_nftruth:
        commands.append([sys.executable, "-m", "plot_tools.normfactor_truth", *paths,
                         "--formats", formats])
    for command in commands:
        print(f"$ {shlex.join(command)}", flush=True)
        if not namespace.dry_run:
            subprocess.run(command, check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
