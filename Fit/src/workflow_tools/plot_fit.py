"""plotfit: the standard figures of one accepted fit (never refits): plotsf, plotcorr, plotnftruth and, per population,
the prefit/postfit distributions summed over pT and the native fit quality (plotdistributions fit --figures
integrated,quality) in <output_root>/plots/distributions/. The settings give the fit directory and its inputs."""

from __future__ import annotations

import argparse
import shlex
import subprocess
import sys
import time

from config_tools import settings as settings_module


def main(argv=None) -> int:
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__))
    parser.add_argument("--formats", default=None, help="override [plotting] formats")
    parser.add_argument("--corr-profile", choices=("compact", "standard", "full"), default=None,
                        help="override [plotting] correlation_profile")
    parser.add_argument("--skip-sf", action="store_true")
    parser.add_argument("--skip-corr", action="store_true")
    parser.add_argument("--skip-nftruth", action="store_true")
    parser.add_argument("--skip-distributions", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    namespace = parser.parse_args(argv)
    settings = settings_module.from_arguments(namespace)
    paths = ["--settings", settings.settings_file, "--postprocess-root", settings.postprocess_root,
             "--output-root", settings.output_root] + (["--verbose"] if settings.verbose else [])
    formats = namespace.formats or ",".join(settings.plotting.formats)
    commands = []           # (label, command): each tool once
    if not namespace.skip_sf:
        commands.append(("plotsf", [sys.executable, "-m", "plot_tools.all_in_one_scale_factor", *paths,
                                    "--formats", formats]))
    if not namespace.skip_corr:
        commands.append(("plotcorr", [sys.executable, "-m", "plot_tools.correlation", *paths, "--formats", formats,
                                      "--profile", namespace.corr_profile or settings.plotting.correlation_profile]))
    if not namespace.skip_nftruth:
        commands.append(("plotnftruth", [sys.executable, "-m", "plot_tools.normfactor_truth", *paths,
                                         "--formats", formats]))
    if not namespace.skip_distributions:
        from config_tools.model import build_model

        for family in dict.fromkeys(region.family for region in build_model(settings).regions):
            commands.append((f"plotdistributions {family}",
                             [sys.executable, "-m", "plot_tools.distributions", "fit", *paths, "--family", family,
                              "--figures", "integrated,quality",
                              "--output", f"{settings.output_root}/plots/distributions/{family}"]))
    started = time.monotonic()
    for label, command in commands:
        if namespace.dry_run or settings.verbose:
            print(f"$ {shlex.join(command)}", flush=True)
        if namespace.dry_run:
            continue
        begin = time.monotonic()
        subprocess.run(command, check=True)
        print(f"[plotfit] {label}: {time.monotonic() - begin:.0f} s", flush=True)
    if not namespace.dry_run:
        print(f"[plotfit] Completed in {time.monotonic() - started:.0f} s: {settings.output_root}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
