"""plotfit: the standard figures of one accepted fit (never refits).

The [plotting] section of the settings selects the tools: plotsf (scale_factors), plotcorr (correlations),
plotnftruth (normalisation_factors) and, per population of the fit, plotdistributions fit with the figure families of
distribution_figures (distributions; default integrated, quality) in <output_root>/plots/distributions/<population>.
The --skip-* options turn a tool off for one run; --formats, --corr-profile and --distribution-figures override the
settings. Each tool can also be run on its own (plotsf --settings S, ...), whatever [plotting] selects."""

from __future__ import annotations

import argparse
import shlex
import subprocess
import sys
import time

from config_tools import settings as settings_module

TOOLS = (       # (tool, [plotting] switch, --skip option)
    ("plotsf", "scale_factors", "skip_sf"),
    ("plotcorr", "correlations", "skip_corr"),
    ("plotnftruth", "normalisation_factors", "skip_nftruth"),
    ("plotdistributions", "distributions", "skip_distributions"),
)


def main(argv=None) -> int:
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__))
    parser.add_argument("--formats", default=None, help="override [plotting] formats")
    parser.add_argument("--corr-profile", choices=("compact", "standard", "full"), default=None,
                        help="override [plotting] correlation_profile")
    parser.add_argument("--distribution-figures", default=None, help="override [plotting] distribution_figures")
    parser.add_argument("--skip-sf", action="store_true")
    parser.add_argument("--skip-corr", action="store_true")
    parser.add_argument("--skip-nftruth", action="store_true")
    parser.add_argument("--skip-distributions", action="store_true")
    parser.add_argument("--dry-run", action="store_true", help="print the resolved commands and run nothing")
    namespace = parser.parse_args(argv)
    settings = settings_module.from_arguments(namespace)
    try:
        settings = settings_module.with_formats(settings, namespace.formats)
        figures = settings.plotting.distribution_figures if namespace.distribution_figures is None else \
            settings_module.parse_figures(namespace.distribution_figures)
    except ValueError as error:
        parser.error(str(error))
    plotting = settings.plotting
    paths = ["--settings", settings.settings_file, "--postprocess-root", settings.postprocess_root,
             "--output-root", settings.output_root] + (["--verbose"] if settings.verbose else [])
    formats = ["--formats", ",".join(plotting.formats)]

    selected = set()
    for tool, switch, skip in TOOLS:
        if not getattr(plotting, switch):
            print(f"[plotfit] {tool}: off ([plotting] {switch} = false)", flush=True)
        elif getattr(namespace, skip):
            print(f"[plotfit] {tool}: off (--{skip.replace('_', '-')})", flush=True)
        else:
            selected.add(tool)

    commands = []           # (label, command): each tool once
    if "plotsf" in selected:
        commands.append(("plotsf", [sys.executable, "-m", "plot_tools.all_in_one_scale_factor", *paths, *formats]))
    if "plotcorr" in selected:
        commands.append(("plotcorr", [sys.executable, "-m", "plot_tools.correlation", *paths, *formats,
                                      "--profile", namespace.corr_profile or plotting.correlation_profile]))
    if "plotnftruth" in selected:
        commands.append(("plotnftruth", [sys.executable, "-m", "plot_tools.normfactor_truth", *paths, *formats]))
    if "plotdistributions" in selected:
        from config_tools.model import build_model

        for family in dict.fromkeys(region.family for region in build_model(settings).regions):
            commands.append((f"plotdistributions {family}",
                             [sys.executable, "-m", "plot_tools.distributions", "fit", *paths, *formats,
                              "--family", family, "--figures", ",".join(figures),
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
