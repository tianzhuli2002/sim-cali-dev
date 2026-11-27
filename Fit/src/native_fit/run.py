"""Fit one settings file into its output_root, without the TREx minimiser.

Usage (from Fit/ after `source setup.sh`):
    python -m native_fit.run --settings settings/data/combined.ini [--ncpu 1] [--output-root DIR]
    The fit is written to the settings' [paths].output_root (or --output-root), as for genconfig.

Stages (each is skipped when its marker <output_root>/logs/<stage>.ok exists, so an interrupted fit resumes):
    genconfig    configs/<generated config>
    histograms   TREx h
    pseudodata   alt_mc only: Asimov pseudo-data of the alternative samples (root_tools.trex_pseudodata)
    workspace    TREx w, then the pseudo-data/workspace validation (alt_mc)
    clone        exact clone fit and profile covariance (native_fit.clone_fit)
    native       native RooFit/Minuit2 refit from the clone optimum (native_fit.native_refit)
    accept       accepted result in the TREx format + configs/ACCEPTED_RESULT (native_fit.accept)
Logs: <output_root>/logs/<stage>.log. Plotting is separate (plotsf --settings ...).
"""
from __future__ import annotations

import argparse
import datetime
import fcntl
import subprocess
import sys
from pathlib import Path

from config_tools import fit_paths, settings as settings_module

FIT = fit_paths.FIT_ROOT


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    settings_module.add_arguments(parser)
    parser.add_argument("--ncpu", type=int, default=1, help="RooFit NumCPU of the native refit (validated with 1)")
    ns = parser.parse_args(argv)
    args = settings_module.from_arguments(ns)
    settings = args.settings_file
    root = Path(args.output_root)
    if args.fit_target not in ("alt_mc", "data"):
        raise SystemExit(f"fit target {args.fit_target!r}: only alt_mc and data are maintained")
    if args.mcstat_threshold != 0:
        raise SystemExit(f"[fit] mcstat_threshold = {args.mcstat_threshold:g}: the native fit needs every MC-stat gamma "
                         "floating; set mcstat_threshold = 0")
    config = Path(fit_paths.resolve_generated_config(args))
    job = Path(fit_paths.resolve_trex_output_dir(args))
    workspace = Path(fit_paths.resolve_workspace_file(args))
    logs = root / "logs"
    trex = str(FIT / "trex-fit.sh")
    py = sys.executable

    generate = [py, "-m", "config_tools.generate_config", "--settings", settings, "--output-root", str(root)]
    if ns.postprocess_root:
        generate += ["--postprocess-root", args.postprocess_root]
    stages = [("genconfig", [generate], FIT)]
    stages.append(("histograms", [[trex, str(config), "h"]], job.parent))
    if args.fit_target == "alt_mc":
        stages.append(("pseudodata", [[py, "-m", "root_tools.trex_pseudodata", "--histograms-dir", str(job / "Histograms"),
                                       "--config", str(config), "--mode", "asimov"]], job.parent))
    workspace_steps = [[trex, str(config), "w"]]
    if args.fit_target == "alt_mc":
        workspace_steps.append([py, "-m", "root_tools.trex_pseudodata", "--validate-only", "--validate-xml", str(job / "RooStats"),
                                "--xml-base-dir", str(FIT), "--workspace", str(workspace)])
    stages.append(("workspace", workspace_steps, job.parent))
    stages.append(("clone", [[py, "-u", "-m", "native_fit.clone_fit", str(job), str(workspace), str(config)]], FIT))
    stages.append(("native", [[py, "-u", "-m", "native_fit.native_refit", str(workspace), str(config), "initial",
                               str(ns.ncpu), str(job / "NativeRefit" / "native_refit"), str(job / "NativeRefit" / "clone_start.npz")]], FIT))
    stages.append(("accept", [[py, "-m", "native_fit.accept", str(job), str(root)]], FIT))

    logs.mkdir(parents=True, exist_ok=True)
    lock = open(logs / ".lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise SystemExit(f"another native_fit.run holds {logs / '.lock'}; two runs of one fit would overwrite each other")
    if (logs / "genconfig.ok").exists():
        from config_tools.trex_config import build_config

        if not config.is_file():
            raise SystemExit(f"completed generation marker exists, but the requested config is missing: {config}")
        requested_config, _ = build_config(args)
        if config.read_text() != requested_config:
            raise SystemExit(f"existing config differs from these settings or inputs: {config}; use a new output root")
        if (logs / "workspace.ok").exists() and not workspace.is_file():
            raise SystemExit(f"completed workspace marker exists, but the workspace is missing: {workspace}")
        if (logs / "accept.ok").exists():
            result = fit_paths.resolve_fit_result_file(args)
            published = (result, result.with_suffix(".root"), job / "CorrelationMatrix.yaml",
                         root / "configs" / "ACCEPTED_RESULT")
            missing = [str(path) for path in published if not path.is_file()]
            if missing:
                raise SystemExit("accepted-result products missing: " + ", ".join(missing))
    for name, commands, cwd in stages:
        marker = logs / f"{name}.ok"
        if marker.exists():
            print(f"[{name}] done {marker.read_text().strip()}", flush=True)
            continue
        Path(cwd).mkdir(parents=True, exist_ok=True)
        logs.mkdir(parents=True, exist_ok=True)
        log = logs / f"{name}.log"
        print(f"[{name}] running, log {log}", flush=True)
        with open(log, "a") as handle:
            for command in commands:
                handle.write(f"\n$ {' '.join(command)}   (cwd {cwd}, {datetime.datetime.now().isoformat(timespec='seconds')})\n")
                handle.flush()
                rc = subprocess.run(command, cwd=cwd, stdout=handle, stderr=subprocess.STDOUT).returncode
                if rc:
                    print(f"[{name}] FAILED rc {rc}; see {log}", flush=True)
                    return 1
        marker.write_text(datetime.datetime.now().isoformat(timespec="seconds") + "\n")
    print(f"fit complete: {root}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
