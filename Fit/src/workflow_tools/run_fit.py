"""Run one fit with ordinary TRExFitter, from its settings file.

Usage (from Fit/ after `source setup.sh`):
    runfit --settings settings/data/combined/PP8_Sh/combined.ini [--postprocess-root DIR] [--output-root DIR]
    runfit --settings ... --fitter native      # research cross-check: exact clone + native RooFit refit

The fit is written to the settings' [paths].output_root (or --output-root), as for genconfig. Every stage runs one
ordinary command and is skipped when its marker <output_root>/logs/<stage>.ok exists, so an interrupted fit resumes:
    genconfig    genconfig --settings S                     -> configs/config_<tag>.config, configs/settings.ini
    histograms   trex-fit.sh CONFIG h
    pseudodata   alt_mc only: trexpseudodata --mode asimov   (Asimov of the alternative samples, before w)
    workspace    trex-fit.sh CONFIG w (alt_mc: then trexpseudodata --validate-only)
    fit          trex-fit.sh CONFIG f. TREx writes no result when Minuit finds no minimum from its default start
                 (the large combined likelihood: EDM stays above 1e-4); the stage then fits with the MC-stat gammas
                 frozen (StatOnly=TRUE), keeps that result as Fits/<tag>_seed.{root,txt}, and repeats the full fit
                 from it (FitResultsRootFile).
    polish       when the fit result has EDM > 1e-5, it is kept as Fits/<tag>_start.{root,txt} and the fit is repeated
                 once from it, so that HESSE runs at a well-converged point (at EDM ~1e-4 single SF correlations of
                 the combined likelihood differ by up to 0.18 from those at the minimum).
    check        the TREx acceptance rule (status 0/1, EDM <= 1e-4), a full covariance (covQual 3), finite values
                 and errors, no SF/NF/response factor at a bound, exactly the config's free NormFactors floating and
                 (mcstat_threshold = 0) floating gammas; writes configs/ACCEPTED_RESULT
                 ('trex-output/<tag>/Fits/<tag>.root trex') and configs/ACCEPTANCE.json (summary, config and
                 settings sha256).
    profile      with --profile-covariance: native_fit.profile_covariance writes Fits/<tag>_profile_covariance.json,
                 the exact-clone profile covariance of the non-gamma parameters at the TREx minimum (plots use it with
                 [plotting] covariance = auto or profile; prediction bands keep the full TREx covariance).
With --fitter native the fit and check stages are replaced by clone, native and accept (native_fit.*), which write
the accepted result in the TREx format. Logs: <output_root>/logs/<stage>.log. Plotting is separate (plotsf ...).
"""
from __future__ import annotations

import argparse
import datetime
import fcntl
import shutil
import subprocess
import sys
from pathlib import Path

from config_tools import fit_paths, settings as settings_module

FIT = fit_paths.FIT_ROOT


def result_edm(result: Path) -> float:
    import ROOT

    handle = ROOT.TFile.Open(str(result))
    (r,) = [handle.Get(k.GetName()) for k in handle.GetListOfKeys() if k.GetClassName() == "RooFitResult"]
    edm = r.edm()
    handle.Close()
    return edm


def free_normfactors(config: Path) -> set[str]:
    """NormFactors of the generated config that the fit must float (neither Constant nor an Expression)."""
    free = set()
    for block in config.read_text().split("\nNormFactor: ")[1:]:
        name, *rest = block.split("\n")
        body = []
        for line in rest:
            if line and not line[0].isspace():
                break
            body.append(line.strip())
        if "Constant: TRUE" not in body and not any(line.startswith("Expression:") for line in body):
            free.add(name.strip())
    return free


def check_trex_result(result: Path, marker: Path, config: Path, settings_file: str, all_gammas: bool) -> str:
    """Accept a TREx fit result; write configs/ACCEPTED_RESULT and configs/ACCEPTANCE.json.

    Accepted: the TREx rule (Minuit status 0/1, EDM <= 1e-4), a full covariance (covQual 3), finite values and
    positive errors, no SF/NF/response factor at a bound, exactly the free NormFactors of the config floating (nothing left
    frozen by a seed fit) and, with mcstat_threshold = 0, floating MC-stat gammas."""
    import hashlib
    import json
    import math
    import ROOT

    handle = ROOT.TFile.Open(str(result))
    if not handle or handle.IsZombie():
        raise SystemExit(f"no TREx fit result {result}")
    fits = [handle.Get(k.GetName()) for k in handle.GetListOfKeys() if k.GetClassName() == "RooFitResult"]
    if len(fits) != 1:
        raise SystemExit(f"{result}: expected one RooFitResult, found {len(fits)}")
    r = fits[0]
    status, covqual, edm, min_nll = r.status(), r.covQual(), r.edm(), r.minNll()
    summary = f"status {status} covQual {covqual} EDM {edm:.3g} minNLL {min_nll:.6f}"
    floating = {p.GetName(): (p.getVal(), p.getError(), p.getMin(), p.getMax()) for p in r.floatParsFinal()}
    handle.Close()
    problems = []
    if status not in (0, 1) or not 0 <= edm <= 1e-4 or covqual != 3:
        problems.append(summary)
    bad = sorted(n for n, (v, e, _, _) in floating.items() if not (math.isfinite(v) and math.isfinite(e) and e > 0))
    if bad:
        problems.append(f"non-finite value or error: {', '.join(bad[:5])}")
    at_bound = sorted(n for n, (v, _, lo, hi) in floating.items() if min(v - lo, hi - v) < 1e-4 * (hi - lo))
    # A SF, NF or response factor at its bound is no minimum of the likelihood; MC-stat gammas at 0 (bins without
    # observed events) or at 1 + 5 sigma_MC (HistFactory range) are recorded in ACCEPTANCE.json.
    gamma_at_bound = [n for n in at_bound if n.startswith("gamma_")]
    factor_at_bound = [n for n in at_bound if not n.startswith("gamma_")]
    if factor_at_bound:
        problems.append(f"at a parameter bound: {', '.join(factor_at_bound[:5])}")
    expected = free_normfactors(config)
    normfactors = {n for n in floating if not n.startswith("gamma_")}
    if normfactors != expected:
        problems.append(f"floating NormFactors differ from the config: missing {sorted(expected - normfactors)[:5]}, "
                        f"unexpected {sorted(normfactors - expected)[:5]}")
    gammas = len(floating) - len(normfactors)
    if all_gammas and not gammas:
        problems.append("no floating MC-stat gamma")
    if problems:
        raise SystemExit(f"TREx fit not accepted ({'; '.join(problems)}): {result}")
    tag = result.stem
    sha = lambda path: hashlib.sha256(Path(path).read_bytes()).hexdigest()
    (marker.parent / "ACCEPTANCE.json").write_text(json.dumps({
        "result": f"trex-output/{tag}/Fits/{tag}.root", "method": "trex", "status": status, "covqual": covqual,
        "edm": edm, "min_nll": min_nll, "floating_normfactors": len(normfactors), "floating_gammas": gammas,
        "gammas_at_bound": gamma_at_bound,
        "config_sha256": sha(config), "settings_sha256": sha(settings_file)}, indent=2) + "\n")
    marker.write_text(f"trex-output/{tag}/Fits/{tag}.root trex\n")
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    settings_module.add_arguments(parser)
    parser.add_argument("--fitter", choices=("trex", "native"), default="trex",
                        help="trex (default): TRExFitter f; native: exact clone and native RooFit refit (research)")
    parser.add_argument("--ncpu", type=int, default=1, help="RooFit NumCPU of the native refit (validated with 1)")
    parser.add_argument("--profile-covariance", action="store_true",
                        help="after the check, write the exact-clone profile covariance of the SF/NF parameters "
                             "(native_fit.profile_covariance), used by the plots with [plotting] covariance = auto")
    ns = parser.parse_args(argv)
    args = settings_module.from_arguments(ns)
    settings = args.settings_file
    root = Path(args.output_root)
    if args.fit_target not in ("alt_mc", "data"):
        raise SystemExit(f"fit target {args.fit_target!r}: only alt_mc and data are maintained")
    if ns.fitter == "native" and args.mcstat_threshold != 0:
        raise SystemExit(f"[fit] mcstat_threshold = {args.mcstat_threshold:g}: the native fit needs every MC-stat gamma "
                         "floating; set mcstat_threshold = 0 or use the default TRExFitter fit")
    config = Path(fit_paths.resolve_generated_config(args))
    job = Path(fit_paths.resolve_trex_output_dir(args))
    workspace = Path(fit_paths.resolve_workspace_file(args))
    result = fit_paths.resolve_fit_result_file(args).with_suffix(".root")
    marker = root / "configs" / "ACCEPTED_RESULT"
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
        workspace_steps.append([py, "-m", "root_tools.trex_pseudodata", "--validate-only", "--mode", "asimov",
                                "--validate-xml", str(job / "RooStats"),
                                "--xml-base-dir", str(FIT), "--workspace", str(workspace)])
    stages.append(("workspace", workspace_steps, job.parent))
    if ns.fitter == "trex":
        stages.append(("fit", "trex-fit", job.parent))
        stages.append(("polish", "trex-polish", job.parent))
        stages.append(("check", "trex-check", FIT))
        if ns.profile_covariance:
            profile = [py, "-m", "native_fit.profile_covariance", "--settings", settings, "--output-root", str(root)]
            if ns.postprocess_root:
                profile += ["--postprocess-root", args.postprocess_root]
            stages.append(("profile", [profile], FIT))
    else:
        stages.append(("clone", [[py, "-u", "-m", "native_fit.clone_fit", str(job), str(workspace), str(config)]], FIT))
        stages.append(("native", [[py, "-u", "-m", "native_fit.native_refit", str(workspace), str(config), "initial",
                                   str(ns.ncpu), str(job / "NativeRefit" / "native_refit"),
                                   str(job / "NativeRefit" / "clone_start.npz")]], FIT))
        stages.append(("accept", [[py, "-m", "native_fit.accept", str(job), str(root)]], FIT))

    logs.mkdir(parents=True, exist_ok=True)
    lock = open(logs / ".lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise SystemExit(f"another run of this fit holds {logs / '.lock'}; two runs of one fit would overwrite each other")
    revision = logs / "REVISION"
    if not revision.exists():
        git = lambda *a: subprocess.run(["git", "-C", str(FIT), *a], capture_output=True, text=True).stdout.strip()
        dirty = " (uncommitted changes: " + git("status", "--porcelain", "--untracked-files=no").replace("\n", "; ") + ")" \
            if git("status", "--porcelain", "--untracked-files=no") else ""
        revision.write_text(f"{git('rev-parse', 'HEAD')}{dirty}\n")
    done = {path.stem for path in logs.glob("*.ok")}
    other = ({"clone", "native", "accept"} if ns.fitter == "trex" else {"fit", "polish", "check"}) & done
    if other:
        raise SystemExit(f"{root} was fitted with the other fitter ({', '.join(sorted(other))} done); "
                         "use a new output root for a cross-check")
    if "genconfig" in done:
        from config_tools.trex_config import build_config

        if not config.is_file():
            raise SystemExit(f"completed generation marker exists, but the requested config is missing: {config}")
        requested_config, _ = build_config(args)
        if config.read_text() != requested_config:
            raise SystemExit(f"existing config differs from these settings or inputs: {config}; use a new output root")
        if "workspace" in done and not workspace.is_file():
            raise SystemExit(f"completed workspace marker exists, but the workspace is missing: {workspace}")
        if {"check", "accept"} & done:
            published = (result, result.with_suffix(".txt"), marker)
            missing = [str(path) for path in published if not path.is_file()]
            if missing:
                raise SystemExit("accepted-result products missing: " + ", ".join(missing))

    def run(handle, command, cwd):
        handle.write(f"\n$ {' '.join(command)}   (cwd {cwd}, {datetime.datetime.now().isoformat(timespec='seconds')})\n")
        handle.flush()
        return subprocess.run(command, cwd=cwd, stdout=handle, stderr=subprocess.STDOUT).returncode

    for name, commands, cwd in stages:
        stage_marker = logs / f"{name}.ok"
        if stage_marker.exists():
            print(f"[{name}] done {stage_marker.read_text().strip()}", flush=True)
            continue
        Path(cwd).mkdir(parents=True, exist_ok=True)
        log = logs / f"{name}.log"
        print(f"[{name}] running, log {log}", flush=True)
        with open(log, "a") as handle:
            if commands == "trex-fit":
                if result.exists():
                    raise SystemExit(f"{result} exists before the fit stage; use a new output root")
                if run(handle, [trex, str(config), "f"], cwd) or not result.exists():
                    # No TREx minimum from the default start: seed with the gamma-frozen fit, then refit fully.
                    seed = result.with_name(f"{result.stem}_seed.root")
                    if run(handle, [trex, str(config), "f", "StatOnly=TRUE"], cwd) or not result.exists():
                        print(f"[{name}] FAILED: no TREx result, also with the gamma-frozen seed; see {log}", flush=True)
                        return 1
                    shutil.move(result, seed)
                    shutil.move(result.with_suffix(".txt"), seed.with_suffix(".txt"))
                    handle.write(f"\nseed: gamma-frozen fit kept as {seed}\n")
                    if run(handle, [trex, str(config), "f", f"FitResultsRootFile={seed}"], cwd) or not result.exists():
                        print(f"[{name}] FAILED: no TREx result from the seeded fit; see {log}", flush=True)
                        return 1
            elif commands == "trex-polish":
                edm = result_edm(result)
                if edm > 1e-5:
                    start = result.with_name(f"{result.stem}_start.root")
                    if start.exists():
                        raise SystemExit(f"{start} exists; the polish stage runs once")
                    shutil.move(result, start)
                    shutil.move(result.with_suffix(".txt"), start.with_suffix(".txt"))
                    handle.write(f"\nEDM {edm:.3g} > 1e-5: fit result kept as {start}, refit from it\n")
                    if run(handle, [trex, str(config), "f", f"FitResultsRootFile={start}"], cwd) or not result.exists():
                        print(f"[{name}] FAILED: no TREx result from the polishing fit; see {log}", flush=True)
                        return 1
                else:
                    handle.write(f"\nEDM {edm:.3g} <= 1e-5: no refit\n")
            elif commands == "trex-check":
                try:
                    handle.write(check_trex_result(result, marker, config, settings, args.mcstat_threshold == 0)
                                 + "\n")
                except SystemExit as error:
                    handle.write(f"{error}\n")
                    print(f"[{name}] FAILED: {error}", flush=True)
                    return 1
            else:
                for command in commands:
                    rc = run(handle, command, cwd)
                    if rc:
                        print(f"[{name}] FAILED rc {rc}; see {log}", flush=True)
                        return 1
        if name == "genconfig":
            # The exact settings next to the generated config they produced.
            shutil.copyfile(settings, root / "configs" / "settings.ini")
        stage_marker.write_text(datetime.datetime.now().isoformat(timespec="seconds") + "\n")
    print(f"fit complete: {root}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
