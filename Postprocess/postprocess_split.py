from __future__ import annotations

import json
import multiprocessing as mp
import os
import shutil
from pathlib import Path
import tempfile
import time
import traceback
from typing import Any

from postprocess_context import ConfigError, PostprocessContext, PtScheme
from selection_catalogue import require_zll_pcbt_interval, score_threshold_token


SPLIT_CATALOGUE = {
    "ttbar": (
        {
            "name": "w_pt",
            "parent": "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt",
            "observable": "average_SV_mass_Wjets_HyPER",
            "projection": "two_jet_pt",
        },
        {
            "name": "blep_pt",
            "parent": "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt",
            "observable": "jet_bLep_SV_mass",
            "projection": "pt",
        },
        {
            "name": "m_lb",
            "parent": "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_probe_HyPER_m_lb",
            "observable": "jet_bLep_SV_mass",
            "bins_key": "m_lb",
            "output_split": "mLB",
            "region": "",
            "projection": "pt_and_variable",
        },
        {
            "name": "electron_gn2",
            "parent": "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_probe_HyPER_GN2_b_discriminant",
            "observable": "jet_bLep_SV_mass",
            "bins_key": "electron_gn2",
            "output_split": "GN2",
            "region": "Electron_basic_final_HyPER_B_passPCBTWP100",
            "projection": "pt_and_variable",
        },
        {
            "name": "w1_gn2",
            "parent": "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt_vs_probe_W1_HyPER_GN2",
            "observable": "average_SV_mass_Wjets_HyPER",
            "bins_key": "w_probe_gn2",
            "output_split": "GN2",
            "region": "PCBTWP65_PCBTWP",
            "projection": "two_jet_pt_and_variable",
        },
        {
            "name": "w2_gn2",
            "parent": "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt_vs_probe_W2_HyPER_GN2",
            "observable": "average_SV_mass_Wjets_HyPER",
            "bins_key": "w_probe_gn2",
            "output_split": "GN2",
            "region": "_PCBTWP65",
            "projection": "two_jet_pt_and_variable",
        },
    ),
    "zll": (
        {
            "name": "jet_pt",
            "parent": "jet1_SV_mass_vs_jet1_pt_",
            "observable": "jet1_SV_mass",
            "projection": "zll_pt",
        },
        {
            "name": "gn2_wp65",
            "parent": "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2v01_score",
            "observable": "jet1_SV_mass",
            "bins_key": "gn2_wp65",
            "output_split": "GN2",
            "region": "GN2v01_passPCBTWP65",
            "projection": "pt_and_variable",
        },
        {
            "name": "gn2flip_wp65",
            "parent": "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2Flip_score",
            "observable": "jet1_SV_mass",
            "bins_key": "gn2_wp65",
            "output_split": "GN2Flip",
            "region": "GN2Flip_passPCBTWP65",
            "projection": "pt_and_variable",
        },
        {
            "name": "mzj_gn2",
            "parent": "jet1_SV_mass_vs_jet1_pt_vs_mZjet1",
            "observable": "jet1_SV_mass",
            "bins_key": "mzj",
            "output_split": "MZJ",
            "region": "GN2v01_passPCBTWP100",
            "projection": "pt_and_variable",
        },
        {
            "name": "mzj_gn2flip",
            "parent": "jet1_SV_mass_vs_jet1_pt_vs_mZjet1",
            "observable": "jet1_SV_mass",
            "bins_key": "mzj",
            "output_split": "MZJ",
            "region": "GN2Flip_passPCBTWP100",
            "projection": "pt_and_variable",
        },
        {
            "name": "gn2_wp100",
            "parent": "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2v01_score",
            "observable": "jet1_SV_mass",
            "bins_key": "gn2_wp100",
            "output_split": "GN2",
            "region": "GN2v01_passPCBTWP100",
            "projection": "pt_and_variable",
        },
        {
            "name": "gn2flip_wp100",
            "parent": "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2Flip_score",
            "observable": "jet1_SV_mass",
            "bins_key": "gn2_wp100",
            "output_split": "GN2Flip",
            "region": "GN2Flip_passPCBTWP100",
            "projection": "pt_and_variable",
        },
    ),
}





def _float_vector(ROOT, values):
    vector = ROOT.std.vector("float")()
    for value in values:
        vector.push_back(value)
    return vector


def _split_bins(ROOT, definitions):
    result = ROOT.std.vector("SplitBin")()
    for low, high, label, include_overflow in definitions:
        item = ROOT.SplitBin()
        item.low, item.high, item.label, item.includeOverflow = low, high, label, include_overflow
        result.push_back(item)
    return result


def _configured_bins(context: PostprocessContext, topology: str, name: str):
    return tuple(
        (item.low, 0 if item.high is None else item.high, item.label, item.high is None)
        for item in context.variable_bins(topology, name)
    )


def _run_backend(ROOT, process, context: PostprocessContext, topology: str, edges, filename: str) -> dict[str, int]:
    edges = _float_vector(ROOT, edges)
    statuses: dict[str, int] = {}
    for spec in SPLIT_CATALOGUE[topology]:
        projection = spec["projection"]
        if projection in {"pt", "two_jet_pt"}:
            status = process.splitByPt(filename, spec["parent"], edges, True)
        elif projection == "zll_pt":
            status = process.splitByPtZll(filename, spec["parent"], edges, True)
        elif projection == "pt_and_variable":
            status = process.splitByPtAndVariable(
                filename, spec["parent"], edges,
                _split_bins(ROOT, _configured_bins(context, topology, spec["bins_key"])),
                spec["output_split"], spec["observable"], True, spec["region"],
            )
        elif projection == "two_jet_pt_and_variable":
            status = process.splitByTwoJetPtAndVariableND(
                filename, spec["parent"], edges,
                _split_bins(ROOT, _configured_bins(context, topology, spec["bins_key"])),
                spec["output_split"], spec["observable"], True, spec["region"],
            )
        else:
            raise RuntimeError(f"Unsupported split projection {projection!r}")
        statuses[spec["name"]] = int(status)

    score = context.score_split(topology)
    if score:
        threshold = float(score["threshold"])
        split_name = ("D1c_" if topology == "ttbar" else "C_") + score_threshold_token(threshold)
        if topology == "ttbar":
            parent = (
                "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_"
                "jet_W2_HyPER_pt_vs_probe_W_D1c_vs_probe_W_D1c_status"
            )
            for pair in score["parent_pairs"]:
                w1, w2 = pair.split("x", 1)
                status = process.splitByTwoJetPtAndScoreValidityND(
                    filename, parent, edges, threshold, split_name,
                    "average_SV_mass_Wjets_HyPER", True,
                    f"PCBTWP{w1}_PCBTWP{w2}",
                )
                statuses[f"d1c_{pair}"] = int(status)
        else:
            parent = (
                "jet1_SV_mass_vs_jet1_pt_vs_jet_Zll_probe_GN2_c_vs_light_"
                "vs_jet_Zll_probe_GN2_probability_status"
            )
            for interval_label in score["parent_intervals"]:
                interval = require_zll_pcbt_interval(interval_label)
                status = process.splitByPtAndScoreValidityND(
                    filename, parent, edges, threshold, split_name,
                    "jet1_SV_mass", True,
                    f"GN2v01_passPCBTWP{interval.pass_wp}",
                )
                statuses[f"c_vs_light_{interval_label}"] = int(status)

    required = ("w_pt", "blep_pt") if topology == "ttbar" else ("jet_pt",)
    if sum(statuses[name] for name in required) <= 0:
        raise RuntimeError(f"No required {topology} pT parent objects matched in {filename}")
    failed = {name: value for name, value in statuses.items() if value < 0}
    if failed:
        raise RuntimeError(f"C++ splitter failure for {filename}: {failed}")
    return statuses


def split_schemes_for(topology: str, context: PostprocessContext) -> tuple[PtScheme, ...]:
    return context.split_schemes(topology)


def _resolved_directories(context, topology):
    return context.split_input_dir(topology), context.split_output_dir(topology)


def describe_split(
    context: PostprocessContext,
    topology: str,
    only: str | None = None,
    *,
    resume: bool = False,
    force: bool = False,
    inspect_existing: bool = False,
) -> dict[str, Any]:
    names = context.split_files(topology)
    if only is not None:
        if only not in names:
            raise ConfigError(f"--only {only!r} is not an exact configured split input for {topology}")
        names = (only,)
    if resume and force:
        raise ConfigError("--resume and --force are mutually exclusive")
    source_directory, output_directory = _resolved_directories(context, topology)
    sources = [source_directory / name for name in names]
    available = [path for path in sources if path.is_file()]
    missing = [path for path in sources if not path.is_file()]
    schemes = split_schemes_for(topology, context)

    existing: list[Path] = []
    valid: list[Path] = []
    stale: list[Path] = []
    invalid: dict[str, str] = {}
    for source in available:
        output = output_directory / source.name
        if not output.is_file():
            continue
        existing.append(output)
        if output.stat().st_mtime_ns < source.stat().st_mtime_ns:
            stale.append(output)
            continue
        if resume and inspect_existing:
            status_dir = Path(tempfile.mkdtemp(prefix=f".{source.stem}.dry-check-"))
            try:
                try:
                    _run_isolated_worker(
                        _validation_worker,
                        (
                            str(source), str(output), topology, schemes,
                            context.wmax_category_partitions(),
                        ),
                        status_dir / "status.json",
                        f"dry-check-{source.stem}",
                    )
                except RuntimeError as exc:
                    invalid[str(output)] = str(exc)
                else:
                    valid.append(output)
            finally:
                shutil.rmtree(status_dir, ignore_errors=True)

    if force:
        files_to_process = available
    elif resume:
        valid_set = set(valid) if inspect_existing else set()
        files_to_process = [
            source for source in available
            if not (output_directory / source.name).is_file()
            or (output_directory / source.name) in stale
            or (inspect_existing and (output_directory / source.name) not in valid_set)
        ]
    else:
        files_to_process = [
            source for source in available
            if not (output_directory / source.name).is_file()
        ]

    return {
        "job": "make-inputs",
        "topology": topology,
        "source_directory": str(source_directory),
        "output_directory": str(output_directory),
        "policy": {"resume": resume, "force": force},
        "configured_inputs": [str(path) for path in sources],
        "available_inputs": [str(path) for path in available],
        "missing_inputs": [str(path) for path in missing],
        "existing_outputs": [str(path) for path in existing],
        "valid_outputs": [str(path) for path in valid],
        "stale_outputs": [str(path) for path in stale],
        "invalid_outputs": invalid,
        "files_to_process": [str(path) for path in files_to_process],
        "schemes": [
            {
                "name": scheme.name,
                "edges": list(scheme.edges),
                "intervals": [list(pair) for pair in zip(scheme.edges, scheme.edges[1:])],
                "pt_flow": {"underflow": scheme.underflow, "overflow": scheme.overflow},
            }
            for scheme in schemes
        ],
        "zll_pt_eta": (
            {
                "parent": "jet1_SV_mass_vs_jet1_pt_vs_jet1_abs_eta_",
                "eta_intervals": [[0.0, 0.8], [0.8, 1.6], [1.6, 2.5]],
                "output": "pTSplits/*/jet1_SV_mass_pt<lo>to<hi>_eta<lo>to<hi>_*",
            }
            if topology == "zll" else None
        ),
        "publication": (
            "ordinary splits plus configured derived selections in one temporary "
            "ROOT file, exact validation, atomic os.replace"
        ),
    }

def _compile_backend(ROOT):
    """Compile once per source revision and reuse the ACLiC artefact."""
    ROOT.gROOT.SetBatch(True)
    if hasattr(ROOT, "Postprocess"):
        return None

    build_dir = Path(
        os.environ.get(
            "SIMCALI_POSTPROCESS_ACLIC_DIR",
            Path(tempfile.gettempdir())
            / f"simcali-postprocess-aclic-{os.getuid()}",
        )
    ).resolve()
    build_dir.mkdir(parents=True, exist_ok=True)
    ROOT.gSystem.SetBuildDir(str(build_dir), True)

    cpp = Path(__file__).parent / "PostprocessingCpp" / "Postprocessing.cpp"
    result = ROOT.gROOT.ProcessLine(f".L {cpp}+")
    if result != 0 or not hasattr(ROOT, "Postprocess"):
        raise RuntimeError(f"ACLiC failed to compile {cpp} (code={result})")
    return None


def _quick_validate_output(
    ROOT,
    output: Path,
) -> int:
    """Check file structure without reading every histogram payload."""
    root_file = ROOT.TFile.Open(
        str(output),
        "READ",
    )

    if not root_file or root_file.IsZombie():
        raise RuntimeError(
            f"Splitter did not produce a readable output: {output}"
        )

    def count_histogram_keys(directory) -> int:
        total = 0
        keys = directory.GetListOfKeys()

        if not keys:
            return 0

        for index in range(int(keys.GetSize())):
            key = keys.At(index)
            if not key:
                continue

            class_name = str(key.GetClassName())
            root_class = ROOT.gROOT.GetClass(class_name)

            if not root_class:
                continue

            if root_class.InheritsFrom("TDirectory"):
                child = directory.GetDirectory(
                    str(key.GetName())
                )
                if child:
                    total += count_histogram_keys(child)
                continue

            if root_class.InheritsFrom("TH1"):
                total += 1

        return total

    try:
        split_directory = root_file.GetDirectory(
            "pTSplits"
        )
        if not split_directory:
            raise RuntimeError(
                f"Missing pTSplits directory in {output}"
            )

        count = count_histogram_keys(
            split_directory
        )

        if count == 0:
            raise RuntimeError(
                f"No histogram keys found under pTSplits in {output}"
            )

        return count
    finally:
        root_file.Close()


def _run_scheme(
    ROOT,
    process,
    context: PostprocessContext,
    topology: str,
    scheme: PtScheme,
    filename: str,
) -> dict[str, int]:
    """Run every configured split family for one pT scheme."""
    process.setIncludeFinalPtOverflow(
        scheme.overflow == "include_final"
    )

    statuses = _run_backend(
        ROOT,
        process,
        context,
        topology,
        scheme.edges,
        filename,
    )

    if topology == "zll":
        eta_edges = _float_vector(
            ROOT,
            (0.0, 0.8, 1.6, 2.5),
        )

        eta_status = int(
            process.splitByPtEtaZll(
                filename,
                "jet1_SV_mass_vs_jet1_pt_vs_jet1_abs_eta_",
                _float_vector(ROOT, scheme.edges),
                eta_edges,
                True,
            )
        )

        statuses["pt_abs_eta"] = eta_status

        if eta_status <= 0:
            raise RuntimeError(
                "No required Zll pT x |eta| parent objects "
                f"matched in {filename} for {scheme.name}"
            )

    failed = {
        name: value
        for name, value in statuses.items()
        if value < 0
    }

    if failed:
        raise RuntimeError(
            "C++ splitter failure for "
            f"{filename}, scheme={scheme.name}: {failed}"
        )

    return statuses


def _matching_key_paths(
    root_file,
    directory: str,
    pattern: str,
) -> list[str]:
    """Find matching key paths without loading histogram payloads."""
    current = root_file.GetDirectory(directory)
    if not current:
        return []

    matches = []
    keys = current.GetListOfKeys()

    if not keys:
        return matches

    for index in range(int(keys.GetSize())):
        key = keys.At(index)
        if not key:
            continue

        name = str(key.GetName())
        path = f"{directory}/{name}"
        class_name = str(key.GetClassName())

        if class_name in {"TDirectory", "TDirectoryFile"}:
            matches.extend(
                _matching_key_paths(
                    root_file,
                    path,
                    pattern,
                )
            )
        elif pattern in name:
            matches.append(path)

    return matches


def _diagnostics_enabled() -> bool:
    """Return whether detailed split timing/RSS output was requested."""
    return (
        os.environ
        .get("SIMCALI_SPLIT_DIAGNOSTICS", "")
        .strip()
        .lower()
        in {"1", "true", "yes", "on"}
    )


def _trim_allocator() -> None:
    """Return free glibc heap pages where supported."""
    try:
        import ctypes

        libc = ctypes.CDLL("libc.so.6")
        libc.malloc_trim(0)
    except Exception:
        pass


def _write_worker_status(path: str | Path, payload: dict) -> None:
    destination = Path(path)
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    temporary.write_text(
        json.dumps(payload, indent=2, sort_keys=True)
    )
    os.replace(temporary, destination)


def _worker_usage(started: float) -> dict:
    import resource

    usage = resource.getrusage(resource.RUSAGE_SELF)
    return {
        "elapsed_seconds": time.monotonic() - started,
        "peak_rss_kb": int(usage.ru_maxrss),
    }


def _generation_worker(
    context: PostprocessContext,
    topology: str,
    schemes: tuple[PtScheme, ...],
    workspace: str,
    filename: str,
    status_path: str,
) -> None:
    """Generate one complete temporary split file in an isolated process."""
    started = time.monotonic()

    try:
        import ROOT

        ROOT.gROOT.SetBatch(True)

        if (
            hasattr(ROOT, "IsImplicitMTEnabled")
            and ROOT.IsImplicitMTEnabled()
        ):
            ROOT.DisableImplicitMT()

        if _diagnostics_enabled():
            print(
                "Generation worker: loading ROOT backend",
                flush=True,
            )

        _compile_backend(ROOT)

        if _diagnostics_enabled():
            print(
                "Generation worker: ROOT backend ready",
                flush=True,
            )

        process = ROOT.Postprocess(
            str(workspace),
            "source",
            "output",
        )

        scheme_statuses = {}

        for scheme in schemes:
            scheme_statuses[scheme.name] = _run_scheme(
                ROOT,
                process,
                context,
                topology,
                scheme,
                filename,
            )

        selection_report = None
        if topology == "ttbar":
            from b_enh_selections import built_selections
            from b_enh_projection import append_b_enh_selections

            selection_report = append_b_enh_selections(
                Path(workspace) / "source" / filename,
                Path(workspace) / "output" / filename,
                built_selections(),
                schemes[0].edges,
                context.wmax_category_partitions(),
            )

        del process
        _trim_allocator()

        _write_worker_status(
            status_path,
            {
                "ok": True,
                "stage": "generation",
                "schemes": scheme_statuses,
                "derived_selections": selection_report,
                **_worker_usage(started),
            },
        )
    except BaseException as exc:
        _write_worker_status(
            status_path,
            {
                "ok": False,
                "stage": "generation",
                "error": str(exc),
                "traceback": traceback.format_exc(),
                **_worker_usage(started),
            },
        )
        raise


def _validation_worker(
    source: str,
    output: str,
    topology: str,
    schemes: tuple[PtScheme, ...],
    wmax_partitions: tuple[tuple[str, ...], ...],
    status_path: str,
) -> None:
    """Validate one generated file in a fresh isolated ROOT process."""
    started = time.monotonic()

    try:
        import ROOT

        ROOT.gROOT.SetBatch(True)

        if (
            hasattr(ROOT, "IsImplicitMTEnabled")
            and ROOT.IsImplicitMTEnabled()
        ):
            ROOT.DisableImplicitMT()

        print(
            "Validation worker: opening generated output",
            flush=True,
        )
        output_path = Path(output)
        print(
            "Validation worker: checking ROOT structure",
            flush=True,
        )
        object_count = _quick_validate_output(
            ROOT,
            output_path,
        )
        print(
            "Validation worker: starting streaming closure",
            flush=True,
        )

        from validate_pt_splitting import validate_file

        closures = []

        for scheme in schemes:
            checked, maximum, failures = validate_file(
                Path(source),
                output_path,
                topology,
                list(scheme.edges),
                1.0e-9,
                scheme.overflow == "include_final",
            )

            if checked == 0:
                raise RuntimeError(
                    "Closure selected zero parent histograms for "
                    f"{source}, scheme={scheme.name}"
                )

            if failures:
                raise RuntimeError(
                    "pT-split closure failed for "
                    f"{source}, scheme={scheme.name}: "
                    f"{failures[0]}"
                )

            closures.append(
                {
                    "scheme": scheme.name,
                    "histograms": int(checked),
                    "maximum_relative_difference": float(maximum),
                }
            )

        selection_counts = {}
        if topology == "ttbar":
            from b_enh_selections import built_selections
            from b_enh_projection import validate_b_enh_output

            selection_counts = validate_b_enh_output(
                output_path, built_selections(), wmax_partitions
            )

        _trim_allocator()

        _write_worker_status(
            status_path,
            {
                "ok": True,
                "stage": "validation",
                "object_count": object_count,
                "closures": closures,
                "derived_selections": selection_counts,
                **_worker_usage(started),
            },
        )
    except BaseException as exc:
        _write_worker_status(
            status_path,
            {
                "ok": False,
                "stage": "validation",
                "error": str(exc),
                "traceback": traceback.format_exc(),
                **_worker_usage(started),
            },
        )
        raise



def _run_isolated_worker(
    target,
    arguments: tuple,
    status_path: Path,
    label: str,
) -> dict:
    """Run a ROOT-heavy stage with a fresh process address space."""
    status_path.unlink(missing_ok=True)

    # These are inherited by the spawn child before ROOT/glibc allocate their
    # large working heaps.
    os.environ.setdefault("MALLOC_ARENA_MAX", "2")
    os.environ.setdefault("MALLOC_TRIM_THRESHOLD_", "131072")
    os.environ.setdefault("MALLOC_MMAP_THRESHOLD_", "131072")

    context = mp.get_context("spawn")
    process = context.Process(
        target=target,
        args=(*arguments, str(status_path)),
        name=f"simcali-{label}",
    )

    if _diagnostics_enabled():
        print(
            f"Starting isolated worker: {label}",
            flush=True,
        )

    process.start()

    if _diagnostics_enabled():
        print(
            f"Worker started: label={label} "
            f"pid={process.pid}",
            flush=True,
        )

    process.join()

    if _diagnostics_enabled():
        print(
            f"Worker finished: label={label} "
            f"exitcode={process.exitcode}",
            flush=True,
        )

    payload = None
    if status_path.is_file():
        payload = json.loads(status_path.read_text())

    if process.exitcode != 0:
        if payload and payload.get("error"):
            detail = payload["error"]
        elif process.exitcode == -9:
            detail = (
                "worker received SIGKILL; check the cgroup OOM log"
            )
        else:
            detail = f"worker exit code {process.exitcode}"

        raise RuntimeError(
            f"{label} failed: {detail}"
        )

    if not payload or not payload.get("ok"):
        raise RuntimeError(
            f"{label} did not produce a successful status record"
        )

    return payload



def run_split(
    context: PostprocessContext,
    topology: str,
    only: str | None = None,
    *,
    resume: bool = False,
    force: bool = False,
) -> list[Path]:
    """Create complete validated Fit inputs with bounded ROOT memory."""
    if resume and force:
        raise ConfigError("--resume and --force are mutually exclusive")
    names = context.split_files(topology)
    if only is not None:
        if only not in names:
            raise ConfigError(
                f"--only {only!r} is not an exact configured split input for {topology}"
            )
        names = (only,)

    source_directory, output_directory = _resolved_directories(context, topology)
    configured_sources = [source_directory / name for name in names]
    missing_sources = [source for source in configured_sources if not source.is_file()]
    if missing_sources:
        raise FileNotFoundError(
            f"make-inputs {topology}: missing configured input file(s): "
            f"{[str(path) for path in missing_sources]}"
        )
    sources = configured_sources

    output_directory.mkdir(parents=True, exist_ok=True)
    schemes = split_schemes_for(topology, context)
    if topology == "ttbar" and len(schemes) != 1:
        raise ConfigError(
            "ttbar make-inputs requires exactly one probe-pT scheme; "
            f"configured={tuple(scheme.name for scheme in schemes)}"
        )
    outputs: list[Path] = []
    for source in sources:
        final = output_directory / source.name
        if final.exists():
            if force:
                print(f"Forcing regeneration of existing input file: {final}")
            elif not resume:
                raise FileExistsError(
                    f"Input output already exists: {final}; use --resume to "
                    "validate/skip complete outputs or --force to rebuild"
                )
            else:
                rebuild_reason = None
                if not final.is_file() or final.stat().st_size == 0:
                    rebuild_reason = "missing or empty output"
                elif final.stat().st_mtime_ns < source.stat().st_mtime_ns:
                    rebuild_reason = "output is older than merged source"
                else:
                    validation_directory = Path(
                        tempfile.mkdtemp(
                            prefix=f".{source.stem}.existing-check-",
                            dir=output_directory,
                        )
                    )
                    try:
                        try:
                            existing = _run_isolated_worker(
                                _validation_worker,
                                (
                                    str(source), str(final), topology, schemes,
                                    context.wmax_category_partitions(),
                                ),
                                validation_directory / "status.json",
                                f"existing-check-{source.stem}",
                            )
                        except RuntimeError as exc:
                            rebuild_reason = str(exc)
                        else:
                            print(
                                "Skipping validated complete input: "
                                f"{final} (objects={existing['object_count']})"
                            )
                            outputs.append(final)
                            continue
                    finally:
                        shutil.rmtree(validation_directory, ignore_errors=True)
                print(f"Rebuilding incomplete/stale input {final}: {rebuild_reason}")

        workspace = Path(
            tempfile.mkdtemp(prefix=f".{source.stem}.split-", dir=output_directory)
        )
        publication_temp = None
        try:
            source_link = workspace / "source"
            source_link.symlink_to(source_directory, target_is_directory=True)
            generated_directory = workspace / "output"
            generated_directory.mkdir()
            temporary_output = generated_directory / source.name

            generation = _run_isolated_worker(
                _generation_worker,
                (context, topology, schemes, str(workspace), source.name),
                workspace / "generation_status.json",
                f"generation-{source.stem}",
            )
            print(f"Generation complete: {source.name}")
            if _diagnostics_enabled():
                print(
                    "  diagnostics: "
                    f"elapsed={generation['elapsed_seconds']:.2f}s "
                    f"peak_rss={generation['peak_rss_kb']}kB"
                )
            if not temporary_output.is_file() or temporary_output.stat().st_size == 0:
                raise RuntimeError(
                    "Generation worker did not produce a non-empty temporary output: "
                    f"{temporary_output}"
                )

            validation = _run_isolated_worker(
                _validation_worker,
                (
                    str(source), str(temporary_output), topology, schemes,
                    context.wmax_category_partitions(),
                ),
                workspace / "validation_status.json",
                f"validation-{source.stem}",
            )
            print(
                f"Validation complete: {source.name} "
                f"({validation['object_count']} histograms)"
            )
            if _diagnostics_enabled():
                print(
                    "  diagnostics: "
                    f"elapsed={validation['elapsed_seconds']:.2f}s "
                    f"peak_rss={validation['peak_rss_kb']}kB"
                )
            for closure in validation["closures"]:
                print(
                    "Closure passed: "
                    f"file={source} topology={topology} "
                    f"scheme={closure['scheme']} "
                    f"histograms={closure['histograms']} "
                    "max_relative_difference="
                    f"{closure['maximum_relative_difference']:.3e}"
                )

            candidate = output_directory / f".{source.name}.tmp.{os.getpid()}"
            if candidate.exists():
                raise RuntimeError(
                    f"Stale publication temporary file exists: {candidate}; "
                    "verify no make-inputs worker is active, then remove it"
                )
            publication_temp = candidate
            os.replace(temporary_output, publication_temp)
            os.replace(publication_temp, final)
            print(f"Published split output atomically: {final}")
            outputs.append(final)
        finally:
            if publication_temp is not None and publication_temp.exists():
                publication_temp.unlink()
            shutil.rmtree(workspace, ignore_errors=True)
    return outputs


def validate_split_output(
    source: Path,
    output: Path,
    topology: str,
    schemes: tuple[PtScheme, ...],
    wmax_partitions: tuple[tuple[str, ...], ...] = (),
) -> dict:
    """Run the same exact closure/inventory validation used before publication."""
    status_directory = Path(tempfile.mkdtemp(prefix=f".{output.stem}.check-"))
    try:
        return _run_isolated_worker(
            _validation_worker,
            (str(source), str(output), topology, schemes, wmax_partitions),
            status_directory / "status.json",
            f"check-{output.stem}",
        )
    finally:
        shutil.rmtree(status_directory, ignore_errors=True)
