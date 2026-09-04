from __future__ import annotations

import json
import multiprocessing as mp
import os
import shutil
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import tempfile
import time
import traceback
from typing import Any

from postprocess_context import ConfigError, PostprocessContext, PtScheme


PCBT_WORKING_POINTS = ("65", "70", "77", "85", "90", "100")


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
    selections = context.split_selections(topology)
    raw_gn2_pairs = context.split_raw_gn2_pairs(topology)
    wprobe_score_splits = context.split_wprobe_score_splits(topology)
    score_projections = context.split_score_projections(topology)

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
                            context.split_is_data(topology, source.name), selections,
                            raw_gn2_pairs, score_projections,
                            wprobe_score_splits,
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
        "derived_selections": list(selections),
        "raw_gn2_pairs": list(raw_gn2_pairs),
        "wprobe_score_splits": [
            {
                "name": split.name,
                "score": split.score,
                "parents": list(split.parents),
                "mode": split.mode,
                "edges": list(split.edges),
                "invalid": split.invalid,
            }
            for split in wprobe_score_splits
        ],
        "score_splits": [
            {
                "score": projection.score,
                "parents": list(projection.parents),
                "thresholds": list(projection.thresholds),
                "variants": [
                    {
                        "name": variant.name,
                        "mode": variant.mode,
                        "edges": list(variant.edges),
                        "parents": list(variant.parents or projection.parents),
                    }
                    for variant in projection.resolved_variants()
                ],
            }
            for projection in score_projections
        ],
        "publication": (
            "ordinary splits plus configured derived selections in one temporary "
            "ROOT file, exact validation, atomic os.replace"
        ),
    }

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
    selections: tuple[str, ...],
    raw_gn2_pairs: tuple[str, ...],
    score_projections: tuple,
    wprobe_score_splits: tuple,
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

        from compact_projection import project_compact_parents

        projection_report = project_compact_parents(
            Path(workspace) / "source" / filename,
            Path(workspace) / "output" / filename,
            topology,
            schemes,
            context.split_is_data(topology, filename),
            selections,
            raw_gn2_pairs,
            score_projections,
            wprobe_score_splits,
        )
        _trim_allocator()

        _write_worker_status(
            status_path,
            {
                "ok": True,
                "stage": "generation",
                "compact_projections": projection_report,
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
    is_data: bool,
    selections: tuple[str, ...] | None,
    raw_gn2_pairs: tuple[str, ...],
    score_projections: tuple,
    wprobe_score_splits: tuple,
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

        from compact_projection import validate_compact_output

        closure = validate_compact_output(
            Path(source), output_path, topology, schemes, is_data, selections,
            raw_gn2_pairs, score_projections,
            wprobe_score_splits,
        )

        _trim_allocator()

        _write_worker_status(
            status_path,
            {
                "ok": True,
                "stage": "validation",
                "object_count": object_count,
                "compact_closure": closure,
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



def _process_split_source(
    context: PostprocessContext,
    topology: str,
    schemes: tuple[PtScheme, ...],
    source_directory: Path,
    output_directory: Path,
    source: Path,
    selections: tuple[str, ...],
    raw_gn2_pairs: tuple[str, ...],
    score_projections: tuple,
    wprobe_score_splits: tuple,
    *,
    resume: bool,
    force: bool,
) -> Path:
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
                                context.split_is_data(topology, source.name), selections,
                                raw_gn2_pairs, score_projections,
                                wprobe_score_splits,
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
                        return final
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
            (
                context, topology, schemes, selections, raw_gn2_pairs,
                score_projections, wprobe_score_splits, str(workspace), source.name,
            ),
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
                context.split_is_data(topology, source.name), selections,
                raw_gn2_pairs, score_projections,
                wprobe_score_splits,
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
        print(
            "Compact-parent closure passed: "
            f"file={source} topology={topology} "
            f"checks={validation['compact_closure']['closure_checks']}"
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
        return final
    finally:
        if publication_temp is not None and publication_temp.exists():
            publication_temp.unlink()
        shutil.rmtree(workspace, ignore_errors=True)


def run_split(
    context: PostprocessContext,
    topology: str,
    only: str | None = None,
    *,
    resume: bool = False,
    force: bool = False,
    workers: int = 1,
) -> list[Path]:
    """Create complete validated Fit inputs with bounded ROOT memory."""
    if resume and force:
        raise ConfigError("--resume and --force are mutually exclusive")
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ConfigError("--workers must be at least 1")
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
    selections = context.split_selections(topology)
    raw_gn2_pairs = context.split_raw_gn2_pairs(topology)
    score_projections = context.split_score_projections(topology)
    wprobe_score_splits = context.split_wprobe_score_splits(topology)
    if topology == "ttbar" and len(schemes) != 1:
        raise ConfigError(
            "ttbar make-inputs requires exactly one probe-pT scheme; "
            f"configured={tuple(scheme.name for scheme in schemes)}"
        )
    actual_workers = min(workers, len(sources))
    print(
        f"make-inputs {topology}: workers requested={workers} "
        f"actual={actual_workers} sources={len(sources)}"
    )
    if actual_workers == 1:
        return [
            _process_split_source(
                context, topology, schemes, source_directory, output_directory,
                source, selections, raw_gn2_pairs, score_projections,
                wprobe_score_splits,
                resume=resume, force=force,
            )
            for source in sources
        ]

    executor = ThreadPoolExecutor(
        max_workers=actual_workers,
        thread_name_prefix="simcali-split",
    )
    futures = {
        executor.submit(
            _process_split_source,
            context, topology, schemes, source_directory, output_directory,
            source, selections, raw_gn2_pairs, score_projections,
            wprobe_score_splits,
            resume=resume, force=force,
        ): source
        for source in sources
    }
    completed: dict[Path, Path] = {}
    try:
        for future in as_completed(futures):
            source = futures[future]
            try:
                completed[source] = future.result()
            except BaseException as exc:
                for pending in futures:
                    if pending is not future:
                        pending.cancel()
                raise RuntimeError(
                    f"make-inputs {topology} failed for source {source}: {exc}"
                ) from exc
    finally:
        executor.shutdown(wait=True, cancel_futures=True)
    return [completed[source] for source in sources]


def validate_split_output(
    source: Path,
    output: Path,
    topology: str,
    schemes: tuple[PtScheme, ...],
    is_data: bool,
    selections: tuple[str, ...] | None = None,
    raw_gn2_pairs: tuple[str, ...] | None = None,
    score_projections: tuple = (),
    wprobe_score_splits: tuple = (),
) -> dict:
    """Run the same exact closure/inventory validation used before publication."""
    status_directory = Path(tempfile.mkdtemp(prefix=f".{output.stem}.check-"))
    try:
        return _run_isolated_worker(
            _validation_worker,
            (str(source), str(output), topology, schemes, is_data,
             selections, raw_gn2_pairs, score_projections,
             wprobe_score_splits),
            status_directory / "status.json",
            f"check-{output.stem}",
        )
    finally:
        shutil.rmtree(status_directory, ignore_errors=True)
