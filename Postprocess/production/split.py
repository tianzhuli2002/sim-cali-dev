"""make-inputs: split the merged files by pT and write the fit-ready projections into splitByPt/, atomically."""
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

from production.context import ConfigError, PostprocessContext, PtScheme, select_files


def split_schemes_for(topology: str, context: PostprocessContext) -> tuple[PtScheme, ...]:
    return context.split_schemes(topology)


def common_pt_bins(schemes):
    edges = next(scheme.edges for scheme in schemes if scheme.name == "common")
    return tuple(zip(edges, edges[1:]))


def _resolved_directories(context, topology):
    return context.split_input_dir(topology), context.split_output_dir(topology)


def describe_split(
    context: PostprocessContext,
    topology: str,
    only: str | None = None,
    *,
    period: str | None = None,
    resume: bool = False,
    force: bool = False,
    inspect_existing: bool = False,
) -> dict[str, Any]:
    names = select_files(context.split_files(topology), period=period, only=only, what=f"{topology} make-inputs input")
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
    blep_score_splits = context.split_blep_score_splits(topology)
    score_projections = context.split_score_projections(topology)
    joint_hier3 = context.split_settings(topology).get("joint_hier3", {})
    nominal_only_files = context.split_settings(topology).get("nominal_only_files", ())
    blep_db_files = context.split_settings(topology).get("blep_db_files", ())

    existing: list[Path] = []
    valid: list[Path] = []
    stale: list[Path] = []
    invalid: dict[str, str] = {}
    for source in available:
        output = output_directory / source.name
        outputs = [output, *(output_directory / name for name in context.split_factor_products(topology, source.name))]
        present = [path for path in outputs if path.is_file()]
        if not present:
            continue
        existing.extend(present)
        if any(path.stat().st_mtime_ns < source.stat().st_mtime_ns for path in present):
            stale.append(output)
            continue
        if resume and inspect_existing and present == outputs:
            try:
                _check_split(context, topology, schemes, source, output)
            except RuntimeError as exc:
                invalid[str(output)] = str(exc)
            else:
                valid.append(output)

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
        "period": period or "all",
        "source_directory": str(source_directory),
        "output_directory": str(output_directory),
        "policy": {
            "resume": resume,
            "force": force,
        },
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
        **({"selection": context.split_settings(topology)["selection"]} if topology == "wc" else {}),
        "raw_gn2_pairs": list(raw_gn2_pairs),
        "wprobe_leptons": list(context.split_wprobe_leptons(topology)),
        **({"wprobe_mass_split": context.split_settings(topology)["wprobe_mass_split"]}
           if "wprobe_mass_split" in context.split_settings(topology) else {}),
        **({"tau_split": True} if context.split_settings(topology).get("tau_split") else {}),
        **({"balanced_pt_bins": [list(pair) for pair in context.split_balanced_pt_bins(topology)]}
           if context.split_balanced_pt_bins(topology) else {}),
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
        "blep_score_splits": [
            {
                "name": split.name,
                "score": split.score,
                "selection": split.selection,
                "parents": list(split.parents),
                "mode": split.mode,
                "edges": list(split.edges),
                "invalid": split.invalid,
            }
            for split in blep_score_splits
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
        "nominal_only_files": list(nominal_only_files),
        "blep_db_files": list(blep_db_files),
        "joint_hier3": {
            "parent_files": joint_hier3.get("parent_files", ()),
            "data_parent_files": joint_hier3.get("data_parent_files", ()),
        } if joint_hier3 else None,
        "publication": (
            "ordinary splits plus configured selections and joint HIER3 projections in one temporary "
            "ROOT file, checked before atomic publication"
        ),
    }

def _check_output_structure(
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
    blep_score_splits: tuple = (),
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

        from projections.compact import project_compact_parents

        output_path = Path(workspace) / "output" / filename
        joint_hier3 = context.split_settings(topology).get("joint_hier3", {})
        nominal_only = filename in context.split_settings(topology).get(
            "nominal_only_files", ()
        )

        projection_report = project_compact_parents(
            Path(workspace) / "source" / filename,
            output_path,
            topology,
            schemes,
            context.split_is_data(topology, filename),
            selections,
            raw_gn2_pairs,
            score_projections,
            wprobe_score_splits,
            blep_score_splits=blep_score_splits,
            nominal_only=nominal_only,
            blep_db=filename in context.split_settings(topology).get("blep_db_files", ()),
            wprobe_leptons=context.split_wprobe_leptons(topology),
            wc_selection=context.split_settings(topology).get("selection"),
            wprobe_mass_split=context.split_settings(topology).get("wprobe_mass_split"),
            tau_split=context.split_settings(topology).get("tau_split", False),
            balanced_pt_bins=context.split_balanced_pt_bins(topology),
        )

        for product, factors in context.split_factor_products(topology, filename).items():
            from projections.wc import write_factor_product

            projection_report[product] = write_factor_product(
                output_path, output_path.parent / product, schemes[0].edges, factors)

        # The D_b x CvsLight children of the 65-0 probes are projected from the joint parent of every MC source
        # (and from the data parent), the same files the validation below re-projects.
        if filename in joint_hier3.get("parent_files", ()):
            from projections.zll_hier3 import project_hier3_parent

            projection_report["joint_hier3"] = project_hier3_parent(
                Path(workspace) / "source" / filename,
                output_path,
                common_pt_bins(schemes),
                context.split_balanced_pt_bins(topology),
            )
        elif context.split_is_data(topology, filename) and filename in joint_hier3.get("data_parent_files", ()):
            from projections.zll_hier3 import project_hier3_data_parent

            projection_report["joint_hier3"] = project_hier3_data_parent(
                Path(workspace) / "source" / filename,
                output_path,
                common_pt_bins(schemes),
                context.split_balanced_pt_bins(topology),
            )

        from projections.ttbar import configured_partitions, project_blep_wmax
        partitions = configured_partitions(context.split_settings(topology))
        if partitions:
            source_file = ROOT.TFile.Open(str(Path(workspace) / 'source' / filename), 'READ')
            output_file = ROOT.TFile.Open(str(output_path), 'UPDATE')
            if not source_file or source_file.IsZombie() or not output_file or output_file.IsZombie():
                raise OSError(f'Cannot open bLep WMax source/output for {filename}')
            try:
                projection_report['blep_wmax'] = project_blep_wmax(
                    source_file, output_file, context.split_is_data(topology, filename),
                    partitions, schemes[0].edges, blep_score_splits, write=True)
            finally:
                output_file.Close();source_file.Close()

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
    blep_score_splits: tuple = (),
    blep_wmax_partitions: tuple = (),
    joint_hier3: dict | None = None,
    nominal_only_files: tuple = (),
    blep_db_files: tuple = (),
    wprobe_leptons: tuple[str, ...] = ("muon",),
    wc_selection: dict | None = None,
    factor_products: dict | None = None,
    wprobe_mass_split: dict | None = None,
    tau_split: bool = False,
    balanced_pt_bins: tuple = (),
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
        object_count = _check_output_structure(
            ROOT,
            output_path,
        )
        print(
            "Validation worker: starting streaming closure",
            flush=True,
        )

        from projections.compact import validate_compact_output

        closure = validate_compact_output(
            Path(source), output_path, topology, schemes, is_data, selections,
            raw_gn2_pairs, score_projections,
            wprobe_score_splits,
            blep_score_splits, blep_wmax_partitions,
            nominal_only=Path(source).name in nominal_only_files,
            blep_db=Path(source).name in blep_db_files,
            wprobe_leptons=wprobe_leptons,
            wc_selection=wc_selection,
            wprobe_mass_split=wprobe_mass_split,
            tau_split=tau_split,
            balanced_pt_bins=balanced_pt_bins,
        )

        if blep_wmax_partitions:
            from projections.ttbar import project_blep_wmax
            source_file = ROOT.TFile.Open(str(source), 'READ')
            output_file = ROOT.TFile.Open(str(output), 'READ')
            if not source_file or source_file.IsZombie() or not output_file or output_file.IsZombie():
                raise OSError(f'Cannot open bLep WMax closure source/output: {source}, {output}')
            try:
                closure['blep_wmax'] = project_blep_wmax(
                    source_file, output_file, is_data, blep_wmax_partitions,
                    schemes[0].edges, blep_score_splits)
            finally:
                output_file.Close();source_file.Close()

        if joint_hier3 and Path(source).name in joint_hier3.get("parent_files", ()):
            from projections.zll_hier3 import project_hier3_parent, validate_hier3

            temporary_hier3 = Path(tempfile.mkdtemp(prefix=".hier3-parent-check-"))
            try:
                reference_path = temporary_hier3 / "reference.root"
                reference = ROOT.TFile.Open(str(reference_path), "RECREATE")
                reference.mkdir("pTSplits")
                reference.Close()
                project_hier3_parent(Path(source), reference_path, common_pt_bins(schemes), balanced_pt_bins)
                closure["joint_hier3"] = validate_hier3(reference_path, output_path, common_pt_bins(schemes))
            finally:
                shutil.rmtree(temporary_hier3, ignore_errors=True)
        elif (joint_hier3
              and Path(source).name in joint_hier3.get("data_parent_files", ())):
            from projections.zll_hier3 import validate_hier3_data_parent

            closure["joint_hier3"] = validate_hier3_data_parent(source, output_path, common_pt_bins(schemes),
                                                                 balanced_pt_bins)

        for product, factors in (factor_products or {}).items():
            from projections.wc import validate_factor_product

            closure["closure_checks"] += validate_factor_product(
                output_path, output_path.parent / product, schemes[0].edges, factors)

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
    *,
    trailing_arguments: tuple = (),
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
        args=(*arguments, str(status_path), *trailing_arguments),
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
    blep_score_splits: tuple = (),
) -> Path:
    final = output_directory / source.name
    # The input's own projections and its generator_factors products (wc), published together.
    finals = [final, *(output_directory / name for name in context.split_factor_products(topology, source.name))]
    replacing = any(path.exists() for path in finals)
    if replacing:
        if force:
            print(f"Forcing regeneration of existing input file: {final}")
        elif not resume:
            raise FileExistsError(
                f"Input output already exists: {final}; use --resume to "
                "validate/skip complete outputs or --force to rebuild"
            )
        else:
            rebuild_reason = None
            if any(not path.is_file() or path.stat().st_size == 0 for path in finals):
                rebuild_reason = "missing or empty output"
            elif any(path.stat().st_mtime_ns < source.stat().st_mtime_ns for path in finals):
                rebuild_reason = "output is older than merged source"
            else:
                try:
                    existing = _check_split(context, topology, schemes, source, final)
                except RuntimeError as exc:
                    rebuild_reason = str(exc)
                else:
                    print(f"Skipping complete input: {final} (objects={existing['object_count']})")
                    return final

            print(
                f"Rebuilding incomplete/stale input {final}: "
                f"{rebuild_reason}"
            )

    workspace = Path(
        tempfile.mkdtemp(prefix=f".{source.stem}.split-", dir=output_directory)
    )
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
                score_projections, wprobe_score_splits,
                str(workspace), source.name,
            ),
            workspace / "generation_status.json",
            f"generation-{source.stem}",
            trailing_arguments=(blep_score_splits,),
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

        checked = _check_split(context, topology, schemes, source, temporary_output)
        print(f"Compact-parent closure passed: {source.name} "
              f"({checked['object_count']} histograms, "
              f"{checked['compact_closure']['closure_checks']} closure checks)")

        for published in finals:
            temporary = generated_directory / published.name
            if replacing:
                os.replace(temporary, published)
            else:
                # The workspace is on the destination filesystem. A concurrent
                # producer cannot overwrite a file published while we were running.
                os.link(temporary, published)
            print(f"Published split output atomically: {published}")
        return final
    finally:
        shutil.rmtree(workspace, ignore_errors=True)


def run_split(
    context: PostprocessContext,
    topology: str,
    only: str | None = None,
    *,
    period: str | None = None,
    resume: bool = False,
    force: bool = False,
    workers: int = 1,
) -> list[Path]:
    """Create complete Fit inputs with closure checked before publication."""
    if resume and force:
        raise ConfigError("--resume and --force are mutually exclusive")
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ConfigError("--workers must be at least 1")
    names = select_files(context.split_files(topology), period=period, only=only, what=f"{topology} make-inputs input")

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
    blep_score_splits = context.split_blep_score_splits(topology)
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
    run_started = time.monotonic()

    process_prefix = (
        context, topology, schemes, source_directory, output_directory,
    )

    def process_args(source: Path) -> tuple:
        return process_prefix + (
            source, selections, raw_gn2_pairs, score_projections,
            wprobe_score_splits,
        )
    process_kwargs = {
        "resume": resume,
        "force": force,
    }
    if blep_score_splits:
        process_kwargs["blep_score_splits"] = blep_score_splits


    if actual_workers == 1:
        results = [
            _process_split_source(
                *process_args(source), **process_kwargs,
            )
            for source in sources
        ]
    else:
        executor = ThreadPoolExecutor(
            max_workers=actual_workers,
            thread_name_prefix="simcali-split",
        )
        futures = {
            executor.submit(
                _process_split_source,
                *process_args(source), **process_kwargs,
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
                        f"make-inputs {topology} failed for source "
                        f"{source}: {exc}"
                    ) from exc
        finally:
            executor.shutdown(
                wait=True,
                cancel_futures=True,
            )

        results = [
            completed[source]
            for source in sources
        ]

    elapsed = time.monotonic() - run_started
    rate = (
        len(results) / elapsed
        if elapsed > 0.0
        else float("inf")
    )
    print(
        f"make-inputs {topology}: completed {len(results)} source(s) "
        f"in {elapsed:.2f}s "
        f"({rate:.3f} source/s wall rate)"
    )

    return results


def _check_split(context, topology, schemes, source, output):
    settings = context.split_settings(topology)
    joint = settings.get("joint_hier3")
    if joint and joint.get("source_dir"):
        joint = {**joint, "source_dir": str(context.resolve_config_path(joint["source_dir"]))}
    with tempfile.TemporaryDirectory(prefix=f".{output.stem}.closure-") as status_directory:
        return _run_isolated_worker(
            _validation_worker,
            (str(source), str(output), topology, schemes,
             context.split_is_data(topology, source.name),
             context.split_selections(topology), context.split_raw_gn2_pairs(topology),
             context.split_score_projections(topology), context.split_wprobe_score_splits(topology)),
            Path(status_directory) / "status.json",
            f"closure-{source.stem}",
            trailing_arguments=(
                context.split_blep_score_splits(topology),
                tuple(tuple(map(str, entry)) for entry in settings.get("blep_wmax_partitions", ())),
                joint, tuple(settings.get("nominal_only_files", ())),
                tuple(settings.get("blep_db_files", ())),
                context.split_wprobe_leptons(topology),
                settings.get("selection"),
                context.split_factor_products(topology, source.name),
                settings.get("wprobe_mass_split"),
                settings.get("tau_split", False),
                context.split_balanced_pt_bins(topology),
            ),
        )


def run_make_inputs(context: PostprocessContext, topology: str, options) -> None:
    """The make-inputs job: project the merged files of one topology into splitByPt/."""
    plan = describe_split(
        context,
        topology,
        options.only,
        period=options.period,
        resume=options.resume,
        force=options.force,
        inspect_existing=options.dry_run and options.resume,
    )
    print(json.dumps(plan, indent=2, sort_keys=True))
    if plan["missing_inputs"]:
        raise FileNotFoundError(
            "Configured make-inputs sources are missing: "
            + ", ".join(plan["missing_inputs"])
        )
    if plan["existing_outputs"] and not (options.resume or options.force):
        raise FileExistsError(
            "Configured make-inputs outputs already exist: "
            + ", ".join(plan["existing_outputs"])
            + "; use --resume to inspect/skip complete outputs or --force to rebuild"
        )
    if options.dry_run:
        return
    run_split(
        context,
        topology,
        options.only,
        period=options.period,
        resume=options.resume,
        force=options.force,
        workers=options.workers,
    )
