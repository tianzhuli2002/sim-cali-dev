"""Read-only validation of merged and split Postprocess products."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import json

from postprocess_context import PostprocessContext


def _ttbar_variation_directories(root_file) -> set[str]:
    """Return variations containing the maintained ttbar compact parents."""
    variations = set()
    for key in root_file.GetListOfKeys() or []:
        if str(key.GetClassName()) not in {"TDirectory", "TDirectoryFile"}:
            continue
        name = str(key.GetName())
        directory = root_file.GetDirectory(name)
        if (
            directory
            and directory.GetDirectory("ElectronCalibrationParent")
            and directory.GetDirectory("MuonCalibrationParent")
        ):
            variations.add(name)
    return variations


def _check_outputs(
    context: PostprocessContext, topology: str, options: "RunOptions"
) -> dict:
    stage = options.stage or "inputs"
    directory = (
        context.merged_dir_for(topology)
        if stage == "merged"
        else context.split_output_dir(topology)
    )
    expected = (context.merge_output_names(topology) if stage == "merged"
                else context.split_files(topology))
    temporary = sorted(directory.glob(".*.tmp*")) if directory.is_dir() else []
    plan = {
        "stage": stage,
        "directory": str(directory),
        "required": list(expected),
        "temporary_files": [str(path) for path in temporary],
    }
    print(json.dumps(plan, indent=2))
    # ``check`` is read-only, so --dry-run still performs the complete audit.
    # This keeps status reports truthful instead of returning a filename-only plan.
    if options.compile_only:
        return plan
    if temporary:
        raise RuntimeError(
            f"Stale or active temporary files found under {directory}: "
            f"{[path.name for path in temporary]}; verify no worker is active, "
            "then remove stale files before continuing"
        )
    missing = [directory / name for name in expected if not (directory / name).is_file()]
    if missing:
        raise FileNotFoundError(
            f"{stage} {topology}: missing configured files: "
            f"{[str(path) for path in missing]}"
        )

    import ROOT

    variations: set[str] = set()
    checked = 0
    validation_reports: dict[str, dict] = {}
    if stage == "merged":
        study = (
            context.job_settings("b_enhanced_diagnostics", "ttbar")
            if topology == "ttbar" else None
        )
        truth_files = (
            {study["nominal"], study["alternative"]}
            if study is not None else set()
        )
        reco_files = (
            truth_files | {study["data"], *study["backgrounds"]}
            if study is not None else set()
        )

        for name in expected:
            path = directory / name
            root_file = ROOT.TFile.Open(str(path), "READ")
            if not root_file or root_file.IsZombie():
                raise RuntimeError(f"Unreadable ROOT file: {path}")
            try:
                variations.update(_ttbar_variation_directories(root_file))
                if topology == "ttbar":
                    from diagnostics.b_enhanced import RECO_PARENT, TRUTH_PARENT
                    from diagnostics.b_enh_metrics import (
                        MULT3_AXES, TRUTH_AXES, TRUTH_REGION, _parent_name,
                    )
                    from diagnostics.wp_antitag_reference import (
                        PARENT as WP_PARENT, REGION as WP_REGION,
                    )

                    if name in truth_files:
                        required_parents = [
                            (TRUTH_PARENT, len(TRUTH_AXES)),
                            (
                                f"NOSYS/{TRUTH_REGION}/"
                                f"{_parent_name(MULT3_AXES, TRUTH_REGION)}",
                                len(MULT3_AXES),
                            ),
                            (f"NOSYS/{WP_REGION}/{WP_PARENT}", 5),
                        ]
                    elif name in reco_files:
                        required_parents = [(RECO_PARENT, 8)]
                    else:
                        required_parents = []
                    for key, dimensions in required_parents:
                        parent = root_file.Get(key)
                        if (
                            not parent
                            or not parent.InheritsFrom("THnBase")
                            or parent.GetNdimensions() != dimensions
                        ):
                            raise RuntimeError(
                                "Missing or incompatible b-enhanced parent "
                                f"in {path}: {key}; expected {dimensions}D THnBase"
                            )
                checked += 1
            finally:
                root_file.Close()
    else:
        from postprocess_split import validate_split_output

        source_directory = context.split_input_dir(topology)
        schemes = context.split_schemes(topology)

        actual_workers = min(options.workers, len(expected))
        print(
            f"check inputs {topology}: workers requested={options.workers} "
            f"actual={actual_workers} sources={len(expected)}"
        )

        def validate_one(name):
            source = source_directory / name
            output = directory / name
            if not source.is_file():
                raise FileNotFoundError(
                    f"Cannot validate {output}: merged source is missing: {source}"
                )
            report = validate_split_output(
                source,
                output,
                topology,
                schemes,
                context.split_is_data(topology, name),
                context.split_selections(topology),
                context.split_raw_gn2_pairs(topology),
                context.split_score_projections(topology),
                context.split_wprobe_score_splits(topology),
                context.split_zll_raw_gn2_splits(topology),
                context.split_blep_score_splits(topology),
                context.split_settings(topology).get("tagged_mlb"),
                tuple(context.split_settings(topology).get("wprobe_auxiliary", ())),
                tuple(tuple(str(wp) for wp in entry) for entry in context.split_settings(topology).get("blep_wmax_partitions", ())),
                tuple(context.split_settings(topology).get("wprobe_candidate_splits", ())),
                context.split_settings(topology).get("muon_tag_side"),
                context.split_settings(topology).get("joint_hier3"),
            )
            return name, report

        if actual_workers == 1:
            validated = [
                validate_one(name)
                for name in expected
            ]
        else:
            completed = {}
            with ThreadPoolExecutor(
                max_workers=actual_workers,
                thread_name_prefix="simcali-check",
            ) as executor:
                futures = {
                    executor.submit(validate_one, name): name
                    for name in expected
                }
                for future in as_completed(futures):
                    name, report = future.result()
                    completed[name] = report

            validated = [
                (name, completed[name])
                for name in expected
            ]

        for name, report in validated:
            validation_reports[name] = report
            checked += 1

        if topology == "ttbar":
            for name in expected:
                source = source_directory / name
                root_file = ROOT.TFile.Open(str(source), "READ")
                if not root_file or root_file.IsZombie():
                    raise RuntimeError(f"Unreadable merged ROOT file: {source}")
                try:
                    variations.update(_ttbar_variation_directories(root_file))
                finally:
                    root_file.Close()

    print(f"{stage.capitalize()} samples: {checked}/{len(expected)} PASS")
    systematic_status = "not_applicable"
    if topology == "ttbar":
        if variations == {"NOSYS"}:
            systematic_status = "nominal_only"
            print(
                "Systematic coverage: NOMINAL/REDUCED VALIDATION ONLY - "
                "selection parents are available only under NOSYS"
            )
        elif variations:
            systematic_status = "unsupported_variations"
            raise RuntimeError(
                "Full-systematic WAnti inputs are unsupported by the current "
                f"nominal-only projection; merged variations={sorted(variations)}"
            )
        else:
            raise RuntimeError("No ROOT variation directories were found")
    return {
        **plan,
        "checked": checked,
        "variations": sorted(variations),
        "systematic_status": systematic_status,
        "validation_reports": validation_reports,
    }
