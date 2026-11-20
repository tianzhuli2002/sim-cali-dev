"""Exact fitted-template yield contracts for Fit-side truth calculations."""

from __future__ import annotations

import ctypes
import fnmatch
import math
import re
from pathlib import Path

from config_tools import fit_paths
from config_tools import histonames
from config_tools import norm_pt_bins
from config_tools import region_splits


_ELECTRON_CACHE: dict[tuple, dict[str, tuple[float, float]]] = {}

_ZLL_TRUTH_INTERVAL_CACHE: dict[tuple, tuple[float, float]] = {}


def _split_csv(value) -> list[str]:
    return [
        token.strip()
        for token in str(value or "").split(",")
        if token.strip()
    ]


def _parse_config_blocks(text: str) -> list[dict]:
    blocks: list[dict] = []
    current: dict | None = None

    for raw in text.splitlines():
        stripped = raw.strip()

        if not stripped or stripped.startswith("#"):
            continue

        key, separator, value = stripped.partition(":")
        if not separator:
            continue

        key = key.strip()
        value = value.strip()

        if key in {
            "Job",
            "Fit",
            "Region",
            "Sample",
            "NormFactor",
        }:
            if current is not None:
                blocks.append(current)

            current = {
                "_kind": key,
                key: value,
            }
            continue

        if current is not None:
            current[key] = value

    if current is not None:
        blocks.append(current)

    return blocks


def generated_sample_blocks(args) -> list[dict]:
    """Read historical generated Sample blocks from the resolved config.

    Generation-time callers pass their explicit in-memory blocks to the
    record helpers below.  This reader is retained for post-generation truth
    and plotting commands, where the config file is the source of record.
    """
    config_path = fit_paths.resolve_generated_config(args)

    if not config_path.is_file():
        raise FileNotFoundError(
            "Generated config is required to recover exact fitted "
            f"sample blocks: {config_path}"
        )
    stat = config_path.stat()
    signature = (str(config_path), stat.st_ino, stat.st_mtime_ns, stat.st_size)
    cache = getattr(args, "runtime_cache", None)
    cached = cache.get("generated_sample_blocks") if cache is not None else None
    if cached is not None and cached[0] == signature:
        return [dict(block) for block in cached[1]]
    blocks = [
        block
        for block in _parse_config_blocks(
            config_path.read_text()
        )
        if block.get("_kind") == "Sample"
    ]
    if cache is not None:
        cache["generated_sample_blocks"] = (signature, tuple(dict(block) for block in blocks))
    return blocks


def _config_normfactor_patterns(
    args,
    norm_name: str,
    sample_blocks=None,
) -> list[str]:
    """Read exact NormFactor Samples patterns when a config exists."""
    if sample_blocks is not None:
        return []
    config_path = fit_paths.resolve_generated_config(args)

    if not config_path.is_file():
        return []

    matches = [
        block
        for block in _parse_config_blocks(
            config_path.read_text()
        )
        if (
            block.get("_kind") == "NormFactor"
            and block.get("NormFactor") == norm_name
        )
    ]

    if len(matches) > 1:
        raise RuntimeError(
            f"Duplicate NormFactor blocks for {norm_name} "
            f"in {config_path}"
        )

    if not matches:
        return []

    return _split_csv(matches[0].get("Samples", ""))


def _derived_normfactor_patterns(
    args,
    norm_name: str,
) -> list[str]:
    """Derive patterns through the same naming policy as generation."""
    split_match = re.fullmatch(
        r"Norm_bLep_([bcl])_(\d+)_(\d+)_(mLB_.+)",
        norm_name,
    )

    if split_match:
        flavour = split_match.group(1)
        low = int(split_match.group(2))
        high = int(split_match.group(3))
        suffix = split_match.group(4)

        return _split_csv(
            histonames.samples_for_blep_mlb_normfactor_children(
                flavour,
                norm_pt_bins.fine_children(
                    args, f"Norm_bLep_{flavour}", (low, high)
                ),
                suffix,
                categories=region_splits.active_ttbar_b_enh_partition(args),
                score_categories=(
                    region_splits.blep_score_categories(args)
                    if region_splits.blep_score_parent_replaced(args, "100")
                    else ()
                ),
            )
        )

    blep_match = re.fullmatch(
        r"Norm_bLep_([bcl])_(\d+)_(\d+)",
        norm_name,
    )

    if blep_match:
        flavour = blep_match.group(1)
        low = int(blep_match.group(2))
        high = int(blep_match.group(3))

        mlb_flavours = set(
            getattr(args, "blep_mlb_flavours", []) or []
        )

        include_split = bool(
            region_splits.active_electron_fail_split(args)
        ) and flavour not in mlb_flavours and not (
            region_splits.blep_score_split(args)
            and region_splits.blep_score_parent_replaced(args, "100")
        )

        children = norm_pt_bins.fine_children(
            args, f"Norm_bLep_{flavour}", (low, high)
        )
        patterns = _split_csv(
            histonames.samples_for_blep_normfactor_children(
                flavour, children,
                categories=region_splits.active_ttbar_b_enh_partition(args),
                include_fail=not region_splits.electron_parent_replaced(args, "100"),
                include_split=include_split,
            )
        )
        score = region_splits.blep_score_split(args)
        if score:
            score_parents = tuple(
                parent for parent in score.parents
                if region_splits.blep_score_parent_replaced(args, parent)
            )
            if score_parents:
                patterns.append(
                    histonames.samples_for_blep_score_normfactor_children(
                        flavour,
                        children,
                        score_parents,
                        region_splits.blep_score_categories(args),
                        tuple(
                            split_bin.key
                            for split_bin in region_splits.active_electron_fail_split(args).bins
                        )
                        if (
                            region_splits.active_electron_fail_split(args)
                            and region_splits.blep_score_parent_replaced(args, "100")
                        )
                        else (),
                        region_splits.active_ttbar_b_enh_partition(args),
                    )
                )

        return patterns

    w_match = re.fullmatch(
        r"Norm_W_([bcl]{2}|lcl)_"
        r"(\d+)_(\d+)_(\d+)_(\d+)",
        norm_name,
    )

    if w_match:
        combo = w_match.group(1)
        pt1 = (
            int(w_match.group(2)),
            int(w_match.group(3)),
        )
        pt2 = (
            int(w_match.group(4)),
            int(w_match.group(5)),
        )

        combos = [combo]

        if combo == "lcl":
            pt1_label = f"{pt1[0]}_{pt1[1]}"
            pt2_label = f"{pt2[0]}_{pt2[1]}"

            combos = [
                item
                for item in ("ll", "lc", "cl")
                if item not in getattr(
                    args,
                    "exclude_w_probe_norms",
                    [],
                )
                and (
                    item,
                    pt1_label,
                    pt2_label,
                )
                not in getattr(
                    args,
                    "exclude_w_probe_norm_bins",
                    set(),
                )
            ]

        patterns: list[str] = []

        for item in combos:
            patterns.extend(
                _split_csv(
                    histonames.samples_for_w_probe_normfactor(
                        item,
                        pt1,
                        pt2,
                    )
                )
            )

        return list(dict.fromkeys(patterns))

    raise ValueError(
        f"Unsupported ttbar NormFactor name: {norm_name}"
    )


def normfactor_histogram_records(
    args,
    norm_name: str,
    sample_blocks=None,
    *,
    source_sample=None,
) -> list[dict]:
    """Resolve one NF to its exact fitted Sample/HistoName blocks."""
    patterns = _config_normfactor_patterns(
        args,
        norm_name,
        sample_blocks=sample_blocks,
    )

    if not patterns:
        patterns = _derived_normfactor_patterns(
            args,
            norm_name,
        )

    if source_sample is not None:
        blocks = sample_blocks if sample_blocks is not None else generated_sample_blocks(args)
        sample_blocks = [block for block in blocks
                         if source_sample in _split_csv(block.get('HistoFiles', ''))]
    return histogram_records_for_patterns(
        args, patterns, context=f"NormFactor {norm_name}",
        normfactor=norm_name, sample_blocks=sample_blocks,
    )


def histogram_records_for_patterns(
    args,
    patterns: list[str],
    *,
    context: str,
    normfactor: str = "",
    sample_blocks=None,
) -> list[dict]:
    """Resolve exact generated non-data sample/histogram records for patterns."""
    blocks = (
        [dict(block) for block in sample_blocks]
        if sample_blocks is not None
        else generated_sample_blocks(args)
    )
    records: list[dict] = []
    seen_samples: set[str] = set()
    seen_paths: set[str] = set()

    for block in blocks:
        sample_name = str(block.get("Sample", ""))

        if not sample_name:
            continue

        if not any(
            fnmatch.fnmatch(sample_name, pattern)
            for pattern in patterns
        ):
            continue

        if sample_name in seen_samples:
            raise RuntimeError(
                f"Duplicate generated Sample block: {sample_name}"
            )

        seen_samples.add(sample_name)

        sample_type = str(
            block.get("Type", "")
        ).upper()

        if sample_type == "DATA":
            raise RuntimeError(
                f"{context} unexpectedly matches "
                f"data Sample {sample_name}"
            )

        histogram_paths = _split_csv(
            block.get("HistoNames", "")
        )

        if not histogram_paths:
            raise RuntimeError(
                f"Sample {sample_name} matched by {context} "
                "has no HistoNames"
            )

        for histogram_path in histogram_paths:
            if histogram_path in seen_paths:
                raise RuntimeError(
                    f"Histogram path counted twice for {context}: "
                    f"{histogram_path}"
                )

            seen_paths.add(histogram_path)

            records.append(
                {
                    "normfactor": normfactor,
                    "sample_block": sample_name,
                    "sample_type": sample_type,
                    "sample_patterns": ",".join(patterns),
                    "histogram_path": histogram_path,
                    "regions": str(
                        block.get("Regions", "")
                    ),
                    "histofiles": str(
                        block.get("HistoFiles", "")
                    ),
                }
            )

    if not records:
        raise RuntimeError(
            f"{context} matched no generated "
            f"sample blocks; patterns={patterns}"
        )

    return records



def zll_truth_interval_point(
    args,
    sample_stem: str,
    flavour: str,
    working_point: str,
    bin_low: int,
    bin_high: int,
) -> tuple[float, float]:
    """Read one canonical unsplit Zll PCBT interval for truth references.

    This contract is deliberately independent of the active Fit region
    replacement.  Auxiliary GN2v01 score children must never redefine the
    physical PCBT efficiency used for the alt/nominal truth SF.
    """
    import ROOT

    sample_stem = str(sample_stem)
    if sample_stem.endswith(".root"):
        sample_stem = sample_stem[:-5]

    flavour = str(flavour)
    working_point = str(working_point)
    bin_low = int(bin_low)
    bin_high = int(bin_high)

    tagger = str(getattr(args, "zll_parent_tagger", "")).strip()
    if not tagger:
        raise RuntimeError(
            "Cannot resolve canonical Zll truth parent tagger"
        )

    key = (
        str(fit_paths.split_dir_for_args(args)),
        sample_stem,
        tagger,
        flavour,
        working_point,
        bin_low,
        bin_high,
    )
    cached = _ZLL_TRUTH_INTERVAL_CACHE.get(key)
    if cached is not None:
        return tuple(cached)

    region = (
        f"Zll_basic_final_{tagger}_"
        f"passPCBTWP{working_point}_{flavour}"
    )
    histogram_path = (
        f"pTSplits/{region}/"
        f"jet1_SV_mass_pt{bin_low}to{bin_high}_{region}"
    )
    filename = (
        Path(fit_paths.split_dir_for_args(args))
        / f"{sample_stem}.root"
    )

    root_file = ROOT.TFile.Open(str(filename), "READ")
    if not root_file or root_file.IsZombie():
        raise FileNotFoundError(
            f"Cannot open canonical Zll truth source: {filename}"
        )

    try:
        hist = root_file.Get(histogram_path)
        if not hist:
            raise RuntimeError(
                "Missing canonical Zll truth histogram: "
                f"file={filename}, path={histogram_path}"
            )
        point = _integral_observable(hist)
    finally:
        root_file.Close()

    _ZLL_TRUTH_INTERVAL_CACHE[key] = tuple(point)
    return tuple(point)


def zll_interval_sample_patterns(
    args,
    flavour: str,
    working_point: str,
    bin_low: int,
    bin_high: int,
) -> list[str]:
    """Return exact fitted Sample names for one Zll exclusive interval."""
    flavour = str(flavour)
    working_point = str(working_point)
    pt = (int(bin_low), int(bin_high))
    sample_flavour = "light" if flavour == "l" else flavour
    state = "fail" if working_point == "100" else f"pass_pcbt{working_point}"
    base = f"Zll_{sample_flavour}_jets_{state}_{pt[0]}_{pt[1]}"

    hier3 = region_splits.zll_hier3_split(args)
    if hier3 and region_splits.zll_hier3_parent_replaced(args, working_point, pt):
        names = [
            region_splits.zll_hier3_sample_name(flavour, category, pt)
            for category in region_splits.zll_hier3_categories(args)
        ]
        return names

    settings = getattr(args, "zll_score_split", None)
    replaced = []
    if settings:
        replaced = [
            parent
            for parent in settings.parents
            if region_splits.zll_score_parent_replaced(args, parent, pt)
            and region_splits.zll_score_parent_wp(parent)[0] == working_point
        ]
    if not replaced:
        return [base]
    if len(replaced) != 1:
        raise RuntimeError(
            "More than one Zll score split replaces the same fitted interval: "
            f"flavour={flavour}, WP={working_point}, pT={pt}, parents={replaced}"
        )
    names = [
        region_splits.zll_score_sample_name(flavour, replaced[0], category, pt)
        for category in region_splits.zll_score_categories(args, replaced[0])
    ]
    return names


def wprobe_attachment_records(args, attachments, sample_blocks=None) -> list[dict]:
    """Resolve exact fitted records for explicit (raw pair,W1 pT,W2 pT) attachments."""
    patterns = []
    for pair, leading, subleading in attachments:
        patterns.extend(_split_csv(
            histonames.samples_for_w_probe_normfactor(
                pair, leading, subleading
            )
        ))
    patterns = list(dict.fromkeys(patterns))
    return histogram_records_for_patterns(
        args,
        patterns,
        context=f"W-probe attachments {attachments}",
        sample_blocks=sample_blocks,
    )


def _tight_allocation_parent_record(args, blocks, flavour, bin_low, bin_high):
    """Physical 65-0 response parent of the archived score-allocation L/M/H control.

    The allocation transform conserves this parent. Its score children live in
    separate overlay files; tagging efficiencies must use the original selected
    pTSplits parent in each requested physical generator source, never one child
    or nominal overlay substituted for that source. Recognise only the complete
    published triplet, with its exact selection and histogram contract.
    """
    base = (f"{histonames.config_flavour_name(flavour)}_jets_pass_pcbt65_"
            f"{bin_low}_{bin_high}_WMax2_lt_WP90")
    children = {}
    for block in blocks:
        name = str(block.get("Sample", ""))
        if name in {f"{base}__{child}" for child in "LMH"}:
            child = name[-1]
            if child in children:
                raise RuntimeError(f"Duplicate tight allocation child: {name}")
            children[child] = block
    if not children:
        return None
    if set(children) != set("LMH") or any(block.get("Sample") == base for block in blocks):
        raise RuntimeError(f"Incomplete or overlapping tight allocation parent: {base}, children={sorted(children)}")
    parent_region = f"B_ENHANCED_PASSPCBT65_{bin_low}_{bin_high}_WMax2_lt_WP90"
    for child, block in children.items():
        expected = f"bLepTight_{flavour}_{bin_low}_{bin_high}_{child}"
        if block.get("HistoNames") != expected or block.get("Regions") != f"{parent_region}__{child}":
            raise RuntimeError(f"Wrong tight allocation child mapping: {base}__{child}: {block}")
    region = f"Electron_basic_final_{args.reco_alg}_B_WMax2_lt_WP90_passPCBTWP65_{flavour}"
    return {
        "sample_block": base,
        "histogram_path": f"pTSplits/{region}/jet_bLep_SV_mass_pt{bin_low}to{bin_high}_{region}",
        "allocation_children": tuple(f"{base}__{child}" for child in "LMH"),
    }


def electron_pcbt_histogram_records(
    args,
    flavour: str,
    working_point: str,
    bin_low: int,
    bin_high: int,
    sample_blocks=None,
) -> list[dict]:
    """Resolve one electron exclusive-PCBT bin to fitted templates."""
    flavour_name = histonames.config_flavour_name(
        flavour
    )
    working_point = str(working_point)

    categories = region_splits.active_ttbar_b_enh_partition(args)
    suffixes = [""] if not categories else [f"_{category.token}" for category in categories]
    score = region_splits.blep_score_split(args)
    selected_score_paths = set()
    if score and region_splits.blep_score_parent_replaced(args, working_point):
        patterns = []
        for category in region_splits.blep_score_categories(args):
            for mlb_bin in region_splits.blep_score_mlb_bins(args, working_point):
                mlb_suffix = None if mlb_bin is None else mlb_bin.key
                base = histonames.blep_score_sample_name(
                    flavour,
                    working_point,
                    category,
                    (int(bin_low), int(bin_high)),
                    mlb_suffix,
                )
                if categories:
                    scope = score.wmax_categories
                    patterns.extend(f"{base}_{partition.token}" for partition in categories
                                    if not scope or partition.token in scope)
                else:
                    patterns.append(base)
                    if (getattr(args, "ttbar_b_enh_sel", "base") == "WAnti90"
                            and score.score == "cvsb"):
                        # Exact published A90 path for the same selected physics
                        # population; do not accept arbitrary WMax categories.
                        selected_score_paths.add(histonames.blep_score_histoname(
                            args, working_point, category, flavour,
                            (int(bin_low), int(bin_high)), mlb_suffix,
                        ))
        if categories and score.wmax_categories:
            patterns.extend(f"{flavour_name}_jets_pass_pcbt{working_point}_{bin_low}_{bin_high}_{partition.token}"
                            for partition in categories if partition.token not in score.wmax_categories)
    elif working_point == "100":
        patterns = [
            pattern for suffix in suffixes for pattern in (
                f"{flavour_name}_jets_fail_{bin_low}_{bin_high}{suffix}",
                f"{flavour_name}_jets_fail_split_*_{bin_low}_{bin_high}{suffix}",
            )
        ]
    else:
        patterns = [
            f"{flavour_name}_jets_pass_pcbt{working_point}_{bin_low}_{bin_high}{suffix}"
            for suffix in suffixes
        ]

    blocks = (
        [dict(block) for block in sample_blocks]
        if sample_blocks is not None
        else generated_sample_blocks(args)
    )
    # Efficiencies need the physical templates: fold the bLep D_b children back into their parents.
    from config_tools.bottom_subinterval import A90_PARTITION_ROOT, A90_SELECTION_ROOT, parent_blocks
    blocks = parent_blocks(blocks)
    records: list[dict] = []
    seen_paths: set[str] = set()
    if working_point == "65":
        parent = _tight_allocation_parent_record(args, blocks, flavour, bin_low, bin_high)
        if parent is not None:
            if not any(fnmatch.fnmatch(parent["sample_block"], pattern) for pattern in patterns):
                raise RuntimeError(
                    f"Tight allocation parent is outside the active electron selection: "
                    f"parent={parent['sample_block']}, patterns={patterns}"
                )
            records.append(parent)
            seen_paths.add(parent["histogram_path"])

    active_region = (
        region_splits.apply_ttbar_b_enh_selection(
            (
                f"Electron_basic_final_"
                f"{args.reco_alg}_B"
            ),
            getattr(
                args,
                "ttbar_b_enh_sel",
                "base",
            ),
        )
    )

    for block in blocks:
        sample_name = str(block.get("Sample", ""))

        if not any(
            fnmatch.fnmatch(sample_name, pattern)
            for pattern in patterns
        ):
            continue

        for histogram_path in _split_csv(
            block.get("HistoNames", "")
        ):
            if not histogram_path.startswith(
                "pTSplits/"
            ):
                raise RuntimeError(
                    "Electron Fit efficiency source is not "
                    f"a pTSplits histogram: {histogram_path}"
                )

            # A90-only model: the 65-0 parent rebuilt from the D_b children keeps the partition spelling
            # ..._WMax2_lt_WP90_passPCBTWP65, bin-for-bin the same histograms as ..._WAnti90_passPCBTWP65.
            a90_parent = (active_region == A90_SELECTION_ROOT
                          and f"/{A90_PARTITION_ROOT}_passPCBTWP65_" in histogram_path)
            if active_region not in histogram_path and histogram_path not in selected_score_paths and not a90_parent:
                raise RuntimeError(
                    "Electron efficiency histogram does not use "
                    f"the active selection {active_region}: "
                    f"{histogram_path}"
                )

            if histogram_path in seen_paths:
                raise RuntimeError(
                    "Duplicate electron efficiency histogram: "
                    f"{histogram_path}"
                )

            seen_paths.add(histogram_path)

            records.append(
                {
                    "sample_block": sample_name,
                    "histogram_path": histogram_path,
                }
            )

    if not records:
        raise RuntimeError(
            "No electron Fit templates found for "
            f"flavour={flavour}, WP={working_point}, "
            f"pT=[{bin_low},{bin_high}), "
            f"patterns={patterns}"
        )

    return records


def _integral_observable(hist) -> tuple[float, float]:
    """Integrate physical SV underflow and all regular bins."""
    error = ctypes.c_double(0.0)

    value = float(
        hist.IntegralAndError(
            0,
            hist.GetNbinsX(),
            error,
        )
    )
    variance = float(error.value) ** 2

    if (
        not math.isfinite(value)
        or not math.isfinite(variance)
        or variance < 0.0
    ):
        raise RuntimeError(
            "Invalid fitted-template integral: "
            f"sumw={value}, sumw2={variance}"
        )

    return value, variance


def sum_histogram_records(
    args,
    sample_stem: str,
    records: list[dict],
) -> tuple[float, float]:
    """Sum exact histogram records from one physical source file."""
    import ROOT

    sample_stem = str(sample_stem)
    if sample_stem.endswith(".root"):
        sample_stem = sample_stem[:-5]

    paths = [
        str(record["histogram_path"])
        for record in records
    ]

    upstream_paths = [
        path for path in paths
        if not path.startswith("pTSplits/")
    ]
    if upstream_paths:
        raise RuntimeError(
            "Fit yield calculations may read only fit-ready pTSplits "
            f"histograms; upstream paths={upstream_paths}"
        )

    filename = (
        Path(fit_paths.split_dir_for_args(args))
        / f"{sample_stem}.root"
    )
    root_file = ROOT.TFile.Open(
        str(filename),
        "READ",
    )

    if not root_file or root_file.IsZombie():
        raise FileNotFoundError(
            f"Cannot open yield source: {filename}"
        )

    total = 0.0
    variance = 0.0

    try:
        for record in records:
            histogram_path = str(
                record["histogram_path"]
            )
            hist = root_file.Get(histogram_path)

            if not hist:
                raise RuntimeError(
                    "Missing fitted histogram: "
                    f"file={filename}, "
                    f"path={histogram_path}"
                )

            value, sumw2 = _integral_observable(hist)
            total += value
            variance += sumw2
    finally:
        root_file.Close()

    if (
        not math.isfinite(total)
        or not math.isfinite(variance)
        or variance < 0.0
    ):
        raise RuntimeError(
            "Invalid summed fitted-template yield: "
            f"sample={sample_stem}, "
            f"sumw={total}, sumw2={variance}"
        )

    return total, variance


def electron_pcbt_bin_points(
    args,
    sample_stem: str,
    flavour: str,
    bin_low: int,
    bin_high: int,
    sample_blocks=None,
) -> dict[str, tuple[float, float]]:
    """Return every exclusive electron PCBT-bin yield exactly once."""
    selection = str(
        getattr(args, "ttbar_b_enh_sel", "base")
    )

    key = (
        fit_paths.split_dir_for_args(args),
        str(sample_stem),
        selection,
        tuple(category.token for category in region_splits.active_ttbar_b_enh_partition(args)),
        str(flavour),
        int(bin_low),
        int(bin_high),
        tuple(
            str(wp)
            for wp in args.working_points
        ),
        repr(getattr(args, "blep_score_split", None)),
        tuple((str(block.get("Sample", "")), str(block.get("HistoNames", "")))
              for block in sample_blocks) if sample_blocks is not None else None,
    )

    if key in _ELECTRON_CACHE:
        return dict(_ELECTRON_CACHE[key])

    points: dict[str, tuple[float, float]] = {}

    for wp in [
        *[
            str(value)
            for value in args.working_points
        ],
        "100",
    ]:
        records = electron_pcbt_histogram_records(
            args,
            flavour,
            wp,
            bin_low,
            bin_high,
            sample_blocks=sample_blocks,
        )

        points[wp] = sum_histogram_records(
            args,
            sample_stem,
            records,
        )

    _ELECTRON_CACHE[key] = dict(points)
    return points


def electron_pcbt_pass_fail_point(
    args,
    sample_stem: str,
    flavour: str,
    working_point: str,
    bin_low: int,
    bin_high: int,
    sample_blocks=None,
) -> tuple[float, float, float, float]:
    """Return pass/fail Sumw and Sumw2 from exclusive fitted bins."""
    working_point = str(working_point)

    points = electron_pcbt_bin_points(
        args,
        sample_stem,
        flavour,
        bin_low,
        bin_high,
        sample_blocks=sample_blocks,
    )

    if working_point not in points:
        raise RuntimeError(
            f"Unknown PCBT bin {working_point}; "
            f"available={sorted(points)}"
        )

    pass_sumw, pass_sumw2 = points[working_point]

    fail_sumw = sum(
        value
        for wp, (value, _) in points.items()
        if wp != working_point
    )
    fail_sumw2 = sum(
        value
        for wp, (_, value) in points.items()
        if wp != working_point
    )

    return (
        pass_sumw,
        fail_sumw,
        pass_sumw2,
        fail_sumw2,
    )
