"""Structural audit for generated TREx configs."""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
import fnmatch
import math
import re


def _split_csv(value: str) -> list[str]:
    return [token.strip() for token in str(value).split(",") if token.strip()]


def _related_samples(missing_ref: str, samples: list[str]) -> list[str]:
    prefix = missing_ref.split("*", 1)[0].rstrip("_")
    if prefix:
        related = [sample for sample in samples if sample.startswith(prefix)]
        if related:
            return related[:20]

    tokens = [token for token in missing_ref.replace("*", "").split("_") if token]
    if len(tokens) >= 3:
        needle = "_".join(tokens[:3])
        related = [sample for sample in samples if needle in sample]
        if related:
            return related[:20]
    return []


def _parse_config(text: str):
    regions = []
    samples = []
    normfactor_samples = defaultdict(list)
    normfactors = []
    sample_regions = defaultdict(list)
    sample_types = {}

    current_kind = None
    current_name = None

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if ":" not in line:
            continue
        key, value = [part.strip() for part in line.split(":", 1)]
        if key in {"Region", "Sample", "NormFactor"}:
            current_kind = key
            current_name = value
            if key == "Region":
                regions.append(value)
            elif key == "Sample":
                samples.append(value)
            elif key == "NormFactor":
                normfactors.append(value)
            continue
        if current_kind == "NormFactor" and key == "Samples":
            normfactor_samples[current_name].extend(_split_csv(value))
        elif current_kind == "Sample" and key == "Regions":
            sample_regions[current_name].extend(_split_csv(value))
        elif current_kind == "Sample" and key == "Type":
            sample_types[current_name] = value.upper()

    return regions, samples, normfactors, normfactor_samples, sample_regions, sample_types


def normfactor_parameter_map(text: str) -> dict[str, dict[str, list[str]]]:
    """Resolve every NormFactor pattern to its exact samples and regions."""
    _, samples, normfactors, normfactor_samples, sample_regions, _ = _parse_config(text)
    result = {}
    for name in normfactors:
        patterns = normfactor_samples.get(name, [])
        resolved_samples = sorted(
            sample
            for sample in samples
            if any(
                fnmatch.fnmatch(sample, pattern) if "*" in pattern else sample == pattern
                for pattern in patterns
            )
        )
        regions = sorted(
            {
                region
                for sample in resolved_samples
                for region in sample_regions.get(sample, [])
            }
        )
        result[name] = {
            "sample_patterns": list(patterns),
            "samples": resolved_samples,
            "regions": regions,
        }
    return result


def audit_config_text(text: str) -> None:
    regions, samples, normfactors, normfactor_samples, sample_regions, sample_types = _parse_config(text)
    region_set = set(regions)
    sample_set = set(samples)
    errors = []

    duplicate_regions = [name for name, count in Counter(regions).items() if count > 1]
    if duplicate_regions:
        errors.append(
            "duplicate Region names:\n"
            + "\n".join(f"      {name}" for name in sorted(duplicate_regions))
        )

    duplicate_samples = [name for name, count in Counter(samples).items() if count > 1]
    if duplicate_samples:
        errors.append(
            "duplicate Sample names:\n"
            + "\n".join(f"      {name}" for name in sorted(duplicate_samples))
        )

    duplicate_normfactors = [
        name for name, count in Counter(normfactors).items() if count > 1
    ]
    if duplicate_normfactors:
        errors.append(
            "duplicate NormFactor names:\n"
            + "\n".join(f"      {name}" for name in sorted(duplicate_normfactors))
        )

    for normfactor, refs in sorted(normfactor_samples.items()):
        missing = []
        for ref in refs:
            if "*" in ref:
                exists = any(fnmatch.fnmatch(sample, ref) for sample in samples)
            else:
                exists = ref in sample_set
            if not exists:
                missing.append(ref)
        if missing:
            details = [
                f"    NormFactor {normfactor} references samples that do not exist:",
                *[f"      {ref}" for ref in missing],
            ]
            related = []
            for ref in missing:
                related.extend(_related_samples(ref, samples))
            related = list(dict.fromkeys(related))
            if related:
                details.extend(
                    ["    Existing related samples:"]
                    + [f"      {sample}" for sample in related[:20]]
                )
            errors.append("\n".join(details))
        multiply_matched = [
            sample
            for sample in samples
            if sum(
                fnmatch.fnmatch(sample, ref) if "*" in ref else sample == ref
                for ref in refs
            ) > 1
        ]
        if multiply_matched:
            errors.append(
                f"    NormFactor {normfactor} attaches more than once to sample(s): "
                f"{multiply_matched[:20]}"
            )

    for sample, refs in sorted(sample_regions.items()):
        missing = [ref for ref in refs if ref not in region_set]
        if missing:
            errors.append(
                f"    Sample {sample} references Region names that do not exist:\n"
                + "\n".join(f"      {ref}" for ref in missing)
            )

    parameter_map = normfactor_parameter_map(text)
    for name, attachment in sorted(parameter_map.items()):
        attached_data = [
            sample for sample in attachment["samples"]
            if sample_types.get(sample) == "DATA"
        ]
        if attached_data:
            errors.append(
                f"    NormFactor {name} is attached to DATA sample(s): {attached_data}"
            )
        if not name.startswith("Norm_W_"):
            continue
        if "PCBT" in name.upper():
            errors.append(
                f"    W-probe NormFactor {name} is PCBT-specific; "
                "the common rate must be shared across PCBT migration categories"
            )
        if len(attachment["regions"]) < 2:
            errors.append(
                f"    W-probe NormFactor {name} resolves to fewer than two regions: "
                f"{attachment['regions']}"
            )

    if errors:
        raise RuntimeError("Generated config audit failed:\n" + "\n".join(errors))


def audit_config_file(path) -> None:
    audit_config_text(Path(path).read_text())


def audit_all_histogram_references(path) -> dict:
    """Require every exact histogram referenced by every generated Sample."""
    return _audit_histograms_containing(path, None, "generated-config")


# Valid-score category token -> its invalid sibling.  Fit products are
# valid-only: an invalid-score child is never a fit region.  If the input
# still carries the sibling histogram, it must be exactly empty, otherwise
# jets would silently leave the fitted parent.
_VALID_TO_INVALID_TOKENS = (
    (re.compile(r"_(low|high)_t(\d+p\d+)_"), r"_invalid_t\2_"),
    (re.compile(r"GN2(lt|ge)(\d+p?\d*)"), r"GN2invalid\2"),
)


def invalid_score_siblings(name: str) -> set[str]:
    siblings = set()
    for pattern, replacement in _VALID_TO_INVALID_TOKENS:
        if pattern.search(name):
            siblings.add(pattern.sub(replacement, name, count=1))
    return siblings - {name}


def _require_binning_edges(histogram, block, binning, root_path, name) -> None:
    """TREx rebins each input to its Region Binning: every edge must be an edge of the input histogram axis."""
    axis = histogram.GetXaxis()
    available = [axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)]
    for region in block.get("regions", ()):
        for edge in binning.get(region, ()):
            if not any(abs(edge - value) <= 1e-9 * max(1.0, abs(value)) for value in available):
                raise RuntimeError(
                    f"Region {region} Binning edge {edge:g} is not a bin edge of the input histogram for Sample "
                    f"{block['sample']}: file={root_path}, histogram={name}, axis {available[0]:g}..{available[-1]:g} "
                    f"in {axis.GetNbins()} bins"
                )


def _audit_histograms_containing(path, token: str | None, context: str) -> dict:
    import ROOT

    config_path = Path(path)
    text = config_path.read_text()
    histo_path = None
    current_kind = None
    current_name = None
    blocks = []
    binning = {}
    current_block = None
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#") or ":" not in line:
            continue
        key, value = [part.strip() for part in line.split(":", 1)]
        if key in {"Job", "Sample", "Region", "NormFactor", "Fit"}:
            current_kind, current_name = key, value
            if key == "Sample":
                current_block = {"sample": value}
                blocks.append(current_block)
            else:
                current_block = None
            continue
        if current_kind == "Job" and key == "HistoPath":
            histo_path = Path(value)
        elif current_kind == "Region" and key == "Binning":
            binning[current_name] = [float(x) for x in _split_csv(value)]
        elif current_kind == "Sample" and current_block is not None:
            if key == "HistoFiles":
                current_block["files"] = _split_csv(value)
            elif key == "HistoNames":
                current_block["names"] = _split_csv(value)
            elif key == "Regions":
                current_block["regions"] = _split_csv(value)

    selected = blocks if token is None else [
        block for block in blocks
        if any(token in name for name in block.get("names", ()))
    ]
    if not selected:
        raise RuntimeError(
            f"Generated config contains no selected {context} histogram references: {path}"
        )
    if histo_path is None:
        raise RuntimeError(f"Generated config has no Job.HistoPath: {path}")

    ROOT.gROOT.SetBatch(True)
    handles = {}
    checked = 0
    invalid_checked = set()
    try:
        for block in selected:
            files = block.get("files", ())
            names = list(block.get("names", ())) if token is None else [
                name for name in block.get("names", ()) if token in name
            ]
            if not files or not names:
                raise RuntimeError(
                    f"Incomplete {context} source declaration for Sample {block['sample']} in {path}"
                )
            for stem in files:
                root_path = histo_path / (stem if stem.endswith(".root") else f"{stem}.root")
                root_path = root_path.resolve()
                if root_path not in handles:
                    if not root_path.is_file():
                        raise FileNotFoundError(
                            f"Missing {context} ROOT input for Sample {block['sample']}: {root_path}"
                        )
                    handle = ROOT.TFile.Open(str(root_path), "READ")
                    if not handle or handle.IsZombie():
                        raise RuntimeError(
                            f"Cannot open {context} ROOT input for Sample {block['sample']}: {root_path}"
                        )
                    handles[root_path] = handle
                handle = handles[root_path]
                for name in names:
                    histogram = handle.Get(name)
                    if not histogram:
                        raise RuntimeError(
                            f"Missing required {token or context} histogram for Sample {block['sample']}: "
                            f"file={root_path}, histogram={name}"
                        )
                    if not histogram.InheritsFrom("TH1") or histogram.GetDimension() != 1:
                        raise RuntimeError(
                            f"Required {token or context} object has the wrong ROOT class/dimension for "
                            f"Sample {block['sample']}: file={root_path}, histogram={name}, "
                            f"class={histogram.ClassName()}"
                        )
                    for index in range(histogram.GetNbinsX() + 2):
                        if not math.isfinite(float(histogram.GetBinContent(index))) or not math.isfinite(
                            float(histogram.GetBinError(index))
                        ):
                            raise RuntimeError(
                                f"Non-finite required {token or context} histogram bin for Sample "
                                f"{block['sample']}: file={root_path}, histogram={name}, bin={index}"
                            )
                    _require_binning_edges(histogram, block, binning, root_path, name)
                    checked += 1
                    for sibling in invalid_score_siblings(name):
                        if (root_path, sibling) in invalid_checked:
                            continue
                        invalid_checked.add((root_path, sibling))
                        invalid = handle.Get(sibling)
                        if not invalid:
                            continue
                        total = sum(abs(float(invalid.GetBinContent(i))) + float(invalid.GetBinError(i)) ** 2
                                    for i in range(invalid.GetNbinsX() + 2))
                        if total != 0.0:
                            raise RuntimeError(
                                "Valid-only score contract violated: the invalid-score sibling of a "
                                f"fitted category is non-empty (sum|w|+SumW2={total:.6g}); "
                                f"file={root_path}, fitted={name}, invalid={sibling}. Rebuild the "
                                "product upstream with valid-only categories."
                            )
    finally:
        for handle in handles.values():
            handle.Close()
    return {
        "token": token or "all",
        "files": len(handles),
        "histograms": checked,
        "invalid_siblings_checked": len(invalid_checked),
        "samples": sorted({block["sample"] for block in selected}),
    }
