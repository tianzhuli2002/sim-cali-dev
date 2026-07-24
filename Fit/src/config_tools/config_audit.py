"""Structural audit for generated TREx configs."""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
import fnmatch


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

    return regions, samples, normfactors, normfactor_samples, sample_regions


def normfactor_parameter_map(text: str) -> dict[str, dict[str, list[str]]]:
    """Resolve every NormFactor pattern to its exact samples and regions."""
    _, samples, normfactors, normfactor_samples, sample_regions = _parse_config(text)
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
    regions, samples, normfactors, normfactor_samples, sample_regions = _parse_config(text)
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

    for sample, refs in sorted(sample_regions.items()):
        missing = [ref for ref in refs if ref not in region_set]
        if missing:
            errors.append(
                f"    Sample {sample} references Region names that do not exist:\n"
                + "\n".join(f"      {ref}" for ref in missing)
            )

    parameter_map = normfactor_parameter_map(text)
    for name, attachment in sorted(parameter_map.items()):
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
