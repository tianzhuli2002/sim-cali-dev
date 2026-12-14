#!/usr/bin/env python3
"""Comment out DSIDs in a FastFrames config when metadata tuples are missing.

The script scans the metadata filelist and sum-of-weights files referenced by a
config, intersects the available (DSID, campaign, simulation_type) tuples, and
comments out any DSID entries in the `samples:` block that are not present in
that intersection.

It preserves the original YAML text as much as possible by editing lines
directly instead of dumping parsed YAML back to disk.
"""

from __future__ import annotations

import argparse
import copy
import re
import shutil
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Iterable


DSID_RE = re.compile(r"\b(\d{6})\b")
ZERO_RE = re.compile(r"\b0\b")
CAMPAIGN_RE = re.compile(r"\b(mc\d+[a-z])\b", re.IGNORECASE)
SIM_RE = re.compile(r"\b(fullsim|afii|atlfast|fastsim|fs)\b", re.IGNORECASE)


def normalize_simulation(sim: str | None) -> str | None:
    if not sim:
        return None
    token = sim.strip().strip("'\"").lower()
    if token in {"fullsim", "fs"}:
        return "fullsim"
    if token in {"afii", "atlfast", "fastsim"}:
        return "afii"
    if token == "data":
        return "data"
    return token or None


def extract_dsid(text: str, *, allow_zero: bool = False) -> int | None:
    match = DSID_RE.search(text)
    if match:
        return int(match.group(1))
    if allow_zero:
        zero = ZERO_RE.search(text)
        if zero:
            return 0
    return None


def first_campaign(text: str) -> str | None:
    match = CAMPAIGN_RE.search(text)
    return match.group(1).lower() if match else None


def first_simulation(text: str) -> str | None:
    match = SIM_RE.search(text)
    return normalize_simulation(match.group(1)) if match else None


def indent_of(text: str) -> int:
    return len(text) - len(text.lstrip(" "))


def parse_inline_list(text: str) -> list[str]:
    value = text.strip()
    if not value.startswith("[") or not value.endswith("]"):
        return []
    inner = value[1:-1].strip()
    if not inner:
        return []
    items = []
    for part in inner.split(","):
        item = part.strip().strip("'\"")
        if item:
            items.append(item)
    return items


def parse_block_list(lines: list[str], start_idx: int) -> tuple[list[tuple[int, str]], int]:
    """Parse a YAML block list starting at *start_idx*.

    Returns a list of (line_index, raw_item_text) pairs for active item lines and
    the index where the block ends.
    """

    key_line = lines[start_idx]
    key_indent = indent_of(key_line)
    items: list[tuple[int, str]] = []
    idx = start_idx + 1
    while idx < len(lines):
        line = lines[idx]
        stripped = line.strip()
        if not stripped:
            idx += 1
            continue
        if stripped.startswith("#"):
            idx += 1
            continue
        if indent_of(line) <= key_indent:
            break
        content = line.lstrip()
        if content.startswith("-"):
            item = content[1:].split("#", 1)[0].strip()
            items.append((idx, item))
        idx += 1
    return items, idx


@dataclass
class MetadataSummary:
    path: Path
    strict_tuples: set[tuple[int, str, str]] = field(default_factory=set)
    loose_dsids: set[int] = field(default_factory=set)
    incomplete_lines: list[str] = field(default_factory=list)
    campaigns: set[str] = field(default_factory=set)
    sim_types: set[str] = field(default_factory=set)
    dsids_by_campaign_sim: dict[tuple[str, str], set[int]] = field(default_factory=lambda: defaultdict(set))


@dataclass
class SampleBlock:
    name: str
    start_idx: int
    end_idx: int
    name_line: str
    campaigns: list[str]
    simulation_type: str | None
    dsids: list[tuple[int, int, str]]  # (value, line_index, raw_text)
    campaigns_line_idx: int | None = None
    simulation_line_idx: int | None = None
    dsids_line_idx: int | None = None
    dsids_style: str = "missing"  # missing, inline, block
    dsids_inline_values: list[int] = field(default_factory=list)
    dsids_item_lines: list[tuple[int, int, str]] = field(default_factory=list)

    @property
    def is_data(self) -> bool:
        return normalize_simulation(self.simulation_type) == "data"


@dataclass
class SampleDecision:
    keep_dsids: list[int] = field(default_factory=list)
    disable_dsids: list[int] = field(default_factory=list)
    missing_tuples: dict[int, list[tuple[int, str, str]]] = field(default_factory=dict)
    ambiguous: bool = False
    ambiguity_reason: str | None = None


def parse_metadata_file(path: Path) -> MetadataSummary:
    summary = MetadataSummary(path=path)
    for line_no, line in enumerate(path.read_text().splitlines(), start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        dsid = extract_dsid(line)
        if dsid is None:
            continue
        campaign = first_campaign(line)
        sim = first_simulation(line)
        if campaign and sim:
            summary.strict_tuples.add((dsid, campaign, sim))
            summary.campaigns.add(campaign)
            summary.sim_types.add(sim)
            summary.dsids_by_campaign_sim[(campaign, sim)].add(dsid)
        else:
            summary.loose_dsids.add(dsid)
            summary.incomplete_lines.append(f"{line_no}: {line.rstrip()}")
    return summary


def parse_sample_blocks(lines: list[str]) -> list[SampleBlock]:
    samples_idx = None
    for idx, line in enumerate(lines):
        if line.strip() == "samples:":
            samples_idx = idx
            break
    if samples_idx is None:
        raise ValueError("Could not find top-level `samples:` block")

    blocks: list[SampleBlock] = []
    idx = samples_idx + 1
    while idx < len(lines):
        line = lines[idx]
        if line.startswith("  - name:"):
            start_idx = idx
            name = line.split(":", 1)[1].strip().strip("'\"")
            end_idx = idx + 1
            while end_idx < len(lines) and not lines[end_idx].startswith("  - name:"):
                end_idx += 1
            block_lines = lines[start_idx:end_idx]
            campaigns = []
            simulation_type = None
            dsids: list[tuple[int, int, str]] = []
            campaigns_line_idx = None
            simulation_line_idx = None
            dsids_line_idx = None
            dsids_style = "missing"
            dsids_inline_values: list[int] = []
            dsids_item_lines: list[tuple[int, int, str]] = []

            for rel_idx, block_line in enumerate(block_lines):
                abs_idx = start_idx + rel_idx
                stripped = block_line.strip()
                if re.match(r"^\s*campaigns:\s*", block_line):
                    campaigns_line_idx = abs_idx
                    after = block_line.split(":", 1)[1].strip()
                    if after.startswith("[") and after.endswith("]"):
                        campaigns = [item for item in parse_inline_list(after)]
                    else:
                        list_items, _ = parse_block_list(lines, abs_idx)
                        campaigns = [item.strip().strip("'\"") for _, item in list_items if item.strip()]
                elif re.match(r"^\s*simulation_type:\s*", block_line):
                    simulation_line_idx = abs_idx
                    simulation_type = normalize_simulation(block_line.split(":", 1)[1].strip())
                elif re.match(r"^\s*dsids:\s*", block_line):
                    dsids_line_idx = abs_idx
                    after = block_line.split(":", 1)[1].strip()
                    if after.startswith("[") and after.endswith("]"):
                        dsids_style = "inline"
                        dsids_inline_values = []
                        for item in parse_inline_list(after):
                            dsid_value = extract_dsid(item, allow_zero=True)
                            if dsid_value is not None:
                                dsids_inline_values.append(dsid_value)
                                dsids.append((dsid_value, abs_idx, item))
                    else:
                        dsids_style = "block"
                        item_lines, _ = parse_block_list(lines, abs_idx)
                        dsids_item_lines = []
                        for item_line_idx, raw_item in item_lines:
                            dsid_value = extract_dsid(raw_item, allow_zero=True)
                            if dsid_value is not None:
                                dsids.append((dsid_value, item_line_idx, raw_item))
                                dsids_item_lines.append((item_line_idx, dsid_value, raw_item))

            blocks.append(
                SampleBlock(
                    name=name,
                    start_idx=start_idx,
                    end_idx=end_idx,
                    name_line=line,
                    campaigns=campaigns,
                    simulation_type=simulation_type,
                    dsids=dsids,
                    campaigns_line_idx=campaigns_line_idx,
                    simulation_line_idx=simulation_line_idx,
                    dsids_line_idx=dsids_line_idx,
                    dsids_style=dsids_style,
                    dsids_inline_values=dsids_inline_values,
                    dsids_item_lines=dsids_item_lines,
                )
            )
            idx = end_idx
        else:
            idx += 1
    return blocks


def build_metadata_intersection(
    filelist: MetadataSummary, sumweights: MetadataSummary
) -> tuple[set[tuple[int, str, str]], set[int], dict[tuple[str, str], set[int]], set[str], set[str], bool]:
    strict_intersection = filelist.strict_tuples & sumweights.strict_tuples
    available_dsids = {dsid for dsid, _, _ in strict_intersection}
    by_campaign_sim: dict[tuple[str, str], set[int]] = defaultdict(set)
    campaigns = set()
    sims = set()
    for dsid, campaign, sim in strict_intersection:
        by_campaign_sim[(campaign, sim)].add(dsid)
        campaigns.add(campaign)
        sims.add(sim)
    use_loose_fallback = not filelist.strict_tuples and not sumweights.strict_tuples
    if use_loose_fallback:
        loose_dsids = filelist.loose_dsids & sumweights.loose_dsids
        for dsid in loose_dsids:
            available_dsids.add(dsid)
        return strict_intersection, available_dsids, by_campaign_sim, campaigns, sims, True
    return strict_intersection, available_dsids, by_campaign_sim, campaigns, sims, False


def decide_for_sample(
    sample: SampleBlock,
    available_tuples: set[tuple[int, str, str]],
    available_dsids: set[int],
    metadata_campaigns: set[str],
    metadata_sims: set[str],
    fallback_used: bool,
) -> SampleDecision:
    decision = SampleDecision()
    sim = normalize_simulation(sample.simulation_type)
    if sample.is_data:
        decision.keep_dsids = [dsid for dsid, _, _ in sample.dsids]
        return decision

    if not sample.campaigns:
        if len(metadata_campaigns) == 1:
            sample.campaigns = sorted(metadata_campaigns)
        else:
            decision.ambiguous = True
            decision.ambiguity_reason = "campaigns missing and metadata has multiple campaigns"
            return decision

    if sim is None:
        if len(metadata_sims) == 1:
            sample.simulation_type = next(iter(metadata_sims))
            sim = sample.simulation_type
        else:
            decision.ambiguous = True
            decision.ambiguity_reason = "simulation_type missing and metadata has multiple simulation types"
            return decision

    for dsid, _, _ in sample.dsids:
        if dsid == 0 and sim == "data":
            decision.keep_dsids.append(dsid)
            continue
        missing: list[tuple[int, str, str]] = []
        if fallback_used:
            if dsid not in available_dsids:
                missing.append((dsid, sample.campaigns[0], sim))
        else:
            for campaign in sample.campaigns:
                tuple_key = (dsid, campaign, sim)
                if tuple_key not in available_tuples:
                    missing.append(tuple_key)
        if missing:
            decision.disable_dsids.append(dsid)
            decision.missing_tuples[dsid] = missing
        else:
            if dsid in available_dsids:
                decision.keep_dsids.append(dsid)
            else:
                # If metadata only had loose fallback values, allow by DSID.
                decision.keep_dsids.append(dsid)
    return decision


def format_tuple(t: tuple[int, str, str]) -> str:
    return f"{t[0]} {t[1]} {t[2]}"


def comment_missing_dsids_in_block(
    lines: list[str],
    sample: SampleBlock,
    decision: SampleDecision,
    *,
    is_last_active_before_disable: bool,
) -> list[str]:
    new_lines = lines[:]
    missing_dsids = set(decision.disable_dsids)
    if not missing_dsids:
        return new_lines

    if sample.dsids_style == "inline":
        active = [dsid for dsid in sample.dsids_inline_values if dsid not in missing_dsids]
        disabled_lines = []
        indent = " " * indent_of(lines[sample.dsids_line_idx]) if sample.dsids_line_idx is not None else "    "
        for dsid in sample.dsids_inline_values:
            if dsid in missing_dsids:
                tuples = decision.missing_tuples.get(dsid, [])
                reason = "; ".join(format_tuple(t) for t in tuples) if tuples else "metadata missing"
                disabled_lines.append(f"{indent}# - {dsid}  # disabled: missing metadata for {reason}")
        replacement = [f"{indent}dsids: []  # all dsids disabled; see report"] if not active else [f"{indent}dsids:"]
        if active:
            for dsid in active:
                replacement.append(f"{indent}  - {dsid}")
            replacement.extend(disabled_lines)
        else:
            replacement.extend(disabled_lines)
        start = sample.dsids_line_idx
        if start is None:
            return new_lines
        new_lines[start:start + 1] = replacement
        return new_lines

    if sample.dsids_style == "block":
        for line_idx, dsid, raw_item in sample.dsids_item_lines:
            if dsid not in missing_dsids:
                continue
            original = new_lines[line_idx]
            if original.lstrip().startswith("#"):
                continue
            indent = original[: len(original) - len(original.lstrip(" "))]
            tuples = decision.missing_tuples.get(dsid, [])
            reason = "; ".join(format_tuple(t) for t in tuples) if tuples else "metadata missing"
            content = original.lstrip()
            new_lines[line_idx] = f"{indent}# {content.rstrip()}  # disabled: missing metadata for {reason}"

        active_remaining = [dsid for dsid, line_idx, _ in sample.dsids if dsid not in missing_dsids]
        if not active_remaining:
            dsids_line_idx = sample.dsids_line_idx
            if dsids_line_idx is not None:
                original = new_lines[dsids_line_idx]
                indent = original[: len(original) - len(original.lstrip(" "))]
                new_lines[dsids_line_idx] = f"{indent}dsids: []  # all dsids disabled; see report"
        return new_lines

    return new_lines


def create_backup(config_path: Path) -> Path:
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup_path = config_path.with_name(f"{config_path.name}.bak_{timestamp}")
    shutil.copy2(config_path, backup_path)
    return backup_path


def build_report(
    *,
    config_path: Path,
    filelist: MetadataSummary,
    sumweights: MetadataSummary,
    strict_intersection: set[tuple[int, str, str]],
    available_dsids: set[int],
    by_campaign_sim: dict[tuple[str, str], set[int]],
    metadata_campaigns: set[str],
    metadata_sims: set[str],
    fallback_used: bool,
    sample_blocks: list[SampleBlock],
    decisions: list[SampleDecision],
) -> str:
    requested_by_sample: list[str] = []
    all_requested_dsids: set[int] = set()
    kept_dsids: set[int] = set()
    commented_dsids: set[int] = set()
    missing_tuples_flat: list[tuple[int, str, str, str]] = []
    ambiguous_blocks: list[str] = []
    empty_active_blocks: list[str] = []
    suspicious_campaigns: set[str] = set()

    for sample, decision in zip(sample_blocks, decisions):
        all_requested_dsids.update(dsid for dsid, _, _ in sample.dsids)
        kept_dsids.update(decision.keep_dsids)
        commented_dsids.update(decision.disable_dsids)
        if decision.ambiguous:
            ambiguous_blocks.append(f"{sample.name}: {decision.ambiguity_reason}")
        if not decision.disable_dsids and sample.dsids:
            pass
        if decision.disable_dsids and not decision.keep_dsids:
            empty_active_blocks.append(sample.name)
        for dsid, tuples in decision.missing_tuples.items():
            for t in tuples:
                missing_tuples_flat.append((dsid, t[1], t[2], sample.name))
                if t[1] not in metadata_campaigns:
                    suspicious_campaigns.add(t[1])
        requested_by_sample.append(
            f"- {sample.name} | campaigns={sample.campaigns or ['<missing>']} | sim={sample.simulation_type or '<missing>'} | dsids={[dsid for dsid, _, _ in sample.dsids]}"
        )

    lines: list[str] = []
    lines.append(f"Config: {config_path}")
    lines.append("Metadata files used:")
    lines.append(f"  - filelist: {filelist.path}")
    lines.append(f"  - sum_of_weights: {sumweights.path}")
    lines.append("")
    lines.append("Metadata summary:")
    lines.append(
        f"  - filelist strict tuples: {len(filelist.strict_tuples)} unique; loose dsids: {len(filelist.loose_dsids)}; incomplete lines: {len(filelist.incomplete_lines)}"
    )
    lines.append(
        f"  - sum_of_weights strict tuples: {len(sumweights.strict_tuples)} unique; loose dsids: {len(sumweights.loose_dsids)}; incomplete lines: {len(sumweights.incomplete_lines)}"
    )
    lines.append(
        f"  - strict intersection tuples: {len(strict_intersection)} unique; fallback used: {'yes' if fallback_used else 'no'}"
    )
    lines.append(f"  - available campaigns in intersection: {sorted(metadata_campaigns) if metadata_campaigns else '[]'}")
    lines.append(f"  - available simulation types in intersection: {sorted(metadata_sims) if metadata_sims else '[]'}")
    lines.append("")
    lines.append(f"Total sample blocks scanned: {len(sample_blocks)}")
    lines.append(f"Non-data sample blocks scanned: {sum(1 for s in sample_blocks if not s.is_data)}")
    lines.append("")
    lines.append("All DSIDs requested by the config:")
    for item in requested_by_sample:
        lines.append(f"  {item}")
    lines.append(f"  Unique DSIDs requested: {sorted(all_requested_dsids)}")
    lines.append("")
    lines.append("Available DSIDs by campaign / simulation type:")
    if by_campaign_sim:
        for (campaign, sim), dsids in sorted(by_campaign_sim.items()):
            lines.append(f"  - {campaign}/{sim}: {sorted(dsids)}")
    else:
        lines.append("  - none")
    lines.append("")
    lines.append(f"DSIDs kept: {sorted(kept_dsids)}")
    lines.append(f"DSIDs commented out: {sorted(commented_dsids)}")
    lines.append("")
    lines.append("Exact missing tuples:")
    if missing_tuples_flat:
        for dsid, campaign, sim, sample_name in sorted(missing_tuples_flat):
            lines.append(f"  - {dsid} {campaign} {sim}  (sample: {sample_name})")
    else:
        lines.append("  - none")
    lines.append("")
    lines.append("Sample blocks left with no active DSIDs:")
    if empty_active_blocks:
        for name in empty_active_blocks:
            lines.append(f"  - {name}")
    else:
        lines.append("  - none")
    lines.append("")
    lines.append("Suspicious campaign mismatch:")
    if suspicious_campaigns:
        lines.append(f"  - config requests campaigns not present in metadata intersection: {sorted(suspicious_campaigns)}")
    else:
        lines.append("  - none")
    lines.append("")
    lines.append("Ambiguous sample blocks left unchanged:")
    if ambiguous_blocks:
        for item in ambiguous_blocks:
            lines.append(f"  - {item}")
    else:
        lines.append("  - none")
    lines.append("")
    if filelist.incomplete_lines:
        lines.append("Incomplete metadata lines in filelist.txt:")
        for item in filelist.incomplete_lines[:40]:
            lines.append(f"  - {item}")
        if len(filelist.incomplete_lines) > 40:
            lines.append(f"  - ... ({len(filelist.incomplete_lines) - 40} more)")
        lines.append("")
    if sumweights.incomplete_lines:
        lines.append("Incomplete metadata lines in sum_of_weights.txt:")
        for item in sumweights.incomplete_lines[:40]:
            lines.append(f"  - {item}")
        if len(sumweights.incomplete_lines) > 40:
            lines.append(f"  - ... ({len(sumweights.incomplete_lines) - 40} more)")

    return "\n".join(lines) + "\n"


def apply_changes(
    config_lines: list[str],
    sample_blocks: list[SampleBlock],
    decisions: list[SampleDecision],
) -> list[str]:
    lines = config_lines[:]
    offset = 0
    for sample, decision in zip(sample_blocks, decisions):
        if sample.is_data or not decision.disable_dsids:
            continue
        adjusted_sample = copy.copy(sample)
        adjusted_sample.start_idx += offset
        adjusted_sample.end_idx += offset
        if adjusted_sample.dsids_line_idx is not None:
            adjusted_sample.dsids_line_idx += offset
        adjusted_sample.dsids_item_lines = [
            (line_idx + offset, dsid, raw) for line_idx, dsid, raw in adjusted_sample.dsids_item_lines
        ]

        before_len = len(lines)
        lines = comment_missing_dsids_in_block(
            lines,
            adjusted_sample,
            decision,
            is_last_active_before_disable=not decision.keep_dsids,
        )
        offset += len(lines) - before_len
    return lines


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path, help="Path to the FastFrames YAML config")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--dry-run", action="store_true", help="Only write the report; do not modify the YAML")
    mode.add_argument("--apply", action="store_true", help="Create a backup, modify the YAML, and write the report")
    args = parser.parse_args(argv)

    config_path: Path = args.config
    if not config_path.exists():
        print(f"Config not found: {config_path}", file=sys.stderr)
        return 2

    config_lines = config_path.read_text().splitlines()
    sample_blocks = parse_sample_blocks(config_lines)

    general_filelist = None
    general_sumweights = None
    for line in config_lines:
        if "input_filelist_path:" in line:
            general_filelist = Path(line.split(":", 1)[1].strip().strip("'\""))
        if "input_sumweights_path:" in line:
            general_sumweights = Path(line.split(":", 1)[1].strip().strip("'\""))
    if general_filelist is None or general_sumweights is None:
        print("Could not find both metadata paths in config general block", file=sys.stderr)
        return 2

    filelist_summary = parse_metadata_file(general_filelist)
    sumweights_summary = parse_metadata_file(general_sumweights)
    strict_intersection, available_dsids, by_campaign_sim, metadata_campaigns, metadata_sims, fallback_used = build_metadata_intersection(
        filelist_summary, sumweights_summary
    )

    decisions: list[SampleDecision] = []
    for sample in sample_blocks:
        decisions.append(
            decide_for_sample(
                sample,
                strict_intersection,
                available_dsids,
                metadata_campaigns,
                metadata_sims,
                fallback_used,
            )
        )

    report = build_report(
        config_path=config_path,
        filelist=filelist_summary,
        sumweights=sumweights_summary,
        strict_intersection=strict_intersection,
        available_dsids=available_dsids,
        by_campaign_sim=by_campaign_sim,
        metadata_campaigns=metadata_campaigns,
        metadata_sims=metadata_sims,
        fallback_used=fallback_used,
        sample_blocks=sample_blocks,
        decisions=decisions,
    )
    report_path = config_path.with_name(f"{config_path.stem}.metadata_scan_report.txt")
    report_path.write_text(report)

    if args.apply:
        modified_needed = any(dec.disable_dsids for sample, dec in zip(sample_blocks, decisions) if not sample.is_data)
        if modified_needed:
            create_backup(config_path)
            new_lines = apply_changes(config_lines, sample_blocks, decisions)
            config_path.write_text("\n".join(new_lines) + "\n")
        else:
            # Still keep the config untouched, but the report has been written.
            pass

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
