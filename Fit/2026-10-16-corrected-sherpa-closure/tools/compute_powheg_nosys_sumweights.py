#!/usr/bin/env python3
"""Compute the exact NOSYS denominator used by nominal-only Powheg production."""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime
import json
import math
import os
from pathlib import Path
import re
import struct
from urllib.parse import urlsplit


CAMPAIGN = Path(__file__).resolve().parents[1]
INPUT_DIR = CAMPAIGN / "inputs" / "powheg_2loszl"
RESULTS_DIR = CAMPAIGN / "results"
EXPECTED_FILE_COUNT = 6090
MAX_WORKERS = 8
MAX_ATTEMPTS = 3
OFFICIAL_SUBSET = INPUT_DIR / "official_schema_subset.sumweights.txt"
OFFICIAL_FILELIST = INPUT_DIR / "official_schema_subset.filelist.txt"
PREFERRED_HOSTS = (
    "ftp1.ndgf.org:1094",
    "xrootd.esc.qmul.ac.uk:1094",
    "fax.mwt2.org:1094",
    "xrootd.lcg.triumf.ca:1094",
    "eosatlas.cern.ch:1094",
    "xrootd.echo.stfc.ac.uk:1094",
    "griddc03.ft.uam.es:1094",
    "atlas.dcache.nikhef.nl:1094",
    "meitner.tier2.hep.manchester.ac.uk:1094",
    "atlasdcache-kit.gridka.de:1094",
    "xrootd.aglt2.org:1094",
)


def _host(pfn: str) -> str:
    return urlsplit(pfn).netloc


def _ordered_routes(row: dict[str, str]) -> list[str]:
    routes = list(dict.fromkeys(p for p in row["all_direct_pfns"].split(";") if p))
    routes.sort(
        key=lambda pfn: (
            10_000
            if "dcgftp.usatlas.bnl.gov" in _host(pfn)
            else PREFERRED_HOSTS.index(_host(pfn))
            if _host(pfn) in PREFERRED_HOSTS
            else len(PREFERRED_HOSTS)
        )
    )
    selected = row["selected_pfn"]
    if selected in routes:
        routes.remove(selected)
    return [selected, *routes]


def _variation_name(histogram_name: str) -> str:
    if not histogram_name.startswith("CutBookkeeper_"):
        return ""
    elements = histogram_name.split("_")
    if len(elements) < 4 or not re.fullmatch(r"[+-]?\d+", elements[1]) or not re.fullmatch(r"[+-]?\d+", elements[2]):
        return ""
    return "_".join(elements[3:])


def _read_nosys(
    row: dict[str, str], expected_variations: list[str] | None, row_index: int
) -> dict[str, object]:
    import ROOT

    group = (row["dsid"], row["campaign"], "fullsim")
    expected = set(expected_variations) if expected_variations is not None else None
    attempts = []
    for pfn in _ordered_routes(row)[:MAX_ATTEMPTS]:
        root_file = None
        try:
            root_file = ROOT.TFile.Open(pfn, "READ")
            if not root_file or root_file.IsZombie():
                raise RuntimeError("ROOT file did not open")

            seen_names = set()
            variations = set()
            nosys_names = []
            for key in root_file.GetListOfKeys():
                if key.GetClassName() != "TH1F":
                    continue
                name = str(key.GetName())
                variation = _variation_name(name)
                if not variation or name in seen_names:
                    continue
                seen_names.add(name)
                variations.add(variation)
                if variation == "NOSYS":
                    nosys_names.append(name)

            if len(seen_names) != len(variations):
                raise RuntimeError("multiple CutBookkeeper histogram names map to one variation")

            if expected is not None and variations != expected:
                missing = sorted(expected - variations)
                unexpected = sorted(variations - expected)
                raise RuntimeError(
                    f"CutBookkeeper variation names differ; missing={missing[:5]}, "
                    f"unexpected={unexpected[:5]}"
                )
            if len(nosys_names) != 1:
                raise RuntimeError(
                    f"expected one exact NOSYS CutBookkeeper TH1F, found {len(nosys_names)}"
                )

            hist = root_file.Get(nosys_names[0])
            if not hist or hist.ClassName() != "TH1F" or hist.GetDimension() != 1:
                raise RuntimeError(f"invalid NOSYS histogram {nosys_names[0]}")
            if hist.GetNbinsX() < 2:
                raise RuntimeError(f"NOSYS histogram has no bin 2: {nosys_names[0]}")
            # SumWeightsGetter stores each TH1F bin value in a C++ float before
            # adding it to its double-precision variation total.
            value = struct.unpack("f", struct.pack("f", float(hist.GetBinContent(2))))[0]
            if not math.isfinite(value):
                raise RuntimeError(f"non-finite NOSYS bin content in {nosys_names[0]}")
            if root_file.IsZombie():
                raise RuntimeError("ROOT file became a zombie during the read")
            result = {
                "dsid": group[0],
                "campaign": group[1],
                "data_type": group[2],
                "file_name": row["file_name"],
                "row_index": row_index,
                "pfn": pfn,
                "host": _host(pfn),
                "nosys": float(value),
                "variation_count": len(variations),
                "attempts": len(attempts) + 1,
                "attempt_errors": attempts,
            }
            if expected is None:
                result["variation_names"] = sorted(variations)
            return result
        except Exception as error:
            attempts.append({"pfn": pfn, "error": str(error)})
        finally:
            if root_file:
                root_file.Close()
    raise RuntimeError(
        f"{row['did']} {row['file_name']}: NOSYS read failed through "
        f"{len(attempts)} replica routes: {attempts}"
    )


def _read_official_reference() -> dict[tuple[str, str, str], dict[str, float]]:
    if not OFFICIAL_SUBSET.is_file():
        raise FileNotFoundError(f"official six-file reference is missing: {OFFICIAL_SUBSET}")
    expected: dict[tuple[str, str, str], dict[str, float]] = defaultdict(dict)
    for line_number, line in enumerate(OFFICIAL_SUBSET.read_text().splitlines(), 1):
        fields = line.split()
        if len(fields) != 5:
            raise RuntimeError(f"{OFFICIAL_SUBSET}:{line_number}: malformed sumweights row")
        dsid, campaign, data_type, variation, raw_value = fields
        key = (dsid, campaign, data_type)
        if variation in expected[key]:
            raise RuntimeError(f"duplicate official variation {variation} for {key}")
        value = float(raw_value)
        if not math.isfinite(value):
            raise RuntimeError(f"non-finite official reference for {key} {variation}")
        expected[key][variation] = value
    if len(expected) != 6 or any("NOSYS" not in values for values in expected.values()):
        raise RuntimeError(f"expected six official groups with NOSYS, found {len(expected)}")
    return dict(expected)


def _check_official_filelist(rows: list[dict[str, str]]) -> None:
    if not OFFICIAL_FILELIST.is_file():
        raise FileNotFoundError(f"official six-file input list is missing: {OFFICIAL_FILELIST}")
    first_by_group = {}
    for row in rows:
        first_by_group.setdefault((row["dsid"], row["campaign"], "fullsim"), row)
    seen = set()
    for line_number, line in enumerate(OFFICIAL_FILELIST.read_text().splitlines(), 1):
        fields = line.split()
        if len(fields) != 4:
            raise RuntimeError(f"{OFFICIAL_FILELIST}:{line_number}: malformed filelist row")
        group = tuple(fields[:3])
        if group in seen or group not in first_by_group:
            raise RuntimeError(f"{OFFICIAL_FILELIST}:{line_number}: duplicate or unknown sample {group}")
        seen.add(group)
        official_basename = fields[3].rsplit("/", 1)[-1]
        if official_basename != first_by_group[group]["file_name"]:
            raise RuntimeError(
                f"official reference file differs for {group}: {official_basename} != "
                f"{first_by_group[group]['file_name']}"
            )
    if seen != set(first_by_group):
        raise RuntimeError(f"official reference filelist groups differ: {seen ^ set(first_by_group)}")


def _publish_routes(rows: list[dict[str, str]], file_results: list[dict[str, object]]) -> None:
    successful_routes = {
        (str(result["dsid"]), str(result["campaign"]), str(result["file_name"])):
            str(result["pfn"])
        for result in file_results
    }
    for row in rows:
        pfn = successful_routes[(row["dsid"], row["campaign"], row["file_name"])]
        row["selected_pfn"] = pfn
        row["selected_host"] = _host(pfn)

    files_tmp = INPUT_DIR / "files.csv.tmp"
    with files_tmp.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    filelist_tmp = INPUT_DIR / "filelist.txt.tmp"
    filelist_tmp.write_text(
        "\n".join(
            f"{row['dsid']} {row['campaign']} fullsim {row['selected_pfn']}"
            for row in rows
        )
        + "\n"
    )
    pfns_tmp = INPUT_DIR / "pfns.txt.tmp"
    pfns_tmp.write_text("\n".join(row["selected_pfn"] for row in rows) + "\n")
    os.replace(files_tmp, INPUT_DIR / "files.csv")
    os.replace(filelist_tmp, INPUT_DIR / "filelist.txt")
    os.replace(pfns_tmp, INPUT_DIR / "pfns.txt")


def main() -> None:
    rows = list(csv.DictReader((INPUT_DIR / "files.csv").open()))
    if len(rows) != EXPECTED_FILE_COUNT:
        raise RuntimeError(f"expected {EXPECTED_FILE_COUNT} catalog files, found {len(rows)}")
    if len({(row["dsid"], row["campaign"], row["file_name"]) for row in rows}) != len(rows):
        raise RuntimeError("duplicate DSID×campaign×file entries in catalog")

    _check_official_filelist(rows)
    official = _read_official_reference()
    by_group: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_group[(row["dsid"], row["campaign"], "fullsim")].append(row)
    if set(by_group) != set(official):
        raise RuntimeError(f"catalog groups and official reference groups differ: {set(by_group) ^ set(official)}")

    # First read the six reference files through the fast path, then require every
    # remaining file to expose the same complete CutBookkeeper variation-name set.
    row_index_by_key = {
        (row["dsid"], row["campaign"], row["file_name"]): index
        for index, row in enumerate(rows)
    }
    reference_rows = [
        (row_index_by_key[(group_rows[0]["dsid"], group_rows[0]["campaign"], group_rows[0]["file_name"])], group_rows[0])
        for _, group_rows in sorted(by_group.items())
    ]
    reference_results = []
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as pool:
        futures = {
            pool.submit(_read_nosys, row, None, index): row for index, row in reference_rows
        }
        for future in as_completed(futures):
            reference_results.append(future.result())

    expected_variations = {
        (str(result["dsid"]), str(result["campaign"]), str(result["data_type"])):
            list(result["variation_names"])
        for result in reference_results
    }
    reference_by_group = {
        (str(result["dsid"]), str(result["campaign"]), str(result["data_type"])):
            result
        for result in reference_results
    }
    for group, values in official.items():
        if set(values) != set(expected_variations[group]):
            raise RuntimeError(
                f"official and direct CutBookkeeper variation names differ for {group}: "
                f"official={len(values)}, direct={len(expected_variations[group])}"
            )
        direct = float(reference_by_group[group]["nosys"])
        if direct != values["NOSYS"]:
            raise RuntimeError(
                f"direct NOSYS reference differs from official SumWeightsGetter for "
                f"{group}: direct={direct}, official={values['NOSYS']}"
            )
    print(
        "PASS: direct NOSYS extraction matches the official SumWeightsGetter for "
        "all six representative files and the full variation-name sets",
        flush=True,
    )

    reference_indices = {int(result["row_index"]) for result in reference_results}
    remaining = [(index, row) for index, row in enumerate(rows) if index not in reference_indices]
    file_results = list(reference_results)
    failures = []
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as pool:
        futures = {
            pool.submit(
                _read_nosys,
                row,
                expected_variations[(row["dsid"], row["campaign"], "fullsim")],
                index,
            ): (index, row)
            for index, row in remaining
        }
        completed = 0
        for future in as_completed(futures):
            completed += 1
            try:
                result = future.result()
                file_results.append(result)
                if int(result["attempts"]) > 1:
                    print(
                        f"replica retry: {result['dsid']} {result['campaign']} "
                        f"{result['file_name']} via {result['host']}",
                        flush=True,
                    )
            except Exception as error:
                index, row = futures[future]
                failures.append(
                    {
                        "row_index": index,
                        "did": row["did"],
                        "file_name": row["file_name"],
                        "error": str(error),
                    }
                )
                print(f"failed: {row['did']} {row['file_name']}: {error}", flush=True)
            if completed % 100 == 0 or completed == len(remaining):
                print(f"NOSYS file reads {completed}/{len(remaining)}", flush=True)
    if failures:
        failure_path = RESULTS_DIR / "POWHEG_NOSYS_READ_FAILURES.json"
        failure_path.write_text(json.dumps(failures, indent=2) + "\n")
        raise RuntimeError(f"{len(failures)} of {len(rows)} catalog files failed; details in {failure_path}")
    if len(file_results) != EXPECTED_FILE_COUNT:
        raise RuntimeError(f"read {len(file_results)} files, expected {EXPECTED_FILE_COUNT}")

    file_results.sort(key=lambda result: int(result["row_index"]))
    totals: dict[tuple[str, str, str], float] = defaultdict(float)
    for result in file_results:
        group = (str(result["dsid"]), str(result["campaign"]), str(result["data_type"]))
        totals[group] += float(result["nosys"])
    for group, value in totals.items():
        if value <= 0:
            totals[group] = -1.0
        if not math.isfinite(totals[group]) or totals[group] <= 0:
            raise RuntimeError(f"invalid full-catalog NOSYS normalization for {group}: {totals[group]}")
    if set(totals) != set(by_group):
        raise RuntimeError("full-catalog normalization groups do not match input catalog")

    sumweights_path = INPUT_DIR / "sum_of_weights.txt"
    temporary = INPUT_DIR / f"sum_of_weights.txt.tmp.{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    with temporary.open("w") as handle:
        for group, value in sorted(totals.items()):
            handle.write(f"{group[0]:7s} {group[1]:7s} {group[2]:7s} NOSYS {value}\n")
    os.replace(temporary, sumweights_path)
    _publish_routes(rows, file_results)

    per_file_path = RESULTS_DIR / "POWHEG_NOSYS_PER_FILE.csv"
    with per_file_path.open("w", newline="") as handle:
        columns = (
            "dsid", "campaign", "data_type", "file_name", "pfn", "host",
            "nosys", "variation_count", "attempts",
        )
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for result in file_results:
            writer.writerow({column: result[column] for column in columns})

    audit_groups = []
    for group, group_rows in sorted(by_group.items()):
        group_results = [
            result
            for result in file_results
            if (result["dsid"], result["campaign"], result["data_type"]) == group
        ]
        audit_groups.append(
            {
                "dsid": group[0],
                "campaign": group[1],
                "data_type": group[2],
                "files": len(group_rows),
                "catalog_events": sum(int(row["catalog_event_count"]) for row in group_rows),
                "cutbookkeeper_variations": len(expected_variations[group]),
                "NOSYS": totals[group],
                "replica_retries": sum(int(result["attempts"]) > 1 for result in group_results),
            }
        )
    audit = {
        "method": "FastFrames SumWeightsGetter CutBookkeeper_*.NOSYS bin-2 semantics; only the consumed NOSYS histogram object is read",
        "official_reference": str(OFFICIAL_SUBSET),
        "input_file_count": len(rows),
        "catalog_event_count": sum(int(row["catalog_event_count"]) for row in rows),
        "workers": MAX_WORKERS,
        "max_replica_attempts": MAX_ATTEMPTS,
        "groups": audit_groups,
        "sumweights_file": str(sumweights_path),
        "per_file_audit": str(per_file_path),
        "successful_hosts": dict(Counter(str(result["host"]) for result in file_results)),
    }
    audit_path = RESULTS_DIR / "POWHEG_SUMWEIGHTS_AUDIT.json"
    audit_path.write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
