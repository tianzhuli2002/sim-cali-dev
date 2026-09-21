#!/usr/bin/env python3
"""Write focused diagnostics for an already-completed combined fit.

This module deliberately consumes the maintained ``sf_compare`` and
``normfactor_truth`` tables.  It does not calculate truth SFs or truth NFs;
those definitions remain owned by the Fit plotting/truth-reference tools.
The only calculation performed here is the covariance projection needed to
make the combined fit's physical SF--NF correlations and weak directions
readable without printing the full nuisance matrix.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import numpy as np
import yaml


SF_RE = re.compile(r"^SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$")
NF_RE = re.compile(r"^Norm_(bLep|Zll)_([bcl])_(\d+)_(\d+)$")
W_RE = re.compile(
    r"^(?P<family>Norm_W_recoPair|Norm_W_lb|Norm_W_bl|Ratio_W_1c)"
    r"(?:"
    r"_c(?P<c_low>\d+)_(?P<c_high>\d+)"
    r"|_lead(?P<lead_low>\d+)_(?P<lead_high>\d+)_sub(?P<sub_low>\d+)_(?P<sub_high>\d+)"
    r"|_(?P<lead_low2>\d+)_(?P<lead_high2>\d+)_(?P<sub_low2>\d+)_(?P<sub_high2>\d+)"
    r")$"
)


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError(f"No rows to write to {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields: list[str] = []
    for row in rows:
        for field in row:
            if field not in fields:
                fields.append(field)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _float(row: dict[str, str], key: str) -> float:
    value = float(row[key])
    if not math.isfinite(value):
        raise ValueError(f"non-finite {key} in {row}")
    return value


def _load_correlation(path: Path) -> tuple[list[str], np.ndarray]:
    payload = yaml.safe_load(path.read_text())
    if isinstance(payload, list):
        merged: dict = {}
        for item in payload:
            if isinstance(item, dict):
                merged.update(item)
        payload = merged
    names = [str(value) for value in payload["parameters"]]
    matrix = np.asarray(payload["correlation_rows"], dtype=float)
    if matrix.shape != (len(names), len(names)):
        raise ValueError(f"invalid correlation shape in {path}: {matrix.shape}")
    if not np.all(np.isfinite(matrix)) or not np.allclose(matrix, matrix.T, atol=1e-8):
        raise ValueError(f"invalid correlation matrix in {path}")
    if not np.allclose(np.diag(matrix), 1.0, atol=1e-6):
        raise ValueError(f"correlation diagonal is not unity in {path}")
    return names, matrix


def _fit_parameters(fit_text: Path) -> dict[str, tuple[float, float]]:
    result: dict[str, tuple[float, float]] = {}
    for line in fit_text.read_text(errors="replace").splitlines():
        fields = line.split()
        if len(fields) < 3 or fields[0] in {"NLL", "NUISANCE_PARAMETERS"}:
            continue
        try:
            value = float(fields[1])
            error = abs(float(fields[2].lstrip("+")))
        except ValueError:
            continue
        if math.isfinite(value) and math.isfinite(error):
            result[fields[0].rstrip(":")] = (value, error)
    return result


def _sf_rows(path: Path) -> list[dict[str, object]]:
    rows = []
    for source in _read_csv(path):
        point_status = source.get("point_status", "")
        if "derived" in point_status:
            closure = "derived"
        elif (
            _float(source, "sf_error") <= 0.0
            or source.get("closure_eligible", "").strip().lower() == "false"
        ):
            closure = "fixed"
        else:
            closure = "fitted"
        rows.append(
            {
                "candidate": source.get("fit_label", ""),
                "topology": source.get("topology", "combined"),
                "flavour": source["flavour"],
                "WP": source["wp"],
                "pT_low": source["pt_low"],
                "pT_high": source["pt_high"],
                "SF_fit": source["sf"],
                "SF_fit_error": source["sf_error"],
                "SF_truth": source["reference_sf"],
                "SF_truth_error": source["reference_error"],
                "delta": source.get("delta", ""),
                "pull_fit_only": source.get("pull_fit_uncertainty", ""),
                "pull_reference_aware": source.get("pull_total_uncertainty", source.get("pull", "")),
                "closure_class": closure,
                "point_status": point_status,
                "within_1sigma": source.get("within_fit_1sigma", ""),
                "within_2sigma": source.get("within_fit_2sigma", ""),
            }
        )
    return rows


def _sf_summary(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    grouped: dict[tuple[str, str], list[dict[str, object]]] = {}
    for row in rows:
        if row["closure_class"] != "fitted":
            continue
        grouped.setdefault((str(row["flavour"]), str(row["WP"])), []).append(row)
    output = []
    for (flavour, wp), group in sorted(grouped.items()):
        pulls = [float(row["pull_fit_only"]) for row in group if str(row["pull_fit_only"]) not in {"", "nan"}]
        output.append(
            {
                "candidate": group[0]["candidate"],
                "topology": group[0]["topology"],
                "flavour": flavour,
                "WP": wp,
                "n_fitted": len(group),
                "within_1sigma": sum(abs(pull) <= 1.0 for pull in pulls),
                "within_2sigma": sum(abs(pull) <= 2.0 for pull in pulls),
                "rms_pull_fit_only": float(np.sqrt(np.mean(np.square(pulls)))) if pulls else math.nan,
                "worst_abs_pull_fit_only": max((abs(pull) for pull in pulls), default=math.nan),
            }
        )
    return output


def _parameter_kind(name: str) -> tuple[str, str] | None:
    match = NF_RE.match(name)
    if match:
        return match.group(1), match.group(2)
    match = W_RE.match(name)
    if match:
        family = match.group("family")
        if family == "Norm_W_recoPair":
            return "W", "pair"
        if family == "Ratio_W_1c":
            return "W", "one_charm"
        return "W", family.rsplit("_", 1)[-1]
    return None


def _parameter_group(name: str) -> tuple[int, int] | None:
    match = NF_RE.match(name)
    if match:
        return int(match.group(3)), int(match.group(4))
    match = W_RE.match(name)
    if not match:
        return None
    if match.group("c_low") is not None:
        return int(match.group("c_low")), int(match.group("c_high"))
    if match.group("lead_low") is not None:
        return int(match.group("lead_low")), int(match.group("lead_high"))
    return int(match.group("lead_low2")), int(match.group("lead_high2"))


def _selected_nfs(names: list[str]) -> dict[str, list[str]]:
    selected = {"bLep": [], "W": [], "Zll": []}
    for name in names:
        kind = _parameter_kind(name)
        if kind is None:
            continue
        selected[kind[0]].append(name)
    return selected


def _covariance(names: list[str], matrix: np.ndarray, errors: dict[str, float]) -> np.ndarray:
    return matrix * np.outer(np.asarray([errors[name] for name in names]), np.asarray([errors[name] for name in names]))


def _focused_correlations(
    parameters: dict[str, tuple[float, float]],
    corr_names: list[str],
    corr: np.ndarray,
) -> list[dict[str, object]]:
    index = {name: idx for idx, name in enumerate(corr_names)}
    selected = _selected_nfs(corr_names)
    sf_names = [name for name in corr_names if SF_RE.match(name)]
    rows = []
    for sf_name in sf_names:
        sf_match = SF_RE.match(sf_name)
        assert sf_match is not None
        sf_flavour, wp, low, high = sf_match.groups()
        for category, nf_names in selected.items():
            for nf_name in nf_names:
                if nf_name not in parameters or sf_name not in parameters:
                    continue
                nf_kind = _parameter_kind(nf_name)
                if nf_kind is None:
                    continue
                value = corr[index[sf_name], index[nf_name]]
                rows.append(
                    {
                        "sf_parameter": sf_name,
                        "sf_flavour": sf_flavour,
                        "sf_WP": wp,
                        "sf_pT_low": low,
                        "sf_pT_high": high,
                        "nf_topology": category,
                        "nf_parameter": nf_name,
                        "nf_physical_kind": nf_kind[1],
                        "correlation": float(value),
                        "abs_correlation": float(abs(value)),
                    }
                )
    return rows


def _weak_directions(
    parameters: dict[str, tuple[float, float]],
    corr_names: list[str],
    corr: np.ndarray,
) -> list[dict[str, object]]:
    index = {name: idx for idx, name in enumerate(corr_names)}
    selected = _selected_nfs(corr_names)
    sf_names = [name for name in corr_names if SF_RE.match(name)]
    rows = []
    for block, nf_names in selected.items():
        names = sf_names + [name for name in nf_names if name in parameters]
        names = [name for name in names if name in parameters]
        names = list(dict.fromkeys(names))
        if len(names) < 2:
            continue
        sub_indices = [index[name] for name in names]
        sub_corr = corr[np.ix_(sub_indices, sub_indices)]
        errors = {name: parameters[name][1] for name in names}
        covariance = _covariance(names, sub_corr, errors)
        eigenvalues, eigenvectors = np.linalg.eigh(covariance)
        # Largest covariance eigenvalue is the least-constrained local mode.
        direction = eigenvectors[:, -1]
        order = np.argsort(np.abs(direction))[::-1]
        for rank, position in enumerate(order[:20], start=1):
            rows.append(
                {
                    "block": block,
                    "eigenvalue": float(eigenvalues[-1]),
                    "parameter_rank": rank,
                    "parameter": names[position],
                    "component": float(direction[position]),
                    "component_abs": float(abs(direction[position])),
                    "block_dimension": len(names),
                }
            )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sf-points", type=Path, required=True)
    parser.add_argument("--nf-points", type=Path, required=True)
    parser.add_argument("--fit-text", type=Path, required=True)
    parser.add_argument("--correlation", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    sf_rows = _sf_rows(args.sf_points)
    _write_csv(args.output / "combined_c0_sf_points.csv", sf_rows)
    _write_csv(args.output / "combined_c0_sf_summary.csv", _sf_summary(sf_rows))

    # Preserve the maintained sum-first NF table verbatim in a focused output
    # directory; this is an audit copy, not a second truth implementation.
    nf_rows = _read_csv(args.nf_points)
    _write_csv(args.output / "combined_c0_nf_points.csv", nf_rows)

    parameters = _fit_parameters(args.fit_text)
    corr_names, corr = _load_correlation(args.correlation)
    missing = [name for name in corr_names if name.startswith(("SF", "Norm_", "Ratio_")) and name not in parameters]
    # Fixed parameters are intentionally absent from the fit text.  They are
    # not used in covariance products, but their absence is recorded.
    (args.output / "combined_c0_fixed_or_missing.txt").write_text("\n".join(missing) + ("\n" if missing else ""))
    correlations = _focused_correlations(parameters, corr_names, corr)
    _write_csv(args.output / "combined_c0_physical_correlations.csv", correlations)
    _write_csv(args.output / "combined_c0_weak_directions.csv", _weak_directions(parameters, corr_names, corr))
    print(f"wrote {len(sf_rows)} SF rows, {len(nf_rows)} NF rows, {len(correlations)} focused correlations")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
