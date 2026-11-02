#!/usr/bin/env python3
"""Describe low-rank structure in existing ordered W composition transfers.

This is a source-only diagnostic. It does not propose or write Fit settings.
Only exact source cells marked HEALTHY by the existing transfer extraction are
used. The diagonal weighted fits and held-out pT-cell residuals are descriptive:
measurements share source parents and their covariance is not available here.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[4]
INPUT = ROOT / "Postprocess/diagnostics/wprobe_fullstat_1_10/generator_transfer/r1c_by_pt_pcbt.csv"
OUTPUT = Path(__file__).resolve().parent
ORIENTATIONS = {
    "Sherpa_to_PP": ("T_S_PP_R_", "sigma_T_S_PP_R_"),
    "PP_to_PH": ("T_PP_PH_R_", "sigma_T_PP_PH_R_"),
}
MODE_FEATURES = {
    "pair_only": ("pair",),
    "charm_pt": ("pair", "charm_pt"),
    "charm_and_partner_pt": ("pair", "charm_pt", "partner_pt"),
    "pt_and_ordered_pcbt": ("pair", "charm_pt", "partner_pt", "charm_pcbt", "partner_pcbt"),
}


def read_records() -> list[dict[str, object]]:
    records: list[dict[str, object]] = []
    with INPUT.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["scope"] != "pt_pcbt" or row["child"] != "all":
                continue
            pt1, pt2 = row["pt_cell"].split("x")
            pcbt1, pcbt2 = row["pcbt_cell"].split("x")
            for orientation, (transfer_prefix, error_prefix) in ORIENTATIONS.items():
                for pair in ("lc", "cl"):
                    transfer_key = transfer_prefix + pair
                    error_key = error_prefix + pair
                    if row[transfer_key + "_status"] != "HEALTHY":
                        continue
                    transfer = float(row[transfer_key])
                    error = float(row[error_key])
                    if not (math.isfinite(transfer) and transfer > 0 and math.isfinite(error) and error > 0):
                        continue
                    is_lc = pair == "lc"  # W1 is light, W2 is charm.
                    records.append({
                        "orientation": orientation,
                        "pt_cell": row["pt_cell"],
                        "pcbt_cell": row["pcbt_cell"],
                        "pair": pair,
                        "charm_role": "W2" if is_lc else "W1",
                        "charm_pt": pt2 if is_lc else pt1,
                        "partner_pt": pt1 if is_lc else pt2,
                        "charm_pcbt": pcbt2 if is_lc else pcbt1,
                        "partner_pcbt": pcbt1 if is_lc else pcbt2,
                        "transfer": transfer,
                        "transfer_error": error,
                        "log_transfer": math.log(transfer),
                        "log_transfer_error": error / transfer,
                    })
    return records


def levels(records: list[dict[str, object]], feature: str) -> list[str]:
    return sorted({str(row[feature]) for row in records})


def design(records: list[dict[str, object]], features: tuple[str, ...], all_levels: dict[str, list[str]]) -> np.ndarray:
    columns = [np.ones(len(records), dtype=float)]
    for feature in features:
        categories = all_levels[feature]
        for category in categories[1:]:
            columns.append(np.asarray([float(str(row[feature]) == category) for row in records]))
    return np.column_stack(columns)


def fit_predict(train: list[dict[str, object]], test: list[dict[str, object]], features: tuple[str, ...], all_levels: dict[str, list[str]]) -> tuple[np.ndarray, int]:
    x_train = design(train, features, all_levels)
    y_train = np.asarray([float(row["log_transfer"]) for row in train])
    s_train = np.asarray([float(row["log_transfer_error"]) for row in train])
    weights = 1.0 / s_train
    beta, _, rank, _ = np.linalg.lstsq(x_train * weights[:, None], y_train * weights, rcond=None)
    prediction = design(test, features, all_levels) @ beta
    return prediction, int(rank)


def main() -> None:
    records = read_records()
    summaries: list[dict[str, object]] = []
    prediction_rows: list[dict[str, object]] = []
    for orientation in ORIENTATIONS:
        subset = [row for row in records if row["orientation"] == orientation]
        category_levels = {feature: levels(subset, feature) for feature in ("pair", "charm_pt", "partner_pt", "charm_pcbt", "partner_pcbt")}
        folds = sorted({str(row["pt_cell"]) for row in subset})
        for mode, features in MODE_FEATURES.items():
            full_prediction, full_rank = fit_predict(subset, subset, features, category_levels)
            full_pull = np.asarray([
                (float(row["log_transfer"]) - prediction) / float(row["log_transfer_error"])
                for row, prediction in zip(subset, full_prediction)
            ])
            cv_by_index: dict[int, float] = {}
            for fold in folds:
                train_indices = [i for i, row in enumerate(subset) if str(row["pt_cell"]) != fold]
                test_indices = [i for i, row in enumerate(subset) if str(row["pt_cell"]) == fold]
                if not train_indices or not test_indices:
                    continue
                train = [subset[i] for i in train_indices]
                test = [subset[i] for i in test_indices]
                prediction, _ = fit_predict(train, test, features, category_levels)
                for i, expected in zip(test_indices, prediction):
                    cv_by_index[i] = (float(subset[i]["log_transfer"]) - expected) / float(subset[i]["log_transfer_error"])
            cv_pull = np.asarray(list(cv_by_index.values()), dtype=float)
            summaries.append({
                "generator_orientation": orientation,
                "model": mode,
                "features": "+".join(features),
                "healthy_source_cells": len(subset),
                "factor_columns": full_rank,
                "pT_folds": len(folds),
                "full_fit_diagonal_chi2": float(np.dot(full_pull, full_pull)),
                "full_fit_max_abs_pull": float(np.max(np.abs(full_pull))),
                "heldout_pt_cell_rms_pull": float(np.sqrt(np.mean(cv_pull**2))) if len(cv_pull) else "",
                "heldout_pt_cell_max_abs_pull": float(np.max(np.abs(cv_pull))) if len(cv_pull) else "",
                "heldout_cells_abs_pull_gt3": int(np.sum(np.abs(cv_pull) > 3)) if len(cv_pull) else "",
                "interpretation": "diagonal-error descriptive score; source cells share parents and full covariance is unavailable",
            })
            for index, row in enumerate(subset):
                item = dict(row)
                item.update({
                    "model": mode,
                    "full_fit_log_prediction": float(full_prediction[index]),
                    "full_fit_residual_pull": float(full_pull[index]),
                    "heldout_pt_cell_residual_pull": cv_by_index.get(index, ""),
                })
                prediction_rows.append(item)

    for name, rows in (
        ("R1C_FACTORIZATION_SUMMARY.csv", summaries),
        ("R1C_FACTORIZATION_SOURCE.csv", prediction_rows),
    ):
        with (OUTPUT / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    print(f"wrote {len(summaries)} factor summaries and {len(prediction_rows)} held-out source predictions from {len(records)} healthy cells")


if __name__ == "__main__":
    main()
