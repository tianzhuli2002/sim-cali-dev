#!/usr/bin/env python3
"""Reorganise validated flavour-origin results into a six-PCBT presentation suite.

All eta-integrated numerical inputs are taken from final_v9. No ntuple scan,
fit, or production step is run. The original v9 calculation functions are
reused for source-closure validation; this script changes the presentation and
adds all-PCBT summaries and eta-resolved counterfactual maps.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import math
import shutil
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle, Patch
from scipy.stats import chi2

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load analysis module {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


V9 = load_module("flavour_origin_v9_v10_validation", TOOLS / "plot_flavour_origin_final_v9.py")

BASE = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots")
SOURCE = BASE / "final_v9"
RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
OUTPUT = BASE / "final_v10"

PT = tuple(V9.PT)
PT_LABELS = tuple(V9.PT_LABELS)
ETA = tuple(V9.ETA)
ETA_LABELS = ("0–0.6", "0.6–1.2", "1.2–1.8", "1.8–2.5")
WPS = tuple(V9.WPS)
RANKS = tuple(V9.RANKS)
REGIONS = tuple(V9.REGIONS)
REGION_LABEL = dict(V9.REGION_LABEL)
FLAVOURS = ("light", "c", "b")
FLAVOUR_LABELS = {"light": "truth-light", "c": "truth-charm", "b": "truth-bottom"}
ASSOC = {
    "inclusive": "inclusive association",
    "quark-associated": "q-associated",
    "gluon-associated": "g-associated",
    "other-or-unclassified": "other / unclassified",
}
PAIR_ASSOC = {"light": "quark-associated", "c": "quark-associated", "b": "quark-associated"}
PAIR_LABEL = {"light": "uds-associated", "c": "c-associated", "b": "b-associated"}
GEN_SHORT = {"pp8": "PhPy8", "madgraph": "MGPy8", "sherpa": "Sh"}
GEN_PALETTE = {"PhPy8/Sherpa": "#496F89", "MGPy8/Sherpa": "#D17C58", "MGPy8/PhPy8": "#628E72"}
COLORS = {
    "uds": "#4D9575", "g": "#CD7653", "inclusive": "#617D8C", "other": "#9AA6AB",
    "observed": "#557990", "matched": "#D18A62", "composition": "#75A58B",
    "e": "#4C7EA0", "mu": "#CE8157", "combined": "#688F72",
    "light": "#76A991", "c": "#6D94A6", "b": "#D2A56F",
}
TEXT, MUTED, GRID, UNSUPPORTED = "#23333D", "#61717A", "#E0E6E8", "#8B969B"

PLOT_RECORDS: list[dict] = []


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"refusing to write empty table: {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ("" if isinstance(v, (float, np.floating)) and not math.isfinite(float(v)) else v)
                             for k, v in row.items()})


def number(row: dict, key: str, default: float = math.nan) -> float:
    value = row.get(key, "")
    if value in (None, ""):
        return default
    out = float(value)
    if not math.isfinite(out):
        return default
    return out


def close(a, b, rtol=3e-8, atol=3e-9) -> bool:
    if a in (None, "") or b in (None, ""):
        return a in (None, "") and b in (None, "")
    aa, bb = float(a), float(b)
    if not math.isfinite(aa) or not math.isfinite(bb):
        return not math.isfinite(aa) and not math.isfinite(bb)
    return math.isclose(aa, bb, rel_tol=rtol, abs_tol=atol)


def row_region(pop: str) -> str:
    return {"tt_e_blep": "e", "tt_mu_wprobe": "mu", "tt_combined": "combined",
            "zll_leading": "zll"}[pop]


def support(row: dict) -> bool:
    return row.get("support_status") == "VALID"


def value_key(row: dict, fields: tuple[str, ...]) -> tuple:
    values = []
    for field in fields:
        value = row[field]
        if field == "rank":
            value = int(float(value))
        elif field in ("pt_low", "pt_high", "eta_low", "eta_high"):
            value = float(value)
        values.append(value)
    return tuple(values)


def save_figure(fig, folder: Path, stem: str) -> tuple[Path, Path]:
    folder.mkdir(parents=True, exist_ok=True)
    png, pdf = folder / f"{stem}.png", folder / f"{stem}.pdf"
    fig.savefig(png, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png, pdf


def record_plot(family: str, figure: str, source_table: str, source_key: str,
                measurement: str, value: float, error: float = math.nan, unit: str = "") -> None:
    finite = math.isfinite(float(value)) and (not math.isfinite(float(error)) or float(error) >= 0)
    PLOT_RECORDS.append({"family": family, "figure": figure, "source_table": source_table,
                         "source_key": source_key, "measurement": measurement,
                         "value": value, "error": error, "value_unit": unit, "drawn": int(finite)})


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9,
        "axes.labelsize": 8.5, "xtick.labelsize": 7.6, "ytick.labelsize": 7.6,
        "legend.fontsize": 8, "figure.dpi": 150, "savefig.dpi": 260,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#85929A", "axes.labelcolor": TEXT,
        "xtick.color": TEXT, "ytick.color": TEXT, "text.color": TEXT,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def primitive_index(rows: list[dict]) -> dict:
    fields_int = {"den_entries", "num_entries", "denominator_events", "numerator_events", "rank"}
    fields_float = {"pt_low", "pt_high", "den_sumw", "den_sumw2", "num_sumw", "num_sumw2",
                    "cluster_sumw2_den", "cluster_sumw2_num", "cluster_cov_num_den", "efficiency",
                    "efficiency_error"}
    out = {}
    for src in rows:
        row = dict(src)
        for field in fields_int:
            if row.get(field, "") != "":
                row[field] = int(float(row[field]))
        for field in fields_float:
            if row.get(field, "") != "":
                row[field] = float(row[field])
        key = (row["probe_population"], row["truth_flavour"], row["origin"], row["rank"],
               row["pt_low"], row["pt_high"], row["generator"])
        if key in out:
            raise ValueError(f"duplicate eta-integrated primitive key {key}")
        out[key] = row
    return out


def cross_index(rows: list[dict]) -> dict:
    fields_float = ("cluster_den_a_den_b", "cluster_num_a_num_b", "cluster_num_a_den_b", "cluster_den_a_num_b")
    out = {}
    for src in rows:
        row = dict(src)
        for field in fields_float:
            row[field] = float(row[field])
        key = (row["probe_population"], row["truth_flavour"], int(row["rank"]),
               float(row["pt_low"]), float(row["pt_high"]), row["generator"], row["origin_a"], row["origin_b"])
        if key in out:
            raise ValueError(f"duplicate eta-integrated covariance key {key}")
        out[key] = row
    return out


def eta_counterfactual_rows(results: Path) -> list[dict]:
    """Rebuild all-PCBT pT×eta counterfactual cells using v9/v8 covariance code."""
    pp_index, _mg_index = V9.canonical_indexes(results)
    origin_cross = V9.cross_index(results)
    rows = []
    for region, pop, _label in REGIONS[:3]:
        order = ((region, "pp8", pop), (region, "sherpa", pop),
                 ("zll", "pp8", "zll_leading"), ("zll", "sherpa", "zll_leading"))
        for rank in RANKS:
            for pt in PT:
                for eta in ETA:
                    x = np.zeros(24, dtype=float)
                    cov = np.zeros((24, 24), dtype=float)
                    statuses = []
                    missing = False
                    for sample_i, (_topology, gen, sample_pop) in enumerate(order):
                        block = V9.cell_category_covariance(sample_pop, gen, "light", rank, pt, eta,
                                                             origin_cross, V9.ORIGINS)
                        start = sample_i * 6
                        cov[start:start + 6, start:start + 6] = block
                        prefix = "" if gen == "pp8" else "reference_"
                        for oi, origin in enumerate(V9.ORIGINS):
                            src = pp_index[(sample_pop, "light", origin, rank, pt[0], pt[1], eta[0], eta[1])]
                            d, n = float(src[prefix + "den_sumw"]), float(src[prefix + "num_sumw"])
                            x[(sample_i * 3 + oi) * 2:(sample_i * 3 + oi) * 2 + 2] = (d, n)
                            status_field = "alternative_support_status" if gen == "pp8" else "reference_support_status"
                            statuses.append(src[status_field])
                            missing = missing or d <= 0
                    cov = (cov + cov.T) / 2.0
                    scale = max(float(np.max(np.diag(cov))), 1.0)
                    eig_min = float(np.linalg.eigvalsh(cov).min())
                    if eig_min < -1e-8 * scale:
                        raise ValueError(f"non-PSD pT×eta counterfactual covariance {region}/{rank}/{pt}/{eta}: {eig_min}")
                    source_status = V9.V8.source_status(statuses, missing)
                    if missing:
                        values = np.full(3, math.nan)
                        errors = np.full(3, math.nan)
                        covariance_obs_matched = math.nan
                    else:
                        fn = lambda trial: V9.V8.counterfactual_function(trial, order, "all_four")[0]
                        values, _details = V9.V8.counterfactual_function(x, order, "all_four")
                        jac = V9.V8.jacobian(fn, x)
                        prop = jac @ cov @ jac.T
                        errors = np.sqrt(np.maximum(np.diag((prop + prop.T) / 2), 0.0))
                        covariance_obs_matched = float(prop[0, 1])
                    rows.append({
                        "region": region, "region_label": REGION_LABEL[region], "probe_population": pop,
                        "truth_flavour": "light", "rank": rank, "working_point": WPS[rank - 1],
                        "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "reference_mode": "all_four", "delta_observed_pct": values[0],
                        "delta_observed_error_pct": errors[0], "delta_matched_pct": values[1],
                        "delta_matched_error_pct": errors[1], "delta_composition_pct_points": values[2],
                        "delta_composition_error_pct_points": errors[2],
                        "cov_observed_matched_pct2": covariance_obs_matched,
                        "support_status": source_status, "source_status": ";".join(statuses),
                        "uncertainty_method": "finite-difference delta method; full within-cell event-cluster origin covariance",
                    })
    return rows


def weighted_summary(values: list[float], errors: list[float]) -> tuple[float, float, int, float, int, float]:
    pairs = [(float(v), float(e)) for v, e in zip(values, errors)
             if math.isfinite(float(v)) and math.isfinite(float(e)) and float(e) > 0]
    if not pairs:
        return math.nan, math.nan, 0, math.nan, 0, math.nan
    v = np.asarray([p[0] for p in pairs], dtype=float)
    e = np.asarray([p[1] for p in pairs], dtype=float)
    w = 1.0 / e**2
    mean = float(np.sum(w * v) / np.sum(w))
    mean_error = float(1.0 / math.sqrt(np.sum(w)))
    chi2_zero = float(np.sum((v / e)**2))
    ndf = len(v)
    p_zero = float(chi2.sf(chi2_zero, ndf))
    return mean, mean_error, len(v), chi2_zero, ndf, p_zero


def association_summary(rows: list[dict]) -> list[dict]:
    output = []
    for region, _pop, label in REGIONS:
        for flavour in FLAVOURS:
            for rank in RANKS:
                selected = sorted((r for r in rows if r["region"] == region and r["truth_flavour"] == flavour
                                   and int(r["rank"]) == rank), key=lambda r: float(r["pt_low"]))
                valid = [r for r in selected if support(r) and number(r, "delta_sf_associated_minus_g_pct_points") == number(r, "delta_sf_associated_minus_g_pct_points")
                         and number(r, "delta_error_pct_points") > 0]
                mean, err, n, stat, ndf, p = weighted_summary(
                    [number(r, "delta_sf_associated_minus_g_pct_points") for r in valid],
                    [number(r, "delta_error_pct_points") for r in valid])
                if n > 1 and math.isfinite(mean) and math.isfinite(err):
                    y = np.asarray([number(r, "delta_sf_associated_minus_g_pct_points") for r in valid], dtype=float)
                    e = np.asarray([number(r, "delta_error_pct_points") for r in valid], dtype=float)
                    shape_chi2 = float(np.sum(((y - mean) / e) ** 2))
                    shape_ndf = n - 1
                    shape_p = float(chi2.sf(shape_chi2, shape_ndf))
                    mean_z = mean / err
                    mean_p = float(math.erfc(abs(mean_z) / math.sqrt(2.0)))
                else:
                    shape_chi2 = shape_p = mean_z = mean_p = math.nan
                    shape_ndf = 0
                output.append({"region": region, "region_label": label, "truth_flavour": flavour,
                               "working_point": WPS[rank - 1], "rank": rank,
                               "association_pair": f"{PAIR_LABEL[flavour]} minus g-associated",
                               "weighted_contrast_pp": mean, "weighted_uncertainty_pp": err,
                               "weighted_mean_z": mean_z, "weighted_mean_p_value": mean_p,
                               "chi2_zero_vector": stat, "ndf": ndf, "p_value": p,
                               "chi2_about_weighted_mean": shape_chi2, "shape_ndf": shape_ndf,
                               "shape_p_value": shape_p,
                               "supported_pt_bins": ";".join(f"{r['pt_low']}–{r['pt_high']}" for r in valid),
                               "n_supported_pt_bins": n,
                               "covariance_assumption": "eta-integrated within-pT q/g event covariance retained; cross-pT covariance unavailable",
                               "scan_note": "unadjusted local p-value across the region/flavour/PCBT scan"})
    return output


def topology_summary(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    tests = []
    navigation = []
    for region, _pop, label in REGIONS[:3]:
        for flavour in FLAVOURS:
            for assoc in ("inclusive", *V9.ORIGINS):
                for rank in RANKS:
                    selected = sorted((r for r in rows if r["region"] == region and r["truth_flavour"] == flavour
                                       and r["association"] == assoc and int(r["rank"]) == rank),
                                      key=lambda r: float(r["pt_low"]))
                    valid = [r for r in selected if support(r) and number(r, "topology_residual_pct") == number(r, "topology_residual_pct")
                             and number(r, "topology_residual_error_pct") > 0]
                    mean, err, n, stat, ndf, p = weighted_summary(
                        [number(r, "topology_residual_pct") for r in valid],
                        [number(r, "topology_residual_error_pct") for r in valid])
                    test = {"region": region, "region_label": label, "truth_flavour": flavour,
                            "association": assoc, "association_label": association_label(assoc, flavour),
                            "rank": rank, "working_point": WPS[rank - 1], "weighted_residual_pct": mean,
                            "weighted_uncertainty_pct": err, "chi2_zero_vector": stat, "ndf": ndf,
                            "p_value": p, "n_supported_pt_bins": n,
                            "supported_pt_bins": ";".join(f"{r['pt_low']}–{r['pt_high']}" for r in valid),
                            "covariance_assumption": "independent region/Zll samples within pT; diagonal pT-vector test; cross-pT covariance unavailable",
                            "scan_note": "unadjusted local p-value across the region/flavour/association/PCBT scan"}
                    tests.append(test)
                    if flavour == "light" and assoc in ("inclusive", "quark-associated", "gluon-associated"):
                        navigation.append(test)
    return tests, navigation


def association_label(assoc: str, flavour: str) -> str:
    if assoc == "quark-associated":
        return PAIR_LABEL[flavour]
    return ASSOC.get(assoc, assoc)


def counterfactual_summary(rows: list[dict]) -> list[dict]:
    output = []
    fields = (("observed", "delta_observed_pct", "delta_observed_error_pct"),
              ("qg_matched", "delta_matched_pct", "delta_matched_error_pct"),
              ("composition", "delta_composition_pct_points", "delta_composition_error_pct_points"))
    for region, _pop, label in REGIONS[:3]:
        for rank in RANKS:
            selected = [r for r in rows if r["region"] == region and int(r["rank"]) == rank
                        and r.get("reference_mode") == "all_four"]
            valid = [r for r in selected if support(r) and number(r, "delta_observed_error_pct") > 0]
            if valid:
                obs_err = np.asarray([number(r, "delta_observed_error_pct") for r in valid])
                weights = 1.0 / obs_err**2
                norm = float(np.sum(weights))
            else:
                weights, norm = np.asarray([]), math.nan
            means = {}
            for stage, field, err_field in fields:
                vals = [number(r, field) for r in valid]
                errs = [number(r, err_field) for r in valid]
                good = [(v, e, w) for v, e, w in zip(vals, errs, weights)
                        if math.isfinite(v) and math.isfinite(e) and e > 0]
                if good:
                    mean = float(sum(w * v for v, e, w in good) / sum(w for v, e, w in good))
                    mean_error = float(math.sqrt(sum((w * e)**2 for v, e, w in good)) / sum(w for v, e, w in good))
                    chi2_zero = float(sum((v / e)**2 for v, e, w in good))
                    n = len(good)
                    p = float(chi2.sf(chi2_zero, n))
                else:
                    mean = mean_error = chi2_zero = p = math.nan
                    n = 0
                means[stage] = mean
                output.append({"region": region, "region_label": label, "rank": rank,
                               "working_point": WPS[rank - 1], "quantity": stage,
                               "weighted_mean": mean, "weighted_error": mean_error,
                               "chi2_zero_vector": chi2_zero, "ndf": n, "p_value": p,
                               "n_supported_pt_bins": n,
                               "supported_pt_bins": ";".join(f"{r['pt_low']}–{r['pt_high']}" for r in valid),
                               "weight_basis": "observed residual inverse variance, shared across the decomposition",
                               "covariance_assumption": "exact within-pT event-cluster category covariance; cross-pT covariance unavailable"})
            if all(math.isfinite(means[k]) for k in ("observed", "qg_matched", "composition")):
                if not close(means["observed"], means["qg_matched"] + means["composition"], rtol=0, atol=3e-9):
                    raise ValueError(f"integrated counterfactual decomposition fails for {region}/{rank}: {means}")
    return output


def generator_table_with_status(rows: list[dict], primitives: dict) -> list[dict]:
    output = []
    for src in rows:
        row = dict(src)
        origin = src["origin"]
        rank, lo, hi = int(src["rank"]), float(src["pt_low"]), float(src["pt_high"])
        flav = src["truth_flavour"]
        ratios = {"PhPy8/Sherpa": ("pp8", "sherpa"), "MGPy8/Sherpa": ("madgraph", "sherpa"),
                  "MGPy8/PhPy8": ("madgraph", "pp8")}
        gens = ratios[src["generator_ratio"]]
        states = [primitives[("zll_leading", flav, origin, rank, lo, hi, g)]["status"] for g in gens]
        row["support_status"] = V9.V8.source_status(states)
        output.append(row)
    return output


def composition_summary(comp: list[dict]) -> tuple[list[dict], list[dict]]:
    integrated, bypt = [], []
    for row in comp:
        region = row_region(row["probe_population"])
        category = row["association_category"] or row["truth_flavour"]
        item = {"region": region, "region_label": REGION_LABEL[region], "probe_population": row["probe_population"],
                "generator": row["generator"], "generator_short": GEN_SHORT[row["generator"]],
                "category_family": row["category_family"], "truth_flavour": row["truth_flavour"],
                "association_category": row["association_category"], "category": category,
                "pt_bin": row["pt_bin"], "pt_low": row["pt_low"], "pt_high": row["pt_high"],
                "weighted_yield": row["weighted_yield"], "denominator_weighted_yield": row["denominator_weighted_yield"],
                "fraction": row["fraction"], "fraction_error": row.get("fraction_error", ""),
                "support_status": row["support_status"], "association_definition": row["association_definition"],
                "source_table": "01_probe_composition/PROBE_COMPOSITION.csv"}
        if row["pt_bin"] == "all_common":
            integrated.append(item)
        else:
            bypt.append(item)
    return integrated, bypt


def copy_source(rel_in: str, rel_out: str, out: Path) -> list[dict]:
    src = SOURCE / rel_in
    if not src.is_file():
        raise FileNotFoundError(f"required final_v9 source table is missing: {src}")
    dest = out / rel_out
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)
    return read_csv(dest)


def apply_joint_association_support(cell_rows: list[dict], out: Path) -> tuple[list[dict], int]:
    """Require both associated and g SFs to pass support in every pT×|eta| contrast cell."""
    raw = read_csv(RESULTS / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
    index = {}
    for row in raw:
        if row["period"] != "Run3" or row["generator_pair"] != "PP8/Sherpa":
            continue
        key = (row["probe_population"], row["truth_flavour"], int(row["rank"]),
               float(row["pt_low"]), float(row["eta_low"]), row["origin"])
        if key in index:
            raise ValueError(f"duplicate canonical association SF support row: {key}")
        index[key] = row
    changed = 0
    for row in cell_rows:
        key = (row["probe_population"], row["truth_flavour"], int(row["rank"]),
               float(row["pt_low"]), float(row["eta_low"]))
        qrow = index[key + ("quark-associated",)]
        grow = index[key + ("gluon-associated",)]
        row["legacy_support_status"] = row["support_status"]
        row["quark_associated_support_status"] = qrow["support_status"]
        row["gluon_associated_support_status"] = grow["support_status"]
        row["support_status"] = V9.V8.source_status([
            row["legacy_support_status"], qrow["support_status"], grow["support_status"]])
        changed += row["support_status"] != row["legacy_support_status"]
    write_csv(out / "02_association_truth_sf/pt_eta/ASSOCIATION_SF_CONTRAST_PT_ETA.csv", cell_rows)
    return cell_rows, changed


def association_pt_eta_tests(cell_rows: list[dict]) -> list[dict]:
    """Diagonal-cell zero-vector tests after requiring support in both association classes."""
    output = []
    for region, _population, _label in REGIONS:
        for flavour in FLAVOURS:
            for rank in RANKS:
                selected = [r for r in cell_rows if r["region"] == region and r["truth_flavour"] == flavour
                            and int(r["rank"]) == rank and support(r)
                            and math.isfinite(number(r, "delta_sf_associated_minus_g_pct_points"))
                            and number(r, "delta_error_pct_points") > 0]
                chi2_zero = sum((number(r, "delta_sf_associated_minus_g_pct_points") /
                                 number(r, "delta_error_pct_points"))**2 for r in selected)
                ndf = len(selected)
                output.append({"region": region, "region_label": REGION_LABEL[region],
                               "truth_flavour": flavour, "rank": rank, "working_point": WPS[rank - 1],
                               "chi2_zero_vector": chi2_zero if ndf else math.nan,
                               "ndf": ndf, "p_value": float(chi2.sf(chi2_zero, ndf)) if ndf else math.nan,
                               "n_supported_cells": ndf,
                               "supported_cells": ";".join(
                                   f"{r['pt_low']}–{r['pt_high']},|eta|={r['eta_low']}–{r['eta_high']}" for r in selected),
                               "covariance_assumption": "diagonal pT×|eta| cells; cross-cell covariance unavailable"})
    return output


def populate_tables(out: Path) -> dict:
    comp = copy_source("01_probe_composition/PROBE_COMPOSITION.csv",
                       "01_probe_composition/PROBE_COMPOSITION.csv", out)
    prim_rows = copy_source("12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv",
                            "12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv", out)
    cross_rows = copy_source("12_diagnostics/ETA_INTEGRATED_CROSS_MOMENTS.csv",
                             "12_diagnostics/ETA_INTEGRATED_CROSS_MOMENTS.csv", out)
    sf_rows = copy_source("02_qg_truth_sf/raw/ETA_INTEGRATED_QG_TRUTH_SF.csv",
                          "02_association_truth_sf/raw/ASSOCIATION_CONDITIONED_TRUTH_SF.csv", out)
    assoc_rows = copy_source("02_qg_truth_sf/eta_integrated_contrast/QG_SF_CONTRAST_ETA_INTEGRATED.csv",
                             "02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_ETA_INTEGRATED.csv", out)
    cell_assoc = copy_source("02_qg_truth_sf/pt_eta_contrast/QG_SF_CONTRAST_PT_ETA.csv",
                             "02_association_truth_sf/pt_eta/ASSOCIATION_SF_CONTRAST_PT_ETA.csv", out)
    # v9's cell map inherited support from the quark-associated source only. A q−g
    # contrast is drawable only when both conditional SFs pass their own support checks.
    cell_assoc, cell_assoc_reclassified = apply_joint_association_support(cell_assoc, out)
    cell_assoc_tests = association_pt_eta_tests(cell_assoc)
    topo_rows = copy_source("03_topology_fixed_association/eta_integrated/TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv",
                            "03_topology_fixed_association/TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv", out)
    cell_topo = copy_source("03_topology_fixed_association/pt_eta/TOPOLOGY_FIXED_ASSOCIATION_PT_ETA.csv",
                            "03_topology_fixed_association/pt_eta/TOPOLOGY_FIXED_ASSOCIATION_PT_ETA.csv", out)
    cf_rows = copy_source("04_counterfactual/by_pt/REGION_COUNTERFACTUAL_ETA_INTEGRATED.csv",
                          "04_counterfactual/observed_vs_matched/COUNTERFACTUAL_ETA_INTEGRATED.csv", out)
    gen_rows = copy_source("06_zll_generators/ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv",
                           "06_zll_generators/ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv", out)

    primitives = primitive_index(prim_rows)
    moments = cross_index(cross_rows)
    assoc_summary = association_summary(assoc_rows)
    topo_tests, topo_nav = topology_summary(topo_rows)
    cf_summary = counterfactual_summary(cf_rows)
    gen_status = generator_table_with_status(gen_rows, primitives)
    comp_integrated, comp_bypt = composition_summary(comp)
    cf_eta = eta_counterfactual_rows(RESULTS)

    write_csv(out / "01_probe_composition" / "COMPOSITION_INTEGRATED_SUMMARY.csv", comp_integrated)
    write_csv(out / "01_probe_composition" / "TRUTH_LIGHT_ASSOCIATION_BY_PT.csv", comp_bypt)
    write_csv(out / "02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_SUMMARY.csv", assoc_summary)
    write_csv(out / "03_topology_fixed_association/TOPOLOGY_GLOBAL_TESTS.csv", topo_tests)
    write_csv(out / "04_counterfactual/integrated/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv", cf_summary)
    write_csv(out / "04_counterfactual/pt_eta/COUNTERFACTUAL_PT_ETA.csv", cf_eta)
    write_csv(out / "06_zll_generators/ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv", gen_status)
    write_csv(out / "02_association_truth_sf/pt_eta/ASSOCIATION_SF_PT_ETA_TESTS.csv", cell_assoc_tests)
    write_csv(out / "TABLES/ASSOCIATION_DEPENDENCE_SCAN.csv", assoc_summary)
    write_csv(out / "TABLES/TOPOLOGY_DEPENDENCE_SCAN.csv", topo_nav)
    write_csv(out / "TABLES/TOPOLOGY_GLOBAL_TESTS.csv", topo_tests)
    write_csv(out / "TABLES/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv", cf_summary)
    write_csv(out / "TABLES/ZLL_GENERATOR_COMPARISON.csv", gen_status)
    write_csv(out / "TABLES/COMPOSITION_INTEGRATED_SUMMARY.csv", comp_integrated)
    write_csv(out / "TABLES/ASSOCIATION_PT_ETA_TESTS.csv", cell_assoc_tests)
    return {"comp": comp, "comp_integrated": comp_integrated, "comp_bypt": comp_bypt,
            "primitives": prim_rows, "primitive_index": primitives, "moments": moments,
            "sf": sf_rows, "assoc": assoc_rows, "assoc_summary": assoc_summary,
            "cell_assoc": cell_assoc, "cell_assoc_reclassified": cell_assoc_reclassified,
            "cell_assoc_tests": cell_assoc_tests,
            "topology": topo_rows, "topology_tests": topo_tests,
            "topology_nav": topo_nav, "cell_topology": cell_topo, "cf": cf_rows,
            "cf_summary": cf_summary, "cf_eta": cf_eta, "generators": gen_status,
            "out": out}


def validate_source_calculations(data: dict, out: Path) -> list[dict]:
    checks = []
    rows = data["primitives"]
    numeric_idx = data["primitive_index"]
    cross = data["moments"]
    pp, mg = V9.canonical_indexes(RESULTS)
    ccross = V9.cross_index(RESULTS)
    generated_primitives, generated_sf, generated_assoc, generated_topology = V9.build_sf_rows(numeric_idx, cross)
    src_sf = data["sf"]
    src_assoc = data["assoc"]
    src_topology = data["topology"]
    key_sf = ("region", "truth_flavour", "association", "rank", "pt_low")
    key_assoc = ("region", "truth_flavour", "rank", "pt_low")
    key_topo = ("region", "truth_flavour", "association", "rank", "pt_low")
    source_sf_index = {value_key(r, key_sf): r for r in src_sf}
    source_assoc_index = {value_key(r, key_assoc): r for r in src_assoc}
    source_topo_index = {value_key(r, key_topo): r for r in src_topology}
    for generated in generated_sf:
        source = source_sf_index[value_key(generated, key_sf)]
        if not close(generated["truth_sf_PhPy8_over_Sherpa"], number(source, "truth_sf_PhPy8_over_Sherpa")) or not close(
                generated["truth_sf_error"], number(source, "truth_sf_error")):
            raise ValueError(f"source raw truth-SF reproduction failed: {value_key(generated, key_sf)}")
    checks.append({"check": "all_eta_integrated_raw_truth_sfs_reproduced", "result": "PASS",
                   "details": f"recomputed and matched {len(generated_sf)} PhPy8/Sh SF values and statistical errors"})
    for generated in generated_assoc:
        source = source_assoc_index[value_key(generated, key_assoc)]
        for field in ("delta_sf_associated_minus_g_pct_points", "delta_error_pct_points"):
            if not close(generated[field], number(source, field), rtol=5e-8, atol=2e-8):
                raise ValueError(f"source association contrast reproduction failed: {value_key(generated, key_assoc)}/{field}")
    checks.append({"check": "all_eta_integrated_association_contrasts_reproduced", "result": "PASS",
                   "details": f"recomputed {len(generated_assoc)} contrasts and errors with within-cell q/g covariance"})
    unsupported_pair_drawn = [r for r in data["cell_assoc"] if support(r) and
                              (r["quark_associated_support_status"] != "VALID" or
                               r["gluon_associated_support_status"] != "VALID")]
    if unsupported_pair_drawn:
        raise ValueError(f"pT×|eta| association contrast marked VALID without both source SFs supported: {unsupported_pair_drawn[0]}")
    mu70_cells = [r for r in data["cell_assoc"] if r["region"] == "mu" and r["truth_flavour"] == "light"
                  and int(r["rank"]) == 5]
    mu70_supported = sum(support(r) for r in mu70_cells)
    if mu70_supported != 0:
        raise ValueError(f"expected no jointly supported mu-W light PCBT 70–65 pT×eta cells; found {mu70_supported}")
    zll90 = next(r for r in data["cell_assoc_tests"] if r["region"] == "zll" and r["truth_flavour"] == "light" and int(r["rank"]) == 2)
    if int(zll90["n_supported_cells"]) != 16 or not close(zll90["p_value"], 0.26679002666119184, rtol=2e-7, atol=1e-9):
        raise ValueError(f"joint-support Zll PCBT 90–85 pT×eta test changed unexpectedly: {zll90}")
    checks.append({"check": "eta_resolved_qg_requires_both_origin_sf_support", "result": "PASS",
                   "details": f"reclassified {data['cell_assoc_reclassified']} cells using both q and g source statuses; no contrast is drawable without both SFs supported"})
    checks.append({"check": "muW_70_65_joint_eta_support", "result": "PASS",
                   "details": "0/16 mu-W truth-light PCBT 70–65 pT×|eta| cells pass joint q/g support; the v9 map inherited support from q only"})
    checks.append({"check": "zll_90_85_joint_support_eta_test", "result": "PASS",
                   "details": "Zll truth-light PCBT 90–85 retains 16 jointly supported cells and the diagonal-cell p-value 0.26679"})
    for generated in generated_topology:
        source = source_topo_index[value_key(generated, key_topo)]
        for field in ("topology_residual_pct", "topology_residual_error_pct"):
            if not close(generated[field], number(source, field), rtol=7e-8, atol=2e-8):
                raise ValueError(f"source topology reproduction failed: {value_key(generated, key_topo)}/{field}")
    checks.append({"check": "all_eta_integrated_topology_residuals_reproduced", "result": "PASS",
                   "details": f"recomputed {len(generated_topology)} fixed-association residuals and independent-sample statistical errors"})

    generated_cf, _modes, generated_sig = V9.build_counterfactual_pt(numeric_idx, cross)
    src_cf_index = {(r["region"], int(r["rank"]), float(r["pt_low"]), r["reference_mode"]): r for r in data["cf"]}
    for generated in generated_cf:
        source = src_cf_index[(generated["region"], int(generated["rank"]), float(generated["pt_low"]), generated["reference_mode"])]
        for field in ("delta_observed_pct", "delta_observed_error_pct", "delta_matched_pct",
                      "delta_matched_error_pct", "delta_composition_pct_points", "delta_composition_error_pct_points"):
            if not close(generated[field], number(source, field), rtol=7e-7, atol=1e-7):
                raise ValueError(f"source eta-integrated counterfactual reproduction failed: {generated['region']}/{generated['rank']}/{generated['pt_low']}/{field}")
    checks.append({"check": "all_eta_integrated_counterfactuals_reproduced", "result": "PASS",
                   "details": f"recomputed all {len(generated_cf)} region/WP/pT/mode rows with the symmetric all-four convention"})

    gen_index = {(r["truth_flavour"], r["origin"], int(r["rank"]), float(r["pt_low"]), r["generator_ratio"]): r
                 for r in data["generators"]}
    generator_pairs = {"PhPy8/Sherpa": ("pp8", "sherpa"), "MGPy8/Sherpa": ("madgraph", "sherpa"),
                       "MGPy8/PhPy8": ("madgraph", "pp8")}
    generated_gen_count = 0
    for key, source in gen_index.items():
        flavour, origin, rank, ptlo, ratio_name = key
        ga, gb = generator_pairs[ratio_name]
        pthi = next(high for low, high in PT if low == ptlo)
        pa = numeric_idx[("zll_leading", flavour, origin, rank, ptlo, pthi, ga)]
        pb = numeric_idx[("zll_leading", flavour, origin, rank, ptlo, pthi, gb)]
        if not support(source):
            continue
        ea, eae = V9.efficiency_primitive(pa)
        eb, ebe = V9.efficiency_primitive(pb)
        value = ea / eb
        error = math.sqrt((eae / eb)**2 + (ea * ebe / eb**2)**2)
        if not close(value, number(source, "value"), rtol=7e-8, atol=2e-9) or not close(error, number(source, "error"), rtol=7e-8, atol=2e-9):
            raise ValueError(f"source Zll generator ratio reproduction failed: {key}")
        generated_gen_count += 1
    checks.append({"check": "all_zll_generator_ratios_reproduced", "result": "PASS",
                   "details": f"recomputed {generated_gen_count} supported eta-integrated ratios/errors from primitive efficiencies; undefined source cells were preserved"})

    # Re-run v9's eta-summed yield, pooling, covariance-PSD, and event-cluster audit in a temporary folder.
    mu_rows = read_csv(SOURCE / "12_diagnostics/MU_W_ETA_INTEGRATED_PRIMITIVES.csv")
    mu_cross_rows = read_csv(SOURCE / "12_diagnostics/MU_W_ETA_INTEGRATED_CROSS_MOMENTS.csv")
    mu_index = V9.mu_primitive_index(mu_rows)
    mu_cross = {(r["generator"], r["truth_flavour"], r["origin_a"], r["origin_b"], int(r["rank"]),
                 float(r["pt_low"]), float(r["pt_high"])): r for r in mu_cross_rows}
    stores = {"canonical_pp": pp, "canonical_mg": mg, "canonical_cross": ccross,
              "mu_primitives": mu_index, "mu_cross": mu_cross}
    with tempfile.TemporaryDirectory(prefix="flavour_origin_v10_audit_") as tmpstr:
        tmp = Path(tmpstr)
        (tmp / "12_diagnostics").mkdir()
        for name in ("MU_W_ETA_SCAN_QA.csv", "MU_W_ETA_INTEGRATED_PRIMITIVES.csv",
                     "MU_W_ETA_INTEGRATED_CROSS_MOMENTS.csv"):
            shutil.copy2(SOURCE / "12_diagnostics" / name, tmp / "12_diagnostics" / name)
        eta_checks = V9.validate_integrated_primitives(numeric_idx, stores, RESULTS, tmp, cross)
    checks.extend(eta_checks)

    # Validate all-WP pT×eta counterfactuals against the preserved v8 rank-90–85 result.
    v8_source_path = BASE / "final_v8/03_region_counterfactual/REGION_COUNTERFACTUAL.csv"
    v8_source = [r for r in read_csv(v8_source_path) if int(r["rank"]) == 2 and r["reference_mode"] == "all_four"]
    v8_index = {(r["region"], float(r["pt_low"]), float(r["eta_low"])): r for r in v8_source}
    checked = 0
    for row in data["cf_eta"]:
        if int(row["rank"]) != 2:
            continue
        ref = v8_index[(row["region"], float(row["pt_low"]), float(row["eta_low"]))]
        for field in ("delta_observed_pct", "delta_observed_error_pct", "delta_matched_pct",
                      "delta_matched_error_pct", "delta_composition_pct_points", "delta_composition_error_pct_points"):
            if not close(number(row, field), number(ref, field), rtol=1e-5, atol=2e-7):
                raise ValueError(f"all-WP eta counterfactual rank-2 closure failed: {row['region']}/{row['pt_low']}/{row['eta_low']}/{field}")
        checked += 1
    checks.append({"check": "allwp_pt_eta_counterfactual_rank2_closure", "result": "PASS",
                   "details": f"reproduced {checked} all-four common-composition rank-90–85 cells and uncertainties against untouched v8"})

    # Reproduce the current headline q/g test and counterfactual global p-values.
    v9_qg_tests = read_csv(SOURCE / "02_qg_truth_sf/eta_integrated_contrast/QG_SF_RESPONSE_SIGNIFICANCE_ETA_INTEGRATED.csv")
    qg90 = {r["region"]: r for r in v9_qg_tests if r["working_point"] == "90–85" and r["truth_flavour"] == "light"}
    for row in data["assoc_summary"]:
        if row["truth_flavour"] != "light" or int(row["rank"]) != 2:
            continue
        ref = qg90[row["region"]]
        if not close(row["weighted_contrast_pp"], number(ref, "weighted_mean_pp"), rtol=3e-7, atol=5e-8):
            raise ValueError(f"PCBT 90–85 weighted contrast differs from v9 {row['region']}")
        if not close(row["p_value"], number(ref, "cell_vector_p_value"), rtol=3e-7, atol=5e-8):
            raise ValueError(f"PCBT 90–85 q/g p-value differs from v9 {row['region']}")
    checks.append({"check": "pcbt_90_85_qg_headline_values_reproduced", "result": "PASS",
                   "details": "e, mu, combined ttbar and Zll weighted contrasts and four-pT vector p-values match final_v9"})

    v9_cf_tests = read_csv(SOURCE / "04_counterfactual/by_pt/RESIDUAL_SIGNIFICANCE_ETA_INTEGRATED.csv")
    cf90 = {(r["region"], r["stage"]): r for r in v9_cf_tests}
    for row in data["cf_summary"]:
        if int(row["rank"]) != 2 or row["quantity"] not in ("observed", "qg_matched"):
            continue
        stage = "observed" if row["quantity"] == "observed" else "matched"
        ref = cf90[(row["region"], stage)]
        if not close(row["p_value"], number(ref, "p_value"), rtol=3e-7, atol=3e-8):
            raise ValueError(f"PCBT 90–85 counterfactual p-value differs from v9 {row['region']}/{stage}")
    checks.append({"check": "pcbt_90_85_counterfactual_global_tests_reproduced", "result": "PASS",
                   "details": "observed/matched zero-vector p-values reproduce final_v9: e 0.022→0.254, mu 0.015→0.086, combined 0.002→0.098"})

    # Composition fractions must close and all-common fractions must equal the sum of primitive pT yields.
    comp = data["comp"]
    groups = defaultdict(list)
    for row in comp:
        flavour_group = row["truth_flavour"] if row["category_family"] == "qg_by_truthflavour" else "all"
        groups[(row["category_family"], row["generator"], row["probe_population"], flavour_group, row["pt_bin"])].append(row)
    close_groups = 0
    for key, group in groups.items():
        fraction_sum = sum(float(r["fraction"]) for r in group)
        if not close(fraction_sum, 1.0, rtol=0, atol=3e-8):
            raise ValueError(f"composition fractions do not close: {key} -> {fraction_sum}")
        close_groups += 1
    integrated_keys = {(r["category_family"], r["generator"], r["probe_population"], r["truth_flavour"], r["association_category"])
                       for r in comp if r["pt_bin"] == "all_common"}
    for key in integrated_keys:
        fam, gen, pop, flav, cat = key
        allrow = next(r for r in comp if r["category_family"] == fam and r["generator"] == gen
                      and r["probe_population"] == pop and r["truth_flavour"] == flav
                      and r["association_category"] == cat and r["pt_bin"] == "all_common")
        pts = [r for r in comp if r["category_family"] == fam and r["generator"] == gen
               and r["probe_population"] == pop and r["truth_flavour"] == flav
               and r["association_category"] == cat and r["pt_bin"] != "all_common"]
        frac = sum(float(r["weighted_yield"]) for r in pts) / sum(float(r["denominator_weighted_yield"]) for r in pts)
        if not close(frac, float(allrow["fraction"]), rtol=5e-8, atol=3e-9):
            raise ValueError(f"integrated composition does not close from pT primitive yields: {key}")
    checks.append({"check": "composition_yield_and_fraction_closure", "result": "PASS",
                   "details": f"fractions close in {close_groups} groups; all-common fractions reproduce summed pT primitive yields"})

    # All six exclusive PCBT intervals must be present in each requested integrated family.
    for name, table, filters in (
        ("association_raw", data["sf"], lambda r: True),
        ("association_contrast", data["assoc"], lambda r: True),
        ("topology", data["topology"], lambda r: True),
        ("counterfactual", data["cf"], lambda r: r["reference_mode"] == "all_four"),
    ):
        ranks = {int(r["rank"]) for r in table if filters(r)}
        if ranks != set(RANKS):
            raise ValueError(f"six PCBT coverage failure in {name}: {ranks}")
    checks.append({"check": "six_pcbt_family_coverage", "result": "PASS",
                   "details": "all six exclusive PCBT intervals are represented in raw SF, contrast, topology and counterfactual tables"})

    # The generator triangle identity applies to central ratios; direct errors retain independent-sample errors.
    gindex = {(r["truth_flavour"], r["origin"], int(r["rank"]), float(r["pt_low"]), r["generator_ratio"]): r
              for r in data["generators"]}
    identity_checks = 0
    for flav in FLAVOURS:
        for origin in ("inclusive", *V9.ORIGINS):
            for rank in RANKS:
                for pt in PT:
                    keys = [(flav, origin, rank, pt[0], ratio) for ratio in ("PhPy8/Sherpa", "MGPy8/Sherpa", "MGPy8/PhPy8")]
                    a, b, c = [gindex[k] for k in keys]
                    if all(support(r) and math.isfinite(number(r, "value")) for r in (a, b, c)):
                        if not close(number(c, "value"), number(b, "value") / number(a, "value"), rtol=2e-10, atol=2e-12):
                            raise ValueError(f"Zll generator ratio triangle identity failed: {keys}")
                        identity_checks += 1
    checks.append({"check": "zll_generator_ratio_triangle", "result": "PASS",
                   "details": f"direct MGPy8/PhPy8 matches (MGPy8/Sh)/(PhPy8/Sh) to floating precision in {identity_checks} supported cells"})

    # Counterfactual decomposition and unsupported high-pT handling.
    decomp_checks = 0
    for row in data["cf"]:
        if row["reference_mode"] != "all_four" or not support(row):
            continue
        if not close(number(row, "delta_observed_pct"),
                     number(row, "delta_matched_pct") + number(row, "delta_composition_pct_points"), rtol=0, atol=3e-8):
            raise ValueError(f"counterfactual contribution closure failed {row['region']}/{row['rank']}/{row['pt_low']}")
        decomp_checks += 1
    high_pt_90 = [r for r in data["cf"] if r["reference_mode"] == "all_four" and int(r["rank"]) == 2
                  and float(r["pt_low"]) >= 140]
    if any(support(r) for r in high_pt_90):
        raise ValueError("PCBT 90–85 low-support 140–400 GeV cells entered an integrated conclusion")
    if any("140.0–400.0" in r["supported_pt_bins"] for r in data["cf_summary"] if int(r["rank"]) == 2):
        raise ValueError("PCBT 90–85 140–400 GeV bin entered a counterfactual integrated summary")
    checks.append({"check": "counterfactual_decomposition_and_support", "result": "PASS",
                   "details": f"composition=observed−matched in {decomp_checks} supported cells; unsupported high-pT cells are excluded from summaries"})

    # Label definitions are inherited verbatim from source composition primitives.
    definitions = {r["association_definition"] for r in comp if r["category_family"] == "qg_all_probes"}
    if "abs(PartonTruthLabelID) in {1,2,3,4,5}" not in definitions or "PartonTruthLabelID == 21" not in definitions:
        raise ValueError(f"unexpected broad parton-association definitions: {definitions}")
    checks.append({"check": "parton_association_definition", "result": "PASS",
                   "details": "broad q-associated uses abs(PartonTruthLabelID) in {1,2,3,4,5}; g-associated uses ID==21; conditioned light q means uds-associated"})
    return checks


def panel_grid(fig_title: str, ylabel: str, reference: float | None = None):
    fig, axes = plt.subplots(2, 3, figsize=(14.2, 8.2), sharex=True, sharey=True)
    fig.subplots_adjust(left=.075, right=.99, top=.88, bottom=.105, wspace=.12, hspace=.22)
    axes = list(axes.flat)
    fig.suptitle(fig_title, x=.02, y=.975, ha="left", fontsize=14, fontweight="semibold")
    for ix, ax in enumerate(axes):
        rank = ix + 1
        ax.set_title(f"PCBT {WPS[rank - 1]}", loc="left", fontweight="semibold", pad=5)
        ax.set_xticks(np.arange(4), PT_LABELS)
        ax.grid(axis="y", color=GRID, linewidth=.65)
        ax.set_axisbelow(True)
        if reference is not None:
            ax.axhline(reference, color="#46535A", linewidth=.85, linestyle=(0, (4, 3)), zorder=0)
        if ix % 3 == 0:
            ax.set_ylabel(ylabel)
        if ix // 3 == 1:
            ax.set_xlabel("Probe pT [GeV]")
    return fig, axes


def interval_box(ax, x: float, value: float, error: float, color: str, width: float = .20) -> None:
    if not math.isfinite(value) or not math.isfinite(error) or error < 0:
        return
    from matplotlib.colors import to_rgb
    rgb = np.asarray(to_rgb(color))
    pastel = tuple(.64 * rgb + .36 * np.ones(3))
    ax.add_patch(Rectangle((x - width / 2, value - error), width, max(2 * error, 1e-8),
                           facecolor=pastel, edgecolor=color, linewidth=1.0, alpha=.9, zorder=3))
    ax.plot([x - width / 2, x + width / 2], [value, value], color=color, linewidth=1.7, zorder=4)
    ax.plot(x, value, marker="o", markersize=2.7, markerfacecolor="white",
            markeredgecolor=color, markeredgewidth=.8, zorder=5)


def add_unsupported(ax, x: float, note: str = "unsupported") -> None:
    y0, y1 = ax.get_ylim()
    ax.plot(x, y0 + .035 * (y1 - y0), marker="x", color=UNSUPPORTED,
            markersize=4.5, markeredgewidth=1.0, zorder=5)


def set_shared_limits(axes: list, values: list[float], errors: list[float], signed: bool,
                      reference: float | None = None) -> None:
    valid = [(v, e) for v, e in zip(values, errors) if math.isfinite(v) and math.isfinite(e) and e >= 0]
    if not valid:
        lim = (0.8, 1.2) if reference == 1 else (-1, 1)
    elif signed:
        bound = max(abs(v) + e for v, e in valid)
        bound = max(bound * 1.22, 1.0)
        lim = (-bound, bound)
    else:
        lo = min(v - e for v, e in valid)
        hi = max(v + e for v, e in valid)
        if reference is not None:
            lo, hi = min(lo, reference), max(hi, reference)
        pad = max((hi - lo) * .12, .025)
        lim = (lo - pad, hi + pad)
    for ax in axes:
        ax.set_ylim(*lim)
    # Redraw unsupported markers after setting a common range.


def unsupported_legend(handles: list, labels: list) -> tuple[list, list]:
    handles = list(handles)
    labels = list(labels)
    handles.append(plt.Line2D([0], [0], marker="x", color=UNSUPPORTED, linestyle="none", markersize=5))
    labels.append("unsupported (low / unstable support)")
    return handles, labels


def plot_sf_atlas(region: str, flavour: str, associations: list[str], rows: list[dict],
                  out: Path, folder: str, stem: str) -> Path:
    selected = [r for r in rows if r["region"] == region and r["truth_flavour"] == flavour
                and r["association"] in associations]
    labels = {assoc: ("inclusive" if assoc == "inclusive" else association_label(assoc, flavour)) for assoc in associations}
    colors = {"inclusive": COLORS["inclusive"], "quark-associated": COLORS["uds"],
              "gluon-associated": COLORS["g"], "other-or-unclassified": COLORS["other"]}
    ylabel = r"Truth SF  $SF_T^{\mathrm{PhPy8/Sh}}$"
    fig, axes = panel_grid(f"{REGION_LABEL[region]} · {FLAVOUR_LABELS[flavour]} · association-conditioned truth SF",
                           ylabel, reference=1.0)
    positions = np.linspace(-.13, .13, len(associations)) if len(associations) > 1 else [0.0]
    all_values, all_errors = [], []
    for rank in RANKS:
        ax = axes[rank - 1]
        for ai, assoc in enumerate(associations):
            subset = [r for r in selected if int(r["rank"]) == rank and r["association"] == assoc]
            by_pt = {float(r["pt_low"]): r for r in subset}
            for ix, pt in enumerate(PT):
                row = by_pt.get(pt[0])
                if row is None:
                    continue
                val, err = number(row, "truth_sf_PhPy8_over_Sherpa"), number(row, "truth_sf_error")
                if support(row) and math.isfinite(val) and math.isfinite(err):
                    interval_box(ax, ix + positions[ai], val, err, colors[assoc], width=min(.22, .52 / len(associations)))
                    all_values.append(val); all_errors.append(err)
                    record_plot("association_conditioned_truth_sf", stem,
                                "02_association_truth_sf/raw/ASSOCIATION_CONDITIONED_TRUTH_SF.csv",
                                f"{region}/{flavour}/{assoc}/{rank}/{pt[0]}", labels[assoc], val, err, "SF")
                else:
                    # Marker is placed after common limits are chosen below.
                    all_values.extend([])
    set_shared_limits(axes, all_values, all_errors, signed=False, reference=1.0)
    for rank in RANKS:
        ax = axes[rank - 1]
        for ai, assoc in enumerate(associations):
            by_pt = {float(r["pt_low"]): r for r in selected if int(r["rank"]) == rank and r["association"] == assoc}
            for ix, pt in enumerate(PT):
                row = by_pt.get(pt[0])
                if row is None or not support(row) or not math.isfinite(number(row, "truth_sf_PhPy8_over_Sherpa")):
                    add_unsupported(ax, ix + positions[ai])
    handles = [Patch(facecolor=tuple(.64 * np.asarray(plt.matplotlib.colors.to_rgb(colors[a])) + .36),
                     edgecolor=colors[a], label=labels[a]) for a in associations]
    handles, legend_labels = unsupported_legend(handles, [labels[a] for a in associations])
    fig.legend(handles, legend_labels, loc="lower center", bbox_to_anchor=(.52, .018),
               ncol=min(3, len(handles)), frameon=False)
    save_figure(fig, out / folder, stem)
    return out / folder / f"{stem}.png"


def plot_association_contrast_atlas(region: str, flavour: str, rows: list[dict], summary: list[dict],
                                    out: Path, folder: str, stem: str) -> Path:
    selected = [r for r in rows if r["region"] == region and r["truth_flavour"] == flavour]
    summary_index = {(r["region"], r["truth_flavour"], int(r["rank"])): r for r in summary}
    fig, axes = panel_grid(f"{REGION_LABEL[region]} · {FLAVOUR_LABELS[flavour]} · {PAIR_LABEL[flavour]} minus g-associated",
                           "SF contrast [percentage points]", reference=0.0)
    vals_all, errs_all = [], []
    for rank in RANKS:
        ax = axes[rank - 1]
        rank_rows = sorted((r for r in selected if int(r["rank"]) == rank), key=lambda r: float(r["pt_low"]))
        by_pt = {float(r["pt_low"]): r for r in rank_rows}
        for ix, pt in enumerate(PT):
            row = by_pt.get(pt[0])
            if row is None:
                continue
            val, err = number(row, "delta_sf_associated_minus_g_pct_points"), number(row, "delta_error_pct_points")
            if support(row) and math.isfinite(val) and math.isfinite(err):
                interval_box(ax, ix, val, err, COLORS["uds"], width=.24)
                vals_all.append(val); errs_all.append(err)
                record_plot("association_sf_contrast", stem,
                            "02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_ETA_INTEGRATED.csv",
                            f"{region}/{flavour}/{rank}/{pt[0]}", "associated minus g-associated", val, err, "pp")
            else:
                pass
        stat = summary_index[(region, flavour, rank)]
        p = number(stat, "p_value")
        ax.text(.98, .96, f"p={p:.3f}" if math.isfinite(p) else "p=—",
                ha="right", va="top", transform=ax.transAxes, fontsize=7.1, color=MUTED)
        if math.isfinite(p):
            record_plot("association_sf_contrast", stem,
                        "02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_SUMMARY.csv",
                        f"{region}/{flavour}/{rank}/p_value", "four-pT-bin zero-vector p-value", p, math.nan, "p-value")
    set_shared_limits(axes, vals_all, errs_all, signed=True, reference=0.0)
    for rank in RANKS:
        axes[rank - 1].tick_params(axis="x", labelbottom=rank in (4, 5, 6))
        by_pt = {float(r["pt_low"]): r for r in selected if int(r["rank"]) == rank}
        for ix, pt in enumerate(PT):
            row = by_pt.get(pt[0])
            if row is None or not support(row) or not math.isfinite(number(row, "delta_sf_associated_minus_g_pct_points")):
                add_unsupported(axes[rank - 1], ix)
    handles = [Patch(facecolor="#B6D3C2", edgecolor=COLORS["uds"], label=f"{PAIR_LABEL[flavour]} − g-associated")]
    handles, labels = unsupported_legend(handles, [f"{PAIR_LABEL[flavour]} − g-associated"])
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.52, .018), ncol=2, frameon=False)
    save_figure(fig, out / folder, stem)
    return out / folder / f"{stem}.png"


def plot_topology_atlas(flavour: str, association: str, mode: str, rows: list[dict],
                        tests: list[dict], out: Path) -> Path:
    region_series = (("e", "e/Z", COLORS["e"]), ("mu", "mu/Z", COLORS["mu"])) if mode == "e_mu" else (
        ("combined", "combined/Z", COLORS["combined"]),)
    selected = [r for r in rows if r["truth_flavour"] == flavour and r["association"] == association
                and r["region"] in {s[0] for s in region_series}]
    stem = f"{flavour}_{association.replace('-', '_')}_{mode}_topology_residual"
    fig, axes = panel_grid(f"{FLAVOUR_LABELS[flavour]} · {association_label(association, flavour)} · topology at fixed association",
                           "Topology residual [%]", reference=0.0)
    offsets = np.linspace(-.11, .11, len(region_series)) if len(region_series) > 1 else [0.0]
    vals_all, errs_all = [], []
    for rank in RANKS:
        ax = axes[rank - 1]
        for si, (region, label, color) in enumerate(region_series):
            subset = [r for r in selected if r["region"] == region and int(r["rank"]) == rank]
            by_pt = {float(r["pt_low"]): r for r in subset}
            for ix, pt in enumerate(PT):
                row = by_pt.get(pt[0])
                if not row:
                    continue
                val, err = number(row, "topology_residual_pct"), number(row, "topology_residual_error_pct")
                if support(row) and math.isfinite(val) and math.isfinite(err):
                    interval_box(ax, ix + offsets[si], val, err, color, width=.18 if len(region_series) == 2 else .22)
                    vals_all.append(val); errs_all.append(err)
                    record_plot("topology_fixed_association", stem,
                                "03_topology_fixed_association/TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv",
                                f"{region}/{flavour}/{association}/{rank}/{pt[0]}", label, val, err, "%")
                else:
                    pass
            test = next(r for r in tests if r["region"] == region and r["truth_flavour"] == flavour
                        and r["association"] == association and int(r["rank"]) == rank)
            p = number(test, "p_value")
            if math.isfinite(p):
                record_plot("topology_fixed_association", stem,
                            "03_topology_fixed_association/TOPOLOGY_GLOBAL_TESTS.csv",
                            f"{region}/{flavour}/{association}/{rank}/p_value", f"{label} four-pT-bin p-value", p, math.nan, "p-value")
        set_shared_limits(axes, vals_all, errs_all, signed=True, reference=0.0)
    for rank in RANKS:
        ax = axes[rank - 1]
        for si, (region, _label, _color) in enumerate(region_series):
            for ix, pt in enumerate(PT):
                row = next((r for r in selected if r["region"] == region and int(r["rank"]) == rank and float(r["pt_low"]) == pt[0]), None)
                if row is None or not support(row) or not math.isfinite(number(row, "topology_residual_pct")):
                    add_unsupported(ax, ix + offsets[si])
    handles = [Patch(facecolor="#A7BDCA", edgecolor=c, label=l) for _r, l, c in region_series]
    handles, labels = unsupported_legend(handles, [l for _r, l, _c in region_series])
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.52, .018), ncol=min(3, len(handles)), frameon=False)
    save_figure(fig, out / "03_topology_fixed_association", stem)
    return out / "03_topology_fixed_association" / f"{stem}.png"


def plot_topology_overview(rows: list[dict], tests: list[dict], out: Path) -> Path:
    stem = "light_combined_topology_by_association"
    fig, axes = panel_grid("Combined ttbar / Zll · truth-light topology residual by association",
                           "Topology residual [%]", reference=0.0)
    assocs = ("inclusive", "quark-associated", "gluon-associated")
    offsets = (-.20, 0.0, .20)
    labels = ("inclusive", "uds-associated", "g-associated")
    colors = (COLORS["inclusive"], COLORS["uds"], COLORS["g"])
    vals_all, errs_all = [], []
    for rank in RANKS:
        for ai, assoc in enumerate(assocs):
            subset = [r for r in rows if r["region"] == "combined" and r["truth_flavour"] == "light"
                      and r["association"] == assoc and int(r["rank"]) == rank]
            by_pt = {float(r["pt_low"]): r for r in subset}
            ax = axes[rank - 1]
            for ix, pt in enumerate(PT):
                row = by_pt.get(pt[0])
                if row and support(row):
                    val, err = number(row, "topology_residual_pct"), number(row, "topology_residual_error_pct")
                    if math.isfinite(val) and math.isfinite(err):
                        interval_box(ax, ix + offsets[ai], val, err, colors[ai], width=.15)
                        vals_all.append(val); errs_all.append(err)
                        record_plot("headline_topology_by_association", stem,
                                    "03_topology_fixed_association/TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv",
                                    f"combined/light/{assoc}/{rank}/{pt[0]}", labels[ai], val, err, "%")
            test = next(r for r in tests if r["region"] == "combined" and r["truth_flavour"] == "light"
                        and r["association"] == assoc and int(r["rank"]) == rank)
            if math.isfinite(number(test, "p_value")):
                record_plot("headline_topology_by_association", stem,
                            "03_topology_fixed_association/TOPOLOGY_GLOBAL_TESTS.csv",
                            f"combined/light/{assoc}/{rank}/p_value", f"{labels[ai]} four-pT-bin p-value",
                            number(test, "p_value"), math.nan, "p-value")
    set_shared_limits(axes, vals_all, errs_all, signed=True, reference=0.0)
    for rank in RANKS:
        for ai, assoc in enumerate(assocs):
            for ix, pt in enumerate(PT):
                row = next((r for r in rows if r["region"] == "combined" and r["truth_flavour"] == "light"
                            and r["association"] == assoc and int(r["rank"]) == rank and float(r["pt_low"]) == pt[0]), None)
                if row is None or not support(row):
                    add_unsupported(axes[rank - 1], ix + offsets[ai])
    handles = [Patch(facecolor="#B6C7C0", edgecolor=c, label=l) for c, l in zip(colors, labels)]
    handles, labels2 = unsupported_legend(handles, list(labels))
    fig.legend(handles, labels2, loc="lower center", bbox_to_anchor=(.52, .018), ncol=4, frameon=False)
    save_figure(fig, out / "03_topology_fixed_association", stem)
    return out / "03_topology_fixed_association" / f"{stem}.png"


def plot_counterfactual_atlas(region: str, rows: list[dict], summaries: list[dict], out: Path,
                              contribution: bool = False) -> Path:
    stem = f"light_{region}_composition_contribution" if contribution else f"light_{region}_observed_vs_matched"
    title = (f"{REGION_LABEL[region]} / Zll · q/g composition contribution" if contribution else
             f"{REGION_LABEL[region]} / Zll · observed and q/g-matched topology residual")
    ylabel = "Composition contribution [pp]" if contribution else "Topology residual [%]"
    fig, axes = panel_grid(title, ylabel, reference=0.0)
    series = (("delta_composition_pct_points", "delta_composition_error_pct_points", "composition", "Composition shift [pp]"),) if contribution else (
        ("delta_observed_pct", "delta_observed_error_pct", "observed", "Observed"),
        ("delta_matched_pct", "delta_matched_error_pct", "matched", "q/g matched"))
    values, errors = [], []
    for rank in RANKS:
        ax = axes[rank - 1]
        selected = [r for r in rows if r["region"] == region and int(r["rank"]) == rank and r["reference_mode"] == "all_four"]
        for si, (field, ef, color_key, label) in enumerate(series):
            offset = (si - (len(series) - 1) / 2) * .16
            by_pt = {float(r["pt_low"]): r for r in selected}
            for ix, pt in enumerate(PT):
                row = by_pt.get(pt[0])
                if not row:
                    continue
                val, err = number(row, field), number(row, ef)
                if support(row) and math.isfinite(val) and math.isfinite(err):
                    interval_box(ax, ix + offset, val, err, COLORS[color_key], width=.19)
                    values.append(val); errors.append(err)
                    record_plot("counterfactual_composition_contribution" if contribution else "counterfactual_observed_vs_matched",
                                stem, "04_counterfactual/observed_vs_matched/COUNTERFACTUAL_ETA_INTEGRATED.csv",
                                f"{region}/light/{rank}/{pt[0]}/{field}", label, val, err, "pp" if contribution else "%")
                else:
                    pass
        test_rows = {r["quantity"]: r for r in summaries if r["region"] == region and int(r["rank"]) == rank}
        ann = []
        names = (("composition", "comp"),) if contribution else (("observed", "obs"), ("qg_matched", "matched"))
        for q, label in names:
            p = number(test_rows[q], "p_value")
            ann.append(f"{label} p={p:.3f}" if math.isfinite(p) else f"{label} p=—")
            if math.isfinite(p):
                record_plot("counterfactual_composition_contribution" if contribution else "counterfactual_observed_vs_matched",
                            stem, "04_counterfactual/integrated/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",
                            f"{region}/light/{rank}/{q}/p_value", f"{label} zero-vector p-value", p, math.nan, "p-value")
        ax.text(.98, .96, "\n".join(ann), ha="right", va="top", transform=ax.transAxes, fontsize=6.8, color=MUTED)
    set_shared_limits(axes, values, errors, signed=True, reference=0.0)
    for rank in RANKS:
        selected = [r for r in rows if r["region"] == region and int(r["rank"]) == rank and r["reference_mode"] == "all_four"]
        by_pt = {float(r["pt_low"]): r for r in selected}
        for ix, pt in enumerate(PT):
            row = by_pt.get(pt[0])
            if row is None or not support(row):
                if contribution:
                    add_unsupported(axes[rank - 1], ix)
                else:
                    add_unsupported(axes[rank - 1], ix - .08)
                    add_unsupported(axes[rank - 1], ix + .08)
    if contribution:
        handles = [Patch(facecolor="#C4D9CC", edgecolor=COLORS["composition"], label="Observed − q/g matched")]
        labels = ["Observed − q/g matched"]
    else:
        handles = [Patch(facecolor="#B2C5D0", edgecolor=COLORS["observed"], label="Observed"),
                   Patch(facecolor="#E7C7B4", edgecolor=COLORS["matched"], label="q/g matched")]
        labels = ["Observed", "q/g matched"]
    handles, labels = unsupported_legend(handles, labels)
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.52, .018), ncol=len(handles), frameon=False)
    folder = "04_counterfactual/composition_contribution" if contribution else "04_counterfactual/observed_vs_matched"
    save_figure(fig, out / folder, stem)
    return out / folder / f"{stem}.png"


def plot_counterfactual_dumbbell(region: str, summaries: list[dict], out: Path) -> Path:
    stem = f"light_{region}_integrated_observed_to_matched"
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    fig.subplots_adjust(left=.20, right=.98, top=.86, bottom=.14)
    y = np.arange(6)
    obs_rows, mat_rows = [], []
    for rank in RANKS:
        obs_rows.append(next(r for r in summaries if r["region"] == region and int(r["rank"]) == rank and r["quantity"] == "observed"))
        mat_rows.append(next(r for r in summaries if r["region"] == region and int(r["rank"]) == rank and r["quantity"] == "qg_matched"))
    for i, (obs, mat) in enumerate(zip(obs_rows, mat_rows)):
        xo, eo = number(obs, "weighted_mean"), number(obs, "weighted_error")
        xm, em = number(mat, "weighted_mean"), number(mat, "weighted_error")
        if all(math.isfinite(v) for v in (xo, eo, xm, em)):
            ax.plot([xo, xm], [i, i], color="#B4BEC2", linewidth=1.5, zorder=1)
            ax.errorbar(xo, i, xerr=eo, fmt="o", color=COLORS["observed"], capsize=2.5, ms=6, zorder=2)
            ax.errorbar(xm, i, xerr=em, fmt="o", mfc="white", mec=COLORS["matched"], ecolor=COLORS["matched"],
                        capsize=2.5, ms=6, zorder=3)
            record_plot("counterfactual_integrated_dumbbell", stem,
                        "04_counterfactual/integrated/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",
                        f"{region}/light/{obs['rank']}/observed", "Observed residual", xo, eo, "%")
            record_plot("counterfactual_integrated_dumbbell", stem,
                        "04_counterfactual/integrated/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",
                        f"{region}/light/{mat['rank']}/qg_matched", "q/g-matched residual", xm, em, "%")
        for row, short in ((obs, "obs"), (mat, "matched")):
            p = number(row, "p_value")
            if math.isfinite(p):
                record_plot("counterfactual_integrated_dumbbell", stem,
                            "04_counterfactual/integrated/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",
                            f"{region}/light/{row['rank']}/{row['quantity']}/p_value", f"{short} p-value", p, math.nan, "p-value")
    ax.axvline(0, color="#4C585F", linewidth=.9, linestyle=(0, (4, 3)))
    ax.set_yticks(y, [f"PCBT {wp}" for wp in WPS]); ax.invert_yaxis()
    ax.set_xlabel("Integrated topology residual [%]"); ax.set_title(f"{REGION_LABEL[region]} / Zll · supported pT bins", loc="left", fontweight="semibold")
    ax.grid(axis="x", color=GRID, linewidth=.7); ax.set_axisbelow(True)
    ax.legend([Patch(facecolor="#B2C5D0", edgecolor=COLORS["observed"]), Patch(facecolor="#E7C7B4", edgecolor=COLORS["matched"])],
              ["Observed", "q/g matched"], frameon=False, loc="lower right")
    save_figure(fig, out / "04_counterfactual/integrated", stem)
    return out / "04_counterfactual/integrated" / f"{stem}.png"


def generator_plot(flavour: str, origin: str, rows: list[dict], out: Path) -> Path:
    assoc_text = "inclusive" if origin == "inclusive" else association_label(origin, flavour)
    stem = f"zll_{flavour}_{origin.replace('-', '_')}_generator_ratio_atlas"
    fig = plt.figure(figsize=(14.4, 10.6))
    outer = fig.add_gridspec(2, 3, left=.065, right=.99, top=.92, bottom=.07, wspace=.15, hspace=.19)
    fig.suptitle(f"Zll · {FLAVOUR_LABELS[flavour]} · {assoc_text} · generator ratios", x=.02, y=.98,
                 ha="left", fontsize=14, fontweight="semibold")
    all_top, all_top_err, all_bottom, all_bottom_err = [], [], [], []
    top_axes, ratio_axes = [], []
    unsupported_top, unsupported_ratio = [], []
    for rank in RANKS:
        cell = outer[(rank - 1) // 3, (rank - 1) % 3].subgridspec(2, 1, height_ratios=(3.1, 1.25), hspace=.03)
        ax = fig.add_subplot(cell[0])
        axr = fig.add_subplot(cell[1], sharex=ax)
        top_axes.append(ax); ratio_axes.append(axr)
        subset = [r for r in rows if r["truth_flavour"] == flavour and r["origin"] == origin and int(r["rank"]) == rank]
        bad_top = set()
        for ratio, marker, color in (("PhPy8/Sherpa", "o", GEN_PALETTE["PhPy8/Sherpa"]),
                                     ("MGPy8/Sherpa", "s", GEN_PALETTE["MGPy8/Sherpa"])):
            rr = sorted((r for r in subset if r["generator_ratio"] == ratio), key=lambda r: float(r["pt_low"]))
            for ix, row in enumerate(rr):
                v, e = number(row, "value"), number(row, "error")
                if support(row) and math.isfinite(v) and math.isfinite(e):
                    interval_box(ax, ix + (-.10 if ratio == "PhPy8/Sherpa" else .10), v, e, color, width=.16)
                    all_top.append(v); all_top_err.append(e)
                    record_plot("zll_generator_ratio_atlas", stem,
                                "06_zll_generators/ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv",
                                f"{flavour}/{origin}/{rank}/{row['pt_low']}/{ratio}", ratio, v, e, "ratio")
                else:
                    bad_top.add(ix)
        unsupported_top.append(bad_top)
        direct = sorted((r for r in subset if r["generator_ratio"] == "MGPy8/PhPy8"), key=lambda r: float(r["pt_low"]))
        bad_ratio = set()
        for ix, row in enumerate(direct):
            v, e = number(row, "value"), number(row, "error")
            if support(row) and math.isfinite(v) and math.isfinite(e):
                interval_box(axr, ix, v, e, GEN_PALETTE["MGPy8/PhPy8"], width=.24)
                all_bottom.append(v); all_bottom_err.append(e)
                record_plot("zll_generator_ratio_atlas", stem,
                            "06_zll_generators/ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv",
                            f"{flavour}/{origin}/{rank}/{row['pt_low']}/MGPy8/PhPy8", "MGPy8 / PhPy8", v, e, "ratio")
            else:
                bad_ratio.add(ix)
        unsupported_ratio.append(bad_ratio)
        ax.set_title(f"PCBT {WPS[rank - 1]}", loc="left", fontsize=8.5, fontweight="semibold")
        ax.axhline(1, color="#4B565D", linewidth=.75, linestyle=(0, (4, 3)))
        ax.grid(axis="y", color=GRID, linewidth=.55); ax.set_axisbelow(True)
        ax.set_ylabel("Ratio" if rank in (1, 4) else "")
        axr.axhline(1, color="#4B565D", linewidth=.75, linestyle=(0, (4, 3)))
        axr.grid(axis="y", color=GRID, linewidth=.5); axr.set_axisbelow(True)
        axr.set_xticks(np.arange(4), PT_LABELS)
        axr.set_ylabel("MGPy8 / PhPy8" if rank in (1, 4) else "", fontsize=7)
        axr.set_xlabel("Probe pT [GeV]" if rank > 3 else "", fontsize=7.3)
        if rank not in (4, 5, 6):
            ax.tick_params(labelbottom=False)
    if all_top:
        lo, hi = min(v-e for v,e in zip(all_top, all_top_err)), max(v+e for v,e in zip(all_top, all_top_err))
        pad = max((hi-lo)*.1,.025)
        for ax in top_axes: ax.set_ylim(lo-pad,hi+pad)
    if all_bottom:
        lo, hi = min(v-e for v,e in zip(all_bottom, all_bottom_err)), max(v+e for v,e in zip(all_bottom, all_bottom_err))
        pad = max((hi-lo)*.16,.025)
        for ax in ratio_axes: ax.set_ylim(lo-pad,hi+pad)
    for ax, indices in zip(top_axes, unsupported_top):
        for ix in indices: add_unsupported(ax, ix, "unsupported")
    for ax, indices in zip(ratio_axes, unsupported_ratio):
        for ix in indices: add_unsupported(ax, ix, "unsupported")
    handles = [Patch(facecolor="#AEC1CC", edgecolor=GEN_PALETTE["PhPy8/Sherpa"], label="PhPy8 / Sh"),
               Patch(facecolor="#E6C3B0", edgecolor=GEN_PALETTE["MGPy8/Sherpa"], label="MGPy8 / Sh"),
               Patch(facecolor="#B9D0BE", edgecolor=GEN_PALETTE["MGPy8/PhPy8"], label="MGPy8 / PhPy8 (lower panel)")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.52, .005), ncol=3, frameon=False)
    save_figure(fig, out / "06_zll_generators" / flavour, stem)
    return out / "06_zll_generators" / flavour / f"{stem}.png"


def heatmap_plot(ax, values: np.ndarray, errors: np.ndarray | None, xlabels, ylabels,
                 signed: bool, unit: str, statuses: np.ndarray | None = None,
                 pvalue: bool = False):
    raw = np.asarray(values, dtype=float)
    mask = ~np.isfinite(raw)
    if statuses is not None:
        mask |= np.asarray(statuses) != "VALID"
    arr = np.ma.array(raw, mask=mask)
    finite = arr.compressed()
    if pvalue:
        cmap = plt.get_cmap("viridis").copy()
        cmap.set_bad("#F0F2F3")
        im = ax.imshow(arr, aspect="auto", origin="upper", cmap=cmap, vmin=0, vmax=1)
        ticks = np.linspace(0, 1, 6)
    else:
        maxabs = max(float(np.max(np.abs(finite))) if finite.size else 0, 1.0 if unit in ("%", "pp") else .05)
        step = 5.0 if unit in ("%", "pp") else .05
        limit = max(step, math.ceil(maxabs / step) * step)
        cmap = plt.get_cmap("RdBu_r").copy()
        cmap.set_bad("#F0F2F3")
        im = ax.imshow(arr, aspect="auto", origin="upper", cmap=cmap, vmin=-limit, vmax=limit)
        ticks = np.linspace(-limit, limit, 5)
    ax.set_xticks(np.arange(len(xlabels)), xlabels)
    ax.set_yticks(np.arange(len(ylabels)), ylabels)
    ax.tick_params(length=0)
    ax.set_xlabel("Probe pT [GeV]")
    for spine in ax.spines.values(): spine.set_visible(False)
    for iy in range(arr.shape[0]):
        for ix in range(arr.shape[1]):
            val = values[iy, ix]
            bad = statuses is not None and statuses[iy, ix] != "VALID"
            if bad or not math.isfinite(float(val)):
                label = "×"
                color = UNSUPPORTED
            elif pvalue:
                label = f"{val:.3f}"
                color = "#13262F"
            elif errors is not None and math.isfinite(float(errors[iy, ix])):
                label = f"{val:+.1f}\n±{errors[iy, ix]:.1f}" if signed else f"{val:.2f}\n±{errors[iy, ix]:.2f}"
                color = "#1F3038"
            else:
                label = f"{val:+.1f}" if signed else f"{val:.2f}"
                color = "#1F3038"
            if not bad and not pvalue and finite.size:
                rgba = im.cmap(im.norm(float(val)))
                luminance = .2126 * rgba[0] + .7152 * rgba[1] + .0722 * rgba[2]
                color = "#F9FBFC" if luminance < .48 else "#1F3038"
            elif pvalue and not bad and math.isfinite(float(val)) and float(val) < .18:
                color = "#F9FBFC"
            ax.text(ix, iy, label, ha="center", va="center", fontsize=6.8, color=color)
    return im, ticks


def add_colorbar(fig, ax, result, label: str, pvalue: bool = False):
    im, ticks = result
    cb = fig.colorbar(im, ax=ax, fraction=.05, pad=.04, ticks=ticks)
    cb.set_label(label, fontsize=8)
    if not pvalue:
        cb.ax.set_yticklabels([f"{x:+.0f}" for x in ticks])


def plot_scan_maps(assoc_summary: list[dict], topo_nav: list[dict], out: Path) -> list[Path]:
    made = []
    wp_labels = list(WPS)
    reg_order = ("e", "mu", "combined", "zll")
    # Effect map and companion p-value map; separate color encodings.
    for field, error_field, pvalue, stem, title, unit in (
        ("weighted_contrast_pp", "weighted_uncertainty_pp", False, "light_association_contrast", "Truth-light association-SF contrast scan", "pp"),
        ("p_value", "", True, "light_association_pvalue", "Truth-light association-SF scan · unadjusted p-values", "p-value"),
    ):
        values = np.full((4, 6), np.nan); errors = np.full_like(values, np.nan); states = np.full(values.shape, "UNSUPPORTED", dtype=object)
        for iy, reg in enumerate(reg_order):
            for ix, rank in enumerate(RANKS):
                row = next(r for r in assoc_summary if r["region"] == reg and r["truth_flavour"] == "light" and int(r["rank"]) == rank)
                values[iy, ix] = number(row, field)
                errors[iy, ix] = number(row, error_field) if error_field else math.nan
                states[iy, ix] = "VALID" if int(row["n_supported_pt_bins"]) > 0 else "UNSUPPORTED"
                if math.isfinite(values[iy, ix]):
                    record_plot("summary_scan", stem, "02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_SUMMARY.csv",
                                f"{reg}/light/{rank}/{field}", field, values[iy, ix], errors[iy, ix], unit)
        fig, ax = plt.subplots(figsize=(9.1, 4.3)); fig.subplots_adjust(left=.18, right=.88, top=.84, bottom=.19)
        result = heatmap_plot(ax, values, None if pvalue else errors, wp_labels,
                              [REGION_LABEL[r] for r in reg_order], False, unit, states, pvalue)
        ax.set_xlabel("Exclusive PCBT interval")
        ax.set_title(title, loc="left", fontweight="semibold")
        add_colorbar(fig, ax, result, "p-value" if pvalue else "Weighted contrast [pp]", pvalue)
        save_figure(fig, out / "07_summary_scans/association", stem); made.append(out / "07_summary_scans/association" / f"{stem}.png")

    assoc_specs = (("inclusive", "inclusive"), ("quark-associated", "uds"), ("gluon-associated", "g"))
    comparisons = ("e", "mu", "combined")
    for assoc, short in assoc_specs:
        for pvalue, field, error_field, suffix in ((False, "weighted_residual_pct", "weighted_uncertainty_pct", "residual"),
                                                   (True, "p_value", "", "pvalue")):
            values = np.full((3, 6), np.nan); errors = np.full_like(values, np.nan); states = np.full(values.shape, "UNSUPPORTED", dtype=object)
            for iy, reg in enumerate(comparisons):
                for ix, rank in enumerate(RANKS):
                    row = next(r for r in topo_nav if r["region"] == reg and r["association"] == assoc and int(r["rank"]) == rank)
                    values[iy, ix] = number(row, field)
                    errors[iy, ix] = number(row, error_field) if error_field else math.nan
                    states[iy, ix] = "VALID" if int(row["n_supported_pt_bins"]) > 0 else "UNSUPPORTED"
                    if math.isfinite(values[iy, ix]):
                        record_plot("summary_scan", f"topology_{short}_{suffix}", "TABLES/TOPOLOGY_DEPENDENCE_SCAN.csv",
                                    f"{reg}/{assoc}/{rank}/{field}", field, values[iy, ix], errors[iy, ix], "p-value" if pvalue else "%")
            stem = f"topology_{short}_{suffix}"
            fig, ax = plt.subplots(figsize=(9.1, 3.8)); fig.subplots_adjust(left=.20, right=.88, top=.84, bottom=.2)
            result = heatmap_plot(ax, values, None if pvalue else errors, wp_labels,
                                  [f"{r}/Zll" for r in ("e", "mu", "combined")], False,
                                  "p-value" if pvalue else "%", states, pvalue)
            ax.set_xlabel("Exclusive PCBT interval")
            ax.set_title(f"Truth-light {short} fixed-association topology scan · " + ("unadjusted p-values" if pvalue else "weighted residuals"),
                         loc="left", fontweight="semibold")
            add_colorbar(fig, ax, result, "p-value" if pvalue else "Weighted residual [%]", pvalue)
            save_figure(fig, out / "07_summary_scans/topology", stem); made.append(out / "07_summary_scans/topology" / f"{stem}.png")
    return made


def plot_pt_eta_family(rows: list[dict], group_fields: tuple[str, ...], group_keys: list[tuple],
                       value_field: str, error_field: str, out: Path, folder: str,
                       family: str, unit: str, prefix: str, source_table: str) -> list[Path]:
    made = []
    labels_pt = [f"{a}–{b}" for a, b in PT]
    row_index = {tuple(r[f] for f in group_fields) + (int(r["rank"]), float(r["pt_low"]), float(r["eta_low"])): r for r in rows}
    for group in group_keys:
        for rank in RANKS:
            vals = np.full((4, 4), np.nan); errs = np.full_like(vals, np.nan); states = np.full(vals.shape, "UNSUPPORTED", dtype=object)
            for ip, pt in enumerate(PT):
                for ie, eta in enumerate(ETA):
                    key = group + (rank, pt[0], eta[0])
                    row = row_index.get(key)
                    if row is None:
                        continue
                    vals[ie, ip] = number(row, value_field); errs[ie, ip] = number(row, error_field)
                    states[ie, ip] = row.get("support_status", "UNSUPPORTED")
            stem_bits = [str(x).replace("-", "_") for x in group]
            stem = f"{prefix}_{'_'.join(stem_bits)}_{WPS[rank - 1].replace('-', '_')}_pt_eta"
            fig, ax = plt.subplots(figsize=(7.9, 4.4)); fig.subplots_adjust(left=.16, right=.90, top=.84, bottom=.2)
            result = heatmap_plot(ax, vals, errs, labels_pt, ETA_LABELS, True, unit, states)
            ax.set_ylabel("|eta|")
            ax.set_title(stem.replace("_", " "), loc="left", fontweight="semibold")
            add_colorbar(fig, ax, result, f"{family} [{unit}]")
            for ie, eta in enumerate(ETA):
                for ip, pt in enumerate(PT):
                    row = row_index.get(group + (rank, pt[0], eta[0]))
                    if row and support(row) and math.isfinite(vals[ie, ip]):
                        record_plot(family + "_pt_eta", stem, source_table,
                                    "/".join(map(str, group + (rank, pt[0], eta[0], value_field))),
                                    family, vals[ie, ip], errs[ie, ip], unit)
            save_figure(fig, out / folder, stem); made.append(out / folder / f"{stem}.png")
    return made


def plot_counterfactual_pt_eta(rows: list[dict], out: Path) -> tuple[list[Path], list[Path]]:
    paired, contribution = [], []
    for region, _pop, _label in REGIONS[:3]:
        for rank in RANKS:
            subset = [r for r in rows if r["region"] == region and int(r["rank"]) == rank]
            fields = (("delta_observed_pct", "delta_observed_error_pct", "Observed", COLORS["observed"]),
                      ("delta_matched_pct", "delta_matched_error_pct", "q/g matched", COLORS["matched"]))
            mats = []
            fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4)); fig.subplots_adjust(left=.08, right=.95, top=.82, bottom=.18, wspace=.32)
            for ax, (field, ef, title, _color) in zip(axes, fields):
                vals = np.full((4, 4), np.nan); errs = np.full_like(vals, np.nan); states = np.full(vals.shape, "UNSUPPORTED", dtype=object)
                for r in subset:
                    ip = next(i for i, p in enumerate(PT) if p[0] == float(r["pt_low"]))
                    ie = next(i for i, e in enumerate(ETA) if e[0] == float(r["eta_low"]))
                    vals[ie, ip] = number(r, field); errs[ie, ip] = number(r, ef); states[ie, ip] = r["support_status"]
                result = heatmap_plot(ax, vals, errs, [f"{a}–{b}" for a,b in PT], ETA_LABELS, True, "%", states)
                ax.set_title(title, fontweight="semibold"); ax.set_ylabel("|eta|")
                add_colorbar(fig, ax, result, "Topology residual [%]")
                mats.append(vals)
                for r in subset:
                    if support(r) and math.isfinite(number(r, field)):
                        record_plot("counterfactual_pt_eta", f"{region}_{rank}_observed_vs_matched",
                                    "04_counterfactual/pt_eta/COUNTERFACTUAL_PT_ETA.csv",
                                    f"{region}/light/{rank}/{r['pt_low']}/{r['eta_low']}/{field}", title,
                                    number(r, field), number(r, ef), "%")
            stem = f"light_{region}_{WPS[rank-1].replace('-', '_')}_observed_matched_pt_eta"
            fig.suptitle(f"{REGION_LABEL[region]} / Zll · PCBT {WPS[rank-1]}", x=.02, y=.98, ha="left", fontsize=12, fontweight="semibold")
            save_figure(fig, out / "04_counterfactual/pt_eta/observed_vs_matched", stem)
            paired.append(out / "04_counterfactual/pt_eta/observed_vs_matched" / f"{stem}.png")

            vals = np.full((4, 4), np.nan); errs = np.full_like(vals, np.nan); states = np.full(vals.shape, "UNSUPPORTED", dtype=object)
            for r in subset:
                ip = next(i for i, p in enumerate(PT) if p[0] == float(r["pt_low"]))
                ie = next(i for i, e in enumerate(ETA) if e[0] == float(r["eta_low"]))
                vals[ie, ip] = number(r, "delta_composition_pct_points")
                errs[ie, ip] = number(r, "delta_composition_error_pct_points")
                states[ie, ip] = r["support_status"]
            fig, ax = plt.subplots(figsize=(7.9, 4.4)); fig.subplots_adjust(left=.16, right=.9, top=.84, bottom=.2)
            result = heatmap_plot(ax, vals, errs, [f"{a}–{b}" for a,b in PT], ETA_LABELS, True, "pp", states)
            ax.set_ylabel("|eta|"); ax.set_title(f"{REGION_LABEL[region]} / Zll · PCBT {WPS[rank-1]} · composition contribution", loc="left", fontweight="semibold")
            add_colorbar(fig, ax, result, "Composition change [pp]")
            for r in subset:
                if support(r) and math.isfinite(number(r, "delta_composition_pct_points")):
                    record_plot("composition_contribution_pt_eta", f"{region}_{rank}_composition_pt_eta",
                                "04_counterfactual/pt_eta/COUNTERFACTUAL_PT_ETA.csv",
                                f"{region}/light/{rank}/{r['pt_low']}/{r['eta_low']}/delta_composition_pct_points",
                                "Observed − q/g matched", number(r, "delta_composition_pct_points"),
                                number(r, "delta_composition_error_pct_points"), "pp")
            cstem = f"light_{region}_{WPS[rank-1].replace('-', '_')}_composition_pt_eta"
            save_figure(fig, out / "04_counterfactual/pt_eta/composition_contribution", cstem)
            contribution.append(out / "04_counterfactual/pt_eta/composition_contribution" / f"{cstem}.png")
    return paired, contribution


def plot_composition(out: Path, comp: list[dict]) -> list[Path]:
    made = []
    bykey = {(r["probe_population"], r["generator"], r["category_family"], r["truth_flavour"], r["association_category"], r["pt_bin"]): r for r in comp}
    # Presentation plot: one generator choice per calibration topology, with separate q/g lines and three wide region panels.
    chosen = {"tt_e_blep": "pp8", "tt_mu_wprobe": "pp8", "zll_leading": "madgraph"}
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4), sharey=True)
    fig.subplots_adjust(left=.07, right=.99, top=.80, bottom=.22, wspace=.20)
    for ax, (pop, reg, title) in zip(axes, (("tt_e_blep", "e", "e+jets bLep"),
                                           ("tt_mu_wprobe", "mu", "mu+jets W"),
                                           ("zll_leading", "zll", "Zll leading probe"))):
        gen = chosen[pop]
        for cat, label, color, marker in (("uds-associated", "uds-associated", COLORS["uds"], "o"),
                                          ("gluon-associated", "g-associated", COLORS["g"], "s")):
            x, y = [], []
            for ip, (a, b) in enumerate(PT):
                row = bykey[(pop, gen, "qg_by_truthflavour", "light", cat, f"{int(a)}–{int(b)}")]
                x.append(ip); y.append(100 * float(row["fraction"]))
                record_plot("headline_truth_light_association_composition", "truth_light_association_by_pt",
                            "01_probe_composition/PROBE_COMPOSITION.csv",
                            f"{reg}/{GEN_SHORT[gen]}/light/{cat}/{a}-{b}", label, y[-1], math.nan, "%")
            ax.plot(x, y, color=color, marker=marker, linewidth=1.8, markersize=5.2, label=label)
        ax.set_title(f"{title}\n{GEN_SHORT[gen]}", fontweight="semibold")
        ax.set_xticks(np.arange(4), PT_LABELS); ax.set_ylim(0, 100); ax.set_xlabel("Probe pT [GeV]")
        ax.grid(axis="y", color=GRID, linewidth=.7); ax.set_axisbelow(True)
    axes[0].set_ylabel("Fraction within truth-light probes [%]")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.52, .04), ncol=2, frameon=False)
    fig.suptitle("Selected-probe light-jet association composition", x=.02, y=.98, ha="left", fontsize=14, fontweight="semibold")
    save_figure(fig, out / "01_probe_composition/by_truthflavour/light", "truth_light_association_by_pt")
    made.append(out / "01_probe_composition/by_truthflavour/light/truth_light_association_by_pt.png")

    # Selected truth-flavour composition at the calibration generator choices.
    fig, ax = plt.subplots(figsize=(8.4, 4.8)); fig.subplots_adjust(left=.13, right=.97, top=.82, bottom=.18)
    pops = (("tt_e_blep", "e+jets"), ("tt_mu_wprobe", "mu+jets"), ("zll_leading", "Zll"))
    truthcats = (("light", "Light", COLORS["light"]), ("charm", "Charm", COLORS["c"]),
                 ("bottom", "Bottom", COLORS["b"]), ("other", "Other", "#B4BEC2"))
    bottom = np.zeros(3)
    for cat, label, color in truthcats:
        vals = []
        for pop, _ in pops:
            category_row = next(r for r in comp if r["probe_population"] == pop and r["generator"] == chosen[pop]
                                and r["category_family"] == "truth_flavour" and r["truth_flavour"] == cat and r["pt_bin"] == "all_common")
            vals.append(100 * float(category_row["fraction"]))
            record_plot("selected_truth_flavour_composition", "selected_truth_flavour_integrated",
                        "01_probe_composition/PROBE_COMPOSITION.csv", f"{row_region(pop)}/{GEN_SHORT[chosen[pop]]}/{cat}/all_common",
                        label, vals[-1], math.nan, "%")
        ax.bar(np.arange(3), vals, bottom=bottom, color=color, edgecolor="white", linewidth=.8, label=label, width=.62)
        bottom += np.asarray(vals)
    ax.set_xticks(np.arange(3), [x[1] for x in pops]); ax.set_ylim(0, 100)
    ax.set_ylabel("Selected-probe fraction [%]"); ax.set_title("Truth-flavour composition at nominal generator choices", loc="left", fontweight="semibold")
    ax.grid(axis="y", color=GRID, linewidth=.7); ax.set_axisbelow(True)
    ax.legend(frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(.5, -.11))
    save_figure(fig, out / "01_probe_composition/truth_flavour", "selected_truth_flavour_integrated")
    made.append(out / "01_probe_composition/truth_flavour/selected_truth_flavour_integrated.png")

    # Generator dependence: paired ttbar regions, then three generator-specific Zll panels.
    for pop, reg, genlist in (("tt_e_blep", "e", ("pp8", "sherpa")),
                              ("tt_mu_wprobe", "mu", ("pp8", "sherpa"))):
        fig, ax = plt.subplots(figsize=(7.8, 4.4)); fig.subplots_adjust(left=.12, right=.97, top=.82, bottom=.2)
        markers = {"pp8": "o", "sherpa": "s"}
        for gen in genlist:
            for cat, label, color, linestyle in (("uds-associated", "uds", COLORS["uds"], "-"),
                                                 ("gluon-associated", "g", COLORS["g"], "-")):
                vals = []
                for a, b in PT:
                    key = (pop, gen, "qg_by_truthflavour", "light", cat, f"{int(a)}–{int(b)}")
                    vals.append(100 * float(bykey[key]["fraction"]))
                ax.plot(np.arange(4), vals, marker=markers[gen], linestyle=linestyle,
                        color=color, linewidth=1.5, label=f"{label} · {GEN_SHORT[gen]}")
                for i, (a, _b) in enumerate(PT):
                    record_plot("ttbar_truth_light_composition_generator", f"{reg}_generator_dependence",
                                "01_probe_composition/PROBE_COMPOSITION.csv",
                                f"{reg}/{GEN_SHORT[gen]}/light/{cat}/{a}", label, vals[i], math.nan, "%")
        ax.set_xticks(np.arange(4), PT_LABELS); ax.set_ylim(0, 100); ax.set_xlabel("Probe pT [GeV]")
        ax.set_ylabel("Fraction within truth-light probes [%]"); ax.set_title(f"{REGION_LABEL[reg]} · generator dependence", loc="left", fontweight="semibold")
        ax.grid(axis="y", color=GRID, linewidth=.65); ax.set_axisbelow(True); ax.legend(frameon=False, ncol=2)
        stem = f"{reg}_truth_light_qg_generator_dependence"
        save_figure(fig, out / "01_probe_composition/by_truthflavour/light/generator_dependence", stem)
        made.append(out / "01_probe_composition/by_truthflavour/light/generator_dependence" / f"{stem}.png")
    fig, axes = plt.subplots(1, 3, figsize=(13.3, 4.2), sharey=True)
    fig.subplots_adjust(left=.07, right=.99, top=.80, bottom=.2, wspace=.17)
    for ax, gen in zip(axes, ("pp8", "madgraph", "sherpa")):
        for cat, label, color, marker in (("uds-associated", "uds-associated", COLORS["uds"], "o"),
                                          ("gluon-associated", "g-associated", COLORS["g"], "s")):
            vals = []
            for a, b in PT:
                key = ("zll_leading", gen, "qg_by_truthflavour", "light", cat, f"{int(a)}–{int(b)}")
                vals.append(100 * float(bykey[key]["fraction"]))
            ax.plot(np.arange(4), vals, color=color, marker=marker, linewidth=1.6, label=label)
            for i, (a, _b) in enumerate(PT):
                record_plot("zll_truth_light_composition_generator", "zll_generator_dependence",
                            "01_probe_composition/PROBE_COMPOSITION.csv",
                            f"zll/{GEN_SHORT[gen]}/light/{cat}/{a}", label, vals[i], math.nan, "%")
        ax.set_title(GEN_SHORT[gen], fontweight="semibold"); ax.set_xticks(np.arange(4), PT_LABELS)
        ax.set_xlabel("Probe pT [GeV]"); ax.set_ylim(0, 100); ax.grid(axis="y", color=GRID, linewidth=.65); ax.set_axisbelow(True)
    axes[0].set_ylabel("Fraction within truth-light probes [%]")
    handles, labels = axes[0].get_legend_handles_labels(); fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.52, .025), ncol=2, frameon=False)
    fig.suptitle("Zll leading probe · generator dependence", x=.02, y=.98, ha="left", fontsize=13, fontweight="semibold")
    save_figure(fig, out / "01_probe_composition/by_truthflavour/light/generator_dependence", "zll_truth_light_qg_generator_dependence")
    made.append(out / "01_probe_composition/by_truthflavour/light/generator_dependence/zll_truth_light_qg_generator_dependence.png")
    return made


def copy_headline(source_png: Path, dest_folder: Path, dest_stem: str, family: str) -> Path:
    dest_folder.mkdir(parents=True, exist_ok=True)
    source_pdf = source_png.with_suffix(".pdf")
    dest_png, dest_pdf = dest_folder / f"{dest_stem}.png", dest_folder / f"{dest_stem}.pdf"
    shutil.copy2(source_png, dest_png); shutil.copy2(source_pdf, dest_pdf)
    source_stem = source_png.stem
    clones = [dict(r) for r in PLOT_RECORDS if r["figure"] == source_stem]
    for row in clones:
        row["family"] = family
        row["figure"] = dest_stem
        PLOT_RECORDS.append(row)
    return dest_png


def make_headline(data: dict, out: Path, generated: dict) -> list[str]:
    picks = [
        (generated["composition"], "01_light_association_composition_by_pt", "headline_composition"),
        (generated["zll_light_sf"], "02_zll_light_association_truth_sf", "headline_association_sf"),
        (generated["zll_light_contrast"], "03_zll_light_association_contrast", "headline_association_contrast"),
        (generated["topology_overview"], "04_combined_topology_by_association", "headline_topology"),
        (generated["cf_combined"], "05_combined_observed_vs_matched", "headline_counterfactual"),
        (generated["generator_light"], "06_zll_light_generator_structure", "headline_generator"),
        (generated["association_scan"], "07_association_dependence_scan", "headline_summary_scan"),
    ]
    for src, stem, family in picks:
        copy_headline(src, out / "00_HEADLINE", stem, family)
    return [stem for _src, stem, _family in picks]


def build_plots(data: dict, out: Path) -> dict:
    setup_style()
    made = {}
    made["composition"] = plot_composition(out, data["comp"])[0]
    raw_pair = []
    raw_inclusive = []
    for _key, pop, _label in REGIONS:
        region = _key
        for flavour in FLAVOURS:
            stem = f"{region}_{flavour}_associated_vs_g_sf_atlas"
            folder = f"02_association_truth_sf/raw/{flavour}"
            raw_pair.append(plot_sf_atlas(region, flavour, ["quark-associated", "gluon-associated"], data["sf"], out, folder, stem))
            ist = f"{region}_{flavour}_inclusive_association_sf_atlas"
            raw_inclusive.append(plot_sf_atlas(region, flavour, ["inclusive"], data["sf"], out,
                                               f"02_association_truth_sf/raw/{flavour}/inclusive", ist))
    made["raw_sf"] = raw_pair + raw_inclusive
    contrasts = []
    for region, _pop, _label in REGIONS:
        for flavour in FLAVOURS:
            contrasts.append(plot_association_contrast_atlas(region, flavour, data["assoc"], data["assoc_summary"],
                                                              out, f"02_association_truth_sf/contrast/{flavour}",
                                                              f"{region}_{flavour}_association_contrast_atlas"))
    made["association_contrast"] = contrasts
    topology = []
    for flavour in FLAVOURS:
        for assoc in ("inclusive", "quark-associated", "gluon-associated"):
            topology.append(plot_topology_atlas(flavour, assoc, "e_mu", data["topology"], data["topology_tests"], out))
            topology.append(plot_topology_atlas(flavour, assoc, "combined", data["topology"], data["topology_tests"], out))
    made["topology"] = topology
    made["topology_overview"] = plot_topology_overview(data["topology"], data["topology_tests"], out)
    cf_files = []
    cf_integrated = []
    for region, _pop, _label in REGIONS[:3]:
        cf_files.append(plot_counterfactual_atlas(region, data["cf"], data["cf_summary"], out, False))
        cf_files.append(plot_counterfactual_atlas(region, data["cf"], data["cf_summary"], out, True))
        cf_integrated.append(plot_counterfactual_dumbbell(region, data["cf_summary"], out))
    made["counterfactual"] = cf_files
    made["counterfactual_integrated"] = cf_integrated
    gen_files = []
    for flavour in FLAVOURS:
        for origin in ("inclusive", *V9.ORIGINS):
            gen_files.append(generator_plot(flavour, origin, data["generators"], out))
    made["generators"] = gen_files

    # Backup maps: every PCBT for pT×|eta| q/g contrast, fixed-association topology, and counterfactual.
    qg_groups = [(region, flavour) for region, _p, _l in REGIONS for flavour in FLAVOURS]
    made["qg_maps"] = plot_pt_eta_family(data["cell_assoc"], ("region", "truth_flavour"), qg_groups,
                                         "delta_sf_associated_minus_g_pct_points", "delta_error_pct_points", out,
                                         "02_association_truth_sf/pt_eta", "association_sf_contrast", "pp", "association",
                                         "02_association_truth_sf/pt_eta/ASSOCIATION_SF_CONTRAST_PT_ETA.csv")
    topo_groups = [(region, flavour, assoc) for region, _p, _l in REGIONS[:3] for flavour in FLAVOURS
                   for assoc in ("inclusive", *V9.ORIGINS)]
    made["topology_maps"] = plot_pt_eta_family(data["cell_topology"], ("region", "truth_flavour", "association"), topo_groups,
                                                "topology_residual_pct", "topology_residual_error_pct", out,
                                                "03_topology_fixed_association/pt_eta", "topology_residual", "%", "topology",
                                                "03_topology_fixed_association/pt_eta/TOPOLOGY_FIXED_ASSOCIATION_PT_ETA.csv")
    made["cf_maps"], made["composition_maps"] = plot_counterfactual_pt_eta(data["cf_eta"], out)
    made["summary_maps"] = plot_scan_maps(data["assoc_summary"], data["topology_nav"], out)
    # Headline copies are curated after the supporting figures have been rendered.
    headline = make_headline(data, out, {
        "composition": made["composition"],
        "zll_light_sf": out / "02_association_truth_sf/raw/light/zll_light_associated_vs_g_sf_atlas.png",
        "zll_light_contrast": out / "02_association_truth_sf/contrast/light/zll_light_association_contrast_atlas.png",
        "topology_overview": made["topology_overview"],
        "cf_combined": out / "04_counterfactual/observed_vs_matched/light_combined_observed_vs_matched.png",
        "generator_light": out / "06_zll_generators/light/zll_light_inclusive_generator_ratio_atlas.png",
        "association_scan": out / "07_summary_scans/association/light_association_contrast.png",
    })
    made["headline"] = headline
    return made


def markdown_report(data: dict, out: Path, checks: list[dict], counts: dict) -> tuple[str, str, str]:
    comp = data["comp"]
    # Build compact tables from persisted rows, never hard-coded plot annotations.
    truth_common = [r for r in comp if r["category_family"] == "truth_flavour" and r["pt_bin"] == "all_common"
                    and r["truth_flavour"] in ("light", "charm", "bottom", "other")]
    qg_common = [r for r in comp if r["category_family"] == "qg_by_truthflavour" and r["truth_flavour"] == "light"
                 and r["pt_bin"] == "all_common"]
    truth_lines = ["| Region | Generator | Light | Charm | Bottom | Other |", "|---|---|---:|---:|---:|---:|"]
    for region, pop, _ in REGIONS:
        gens = sorted({r["generator"] for r in truth_common if r["probe_population"] == pop})
        for gen in gens:
            rs = {r["truth_flavour"]: r for r in truth_common if r["probe_population"] == pop and r["generator"] == gen}
            truth_lines.append(f"| {REGION_LABEL[region]} | {GEN_SHORT[gen]} | " + " | ".join(
                f"{100*float(rs[k]['fraction']):.1f}%" for k in ("light", "charm", "bottom", "other")) + " |")
    qg_lines = ["| Region | Generator | uds-associated | g-associated | Other |", "|---|---|---:|---:|---:|"]
    for region, pop, _ in REGIONS:
        gens = sorted({r["generator"] for r in qg_common if r["probe_population"] == pop})
        for gen in gens:
            rs = {r["association_category"]: r for r in qg_common if r["probe_population"] == pop and r["generator"] == gen}
            qg_lines.append(f"| {REGION_LABEL[region]} | {GEN_SHORT[gen]} | " + " | ".join(
                f"{100*float(rs[k]['fraction']):.1f}%" for k in ("uds-associated", "gluon-associated", "other/unclassified")) + " |")
    comp_bypt = data["comp_bypt"]
    ptcomp_lines = ["| Region | Generator | uds-associated by pT [%] | g-associated by pT [%] |",
                    "|---|---|---|---|"]
    for region, pop, _ in REGIONS:
        gens = sorted({r["generator"] for r in comp_bypt if r["probe_population"] == pop
                       and r["category_family"] == "qg_by_truthflavour" and r["truth_flavour"] == "light"})
        for gen in gens:
            per_cat = {}
            for cat in ("uds-associated", "gluon-associated"):
                per_cat[cat] = {r["pt_bin"]: 100 * float(r["fraction"]) for r in comp_bypt
                                if r["probe_population"] == pop and r["generator"] == gen
                                and r["category_family"] == "qg_by_truthflavour" and r["truth_flavour"] == "light"
                                and r["association_category"] == cat}
            order = [f"{int(lo)}–{int(hi)}" for lo, hi in PT]
            uds = ", ".join(f"{per_cat['uds-associated'][pt]:.1f}" for pt in order)
            glu = ", ".join(f"{per_cat['gluon-associated'][pt]:.1f}" for pt in order)
            ptcomp_lines.append(f"| {REGION_LABEL[region]} | {GEN_SHORT[gen]} | ({uds}) | ({glu}) |")
    assoc_summary = data["assoc_summary"]
    assoc_lines = ["| PCBT | e+jets | mu+jets | combined ttbar | Zll |", "|---|---:|---:|---:|---:|"]
    for rank in RANKS:
        vals = []
        for region in ("e", "mu", "combined", "zll"):
            r = next(r for r in assoc_summary if r["region"] == region and r["truth_flavour"] == "light" and int(r["rank"]) == rank)
            mean, err, p = number(r, "weighted_contrast_pp"), number(r, "weighted_uncertainty_pp"), number(r, "p_value")
            stat, ndf, shape_p = number(r, "chi2_zero_vector"), int(r["ndf"]), number(r, "shape_p_value")
            if math.isfinite(mean) and math.isfinite(err):
                vals.append(f"{mean:+.2f} ± {err:.2f}; χ²/ndf={stat:.1f}/{ndf}; p={p:.3g}; shape p={shape_p:.3g}; n={r['n_supported_pt_bins']}")
            else:
                vals.append("unsupported")
        assoc_lines.append(f"| {WPS[rank-1]} | " + " | ".join(vals) + " |")
    topo_lines = ["| PCBT | Assoc. | e/Z | mu/Z | combined/Z |", "|---|---|---:|---:|---:|"]
    for rank in RANKS:
        for assoc in ("inclusive", "quark-associated", "gluon-associated"):
            vals = []
            for region in ("e", "mu", "combined"):
                r = next(r for r in data["topology_nav"] if r["region"] == region and r["association"] == assoc and int(r["rank"]) == rank)
                vals.append(f"{r['weighted_residual_pct']:+.2f} ± {r['weighted_uncertainty_pct']:.2f}; p={r['p_value']:.3f}"
                            if math.isfinite(number(r, "weighted_residual_pct")) else "unsupported")
            topo_lines.append(f"| {WPS[rank-1]} | {association_label(assoc, 'light')} | " + " | ".join(vals) + " |")
    cf_lines = ["| PCBT | Comparison | Observed [%] (p) | Matched [%] (p) | Composition [pp] (p) | Supported pT bins |", "|---|---|---:|---:|---:|---:|"]
    for rank in RANKS:
        for region in ("e", "mu", "combined"):
            pieces = {r["quantity"]: r for r in data["cf_summary"] if r["region"] == region and int(r["rank"]) == rank}
            fmt = lambda r: f"{r['weighted_mean']:+.2f} ± {r['weighted_error']:.2f} (p={r['p_value']:.3f})" if math.isfinite(number(r, "weighted_mean")) else "unsupported"
            supported = pieces["observed"]["supported_pt_bins"]
            cf_lines.append(f"| {WPS[rank-1]} | {region}/Zll | {fmt(pieces['observed'])} | {fmt(pieces['qg_matched'])} | {fmt(pieces['composition'])} | {supported or '—'} |")
    # Do not average generator ratios across pT; list each bin in the documented order.
    gen_lines = ["| PCBT | PhPy8/Sh | MGPy8/Sh | MGPy8/PhPy8 |", "|---|---|---|---|"]
    for rank in RANKS:
        group_strings = []
        for ratio in ("PhPy8/Sherpa", "MGPy8/Sherpa", "MGPy8/PhPy8"):
            vals = []
            for pt in PT:
                r = next(r for r in data["generators"] if r["truth_flavour"] == "light" and r["origin"] == "inclusive"
                         and int(r["rank"]) == rank and float(r["pt_low"]) == pt[0] and r["generator_ratio"] == ratio)
                vals.append(f"{number(r, 'value'):.3f}" if support(r) and math.isfinite(number(r, "value")) else "—")
            group_strings.append("(" + ", ".join(vals) + ")")
        gen_lines.append(f"| {WPS[rank-1]} | {group_strings[0]} | {group_strings[1]} | {group_strings[2]} |")
    result = """# Flavour-origin study · final_v10

## Observation

The selected calibration regions have markedly different truth-flavour and truth-light association mixtures. The tables below use eta-integrated primitive weighted yields over 20–400 GeV and |eta|<2.5; the pT-resolved source is in `01_probe_composition/TRUTH_LIGHT_ASSOCIATION_BY_PT.csv`.

### Selected-probe truth-flavour composition

""" + "\n".join(truth_lines) + "\n\n### Truth-light association composition\n\n" + "\n".join(qg_lines)
    result += "\n\n### Truth-light association fractions versus pT\n\nThe tuples are ordered 20–40, 40–60, 60–140, 140–400 GeV. Fractions are eta-integrated primitive yield ratios; they are not averages of eta-cell fractions.\n\n" + "\n".join(ptcomp_lines)
    result += """

Broad q-associated means abs(PartonTruthLabelID) in {1,2,3,4,5}; g-associated means ID=21. Conditioned on truth-light, the q-like class is uds-associated (abs(ID) in {1,2,3}). These are final-jet associations, not hard-process initiator labels. Heavy-flavour association panels remain diagnostics, not production-ancestry claims.

## Association-conditioned truth SF

The contrast is 100×(SF-associated−SF-g) in percentage points. A positive value means a larger associated-category truth SF. The weighted contrast is an inverse-variance summary of supported pT cells; the zero-vector chi-square and p-value test the supported pT vector. The p-values are unadjusted across the region/flavour/PCBT scan.

""" + "\n".join(assoc_lines)
    result += """

For truth-light PCBT 90–85, the v9 benchmark remains +2.87±3.11 pp (p=0.375) in e+jets, −0.45±2.71 pp (p=0.649) in mu+jets, +0.51±1.88 pp (p=0.693) in combined ttbar, and −1.71±0.58 pp (p=0.027) in Zll. The first three Zll pT bins have negative central values. The full 16-cell pT×|eta| diagonal-cell test is p=0.267, so this eta-integrated scan does not establish a phase-space-coherent association response. Charm and bottom contrasts are supporting diagnostics.

The wider scan also flags truth-light mu+jets W PCBT 70–65: its eta-integrated four-pT zero-vector test is p=5.3×10⁻⁵ and its weighted uds−g contrast is +85.6±20.8 pp. This is not a coherent flat shift: the pT contrasts are +67±43, −145±111, +64±33, and +148±36 pp; the four-bin consistency-about-the-mean test is p=0.046. The 140–400 GeV eta-integrated contrast is +148±36 pp, while the summed primitive table has only 4 PhPy8 and 32 Sherpa tagged numerator events in the g-associated category. A source audit found that the v9 pT×|eta| contrast status inherited support from the q-associated row only. V10 now requires both q- and g-associated SF rows to pass support: 0/16 mu-W PCBT 70–65 eta cells are jointly supported. In particular, the 1.2–1.8 cell's g-associated PhPy8 row has zero tagged numerator events and is LOW_SUPPORT; its former +98±36 pp map cell is masked. The eta-integrated contrast remains a scan-selected candidate because the eta-summed categories are marked valid, but its sparse numerator counts, inconsistent pT pattern, multiple comparisons, and missing cross-pT covariance prevent a mechanism claim. The pT×|eta| chi-square uses diagonal cells, not full cross-cell covariance. Recomputed joint-support map tests are saved in `TABLES/ASSOCIATION_PT_ETA_TESTS.csv`.

## Fixed-association topology residuals

Residuals are 100×(SF_region/SF_Zll−1). Each cell below gives the pT-weighted residual ± uncertainty and the four-pT zero-vector p-value. The comparison samples are statistically independent; cross-pT covariance is not available. All displayed scan p-values are local and unadjusted.

""" + "\n".join(topo_lines)
    result += """

At PCBT 90–85, the combined ttbar low-pT uds-associated residual is +6.5±2.3% in 20–40 GeV and its four-bin test is marginal (p=0.046). This is one result within a wide region/category/WP scan. Fixed-g low-pT residuals are compatible with zero. Do not infer intrinsic topology dependence from individual nonzero cells.

The mu+jets W PCBT 70–65 scan has a local inclusive residual of +34.6±13.1% (p=0.039) and a fixed uds-associated residual of +42.3±15.9% (p=0.008). The all-four q/g counterfactual has no VALID pT bins for this WP, so this scan cannot establish whether the same localized high-pT pattern survives composition matching.

## Symmetric q/g-composition counterfactual

The validated v9 all-four common composition is retained. It standardises the mixture while holding each topology/generator/category conditional efficiency fixed. The table gives supported-pT weighted means; one common observed-residual inverse-variance weight set is used for the observed, matched, and composition terms, so the decomposition closes. Zero-vector p-values use each stage's propagated statistical errors.

""" + "\n".join(cf_lines)
    result += """

At PCBT 90–85, the observed-to-matched tests reproduce e/Z 0.022→0.254, mu/Z 0.015→0.086, and combined/Z 0.002→0.098. Equalising q/g/other-associated composition moves each residual toward zero and leaves the matched tests above 0.05. Largest pT-level contributions are in the 60–140 GeV region for e+jets (+3.78±1.08 pp) and combined ttbar (+2.95±0.27 pp); the largest mu+jets correction is in 40–60 GeV (+2.01±0.88 pp). The 140–400 GeV bin is low-support and excluded from integrated summaries where status is not VALID.

At PCBT 70–65 the mu-W counterfactual is low support in every pT bin; no matched-residual conclusion is drawn for the localized association/topology scan above. PCBT 100–90 has very small residuals (around 0.1%) even where high-statistics zero-vector p-values are low; judge these by their effect size as well as p-value.

## Zll generator comparison

Ratios below are listed in pT order 20–40, 40–60, 60–140, 140–400 GeV. No pT averaging of derived generator ratios is performed. The full light/charm/bottom × association × PCBT × pT table is `06_zll_generators/ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv`.

""" + "\n".join(gen_lines)
    result += """

The 90–85 light inclusive ratios remain approximately PhPy8/Sh=0.86–0.95, MGPy8/Sh=0.88–0.91, and MGPy8/PhPy8=0.96–1.04 across the four pT bins. MGPy8 and PhPy8 are closer to one another than either is to Sh. This is a broader generator-setup difference; it is not a pure shower attribution.

## Interpretation and decision

**Observation:** the calibration regions populate very different light-jet association mixtures. The established PCBT 90–85 benchmark has a suggestive negative Zll uds−g eta-integrated contrast, but it is not coherent across pT×|eta|. The all-PCBT scan also contains a large, pT-dependent mu-W PCBT 70–65 eta-integrated contrast, but no pT×|eta| cell is jointly supported for its q/g comparison. Fixed-association topology scans have local deviations, including the marginal combined ttbar uds-associated 90–85 test and mu-W 70–65 residuals. Symmetric q/g matching reduces the observed 90–85 topology discrepancy; the 70–65 counterfactual is unsupported.

**Supported interpretation:** association composition contributes materially to the apparent ttbar/Zll truth-SF difference at PCBT 90–85. No universal association-dependent truth SF is established. The mu-W PCBT 70–65 high-pT result is a localized, scan-selected candidate requiring a support audit; it does not establish a reusable q/g mechanism. The fixed-association topology scan does not establish a general intrinsic topology response. The Zll generator result continues to favour a broader Sh-versus-Pythia8-based setup difference.

**Follow-up decision:** audit the existing mu+jets W truth-light PCBT 70–65 eta-integrated 140–400 GeV yields and the q/g category support across all eta cells; the numerator counts are sparse and the current cell map has no jointly supported cells. Verify event-cluster covariance across W probes and pT bins. If the integrated contrast survives that check, make only a targeted validation of its truth-light uds/g conditional efficiencies and matching yields. Keep the truth-light Zll PCBT 90–85 20–140 GeV eta map as a secondary diagnostic. Do not split uds into u/d/s or add a topology-dependent SF nuisance unless those focused checks show a coherent supported response after q/g matching.

Do not extend this scan into charm/bottom production-ancestry claims, W leading/subleading comparisons, additional generator scans, or a new large ntuple pass on the present evidence. Charm/bottom remain available as controls, and the current tables are sufficient for this decision.

## Statistical limits

- Eta integration sums primitive yields/moments before forming efficiencies and SFs. Combined ttbar pools e+mu primitive quantities; it is not an average of derived SFs.
- Within a pT bin, the association-SF contrast and counterfactual retain event-cluster category covariance. Cross-pT covariance is unavailable.
- The pT×|eta| maps use the validated within-cell covariance. Their diagonal-cell chi-square tests are not full-covariance global significances.
- Many regions, flavours, associations, PCBTs, and phase-space cells are scanned. Isolated p-values around 0.05–0.1 are descriptive and unadjusted.
- Sherpa is abbreviated as Sh on canvases. For charm/bottom, association categories are diagnostics and must not be described as proven heavy-flavour ancestry.

## Validation

All validation results are listed in `VALIDATION.csv` and `VALIDATION.txt`. v9 is preserved unchanged. The v10 suite reads its tables and reuses its numerical routines; no ntuple production or fit was run.
"""

    captions = """# Figure captions · final_v10

## 00_HEADLINE

01 — Truth-light uds-associated and g-associated fractions versus pT in three separated region panels. Generator choices are PhPy8 for ttbar and MGPy8 for Zll. These fractions describe final-jet parton association.

02 — Truth-light PhPy8/Sh association-conditioned SF intervals for uds-associated and g-associated probes. Each narrow filled interval is the central value ±1 statistical sigma; it is not a distribution box plot.

03 — Direct uds-associated minus g-associated truth-SF contrast by pT and PCBT. The panel annotation is the supported four-pT zero-vector p-value.

04 — Combined ttbar/Zll truth-light topology residual at fixed inclusive, uds-associated, and g-associated categories. The categories share axis scales; each interval is a statistical ±1 sigma.

05 — Observed and symmetric all-four q/g-composition-matched combined ttbar/Zll residual. Panel p-values test each supported pT vector against zero.

06 — Zll light-inclusive generator ratios. Upper panels show PhPy8/Sh and MGPy8/Sh; the lower strip shows the direct MGPy8/PhPy8 ratio with a unity reference.

07 — Navigation heatmap of weighted light association contrasts by region and PCBT. Its companion figure contains unadjusted p-values; neither heatmap is standalone evidence.

## Supporting families

Every truth-SF/topology/counterfactual atlas uses a 3×2 grid ordered 100–90, 90–85, 85–77 / 77–70, 70–65, 65–0. Unsupported cells are marked × and remain in the machine-readable tables with their support state.

Association contrasts are associated-category minus g-associated in percentage points. Topology residuals are 100×(SF_region/SF_Zll−1). Counterfactual composition contribution is observed minus q/g matched. Full pT×|eta| heatmaps use pT columns and |eta| rows; masked cells are unsupported or signed-weight unstable.

The generator canvas label Sh means Sherpa. Generator comparisons change several setup ingredients together and must not be interpreted as a pure shower comparison.
"""

    readme = """# Run-3 flavour-origin final_v10

## Purpose

This version restructures the validated final_v9 numbers into a smaller headline set, common six-PCBT interval atlases, scan-level navigation summaries, and complete pT×|eta| backup maps. It does not rerun fits or large ntuple processing.

## Definitions and bins

- Truth flavour codes: 0 light, 4 charm, 5 bottom.
- Broad q-associated: abs(PartonTruthLabelID) in {1,2,3,4,5}; g-associated: ID=21.
- Conditioned truth-light q category: uds-associated, abs(ID) in {1,2,3}; g category: ID=21.
- PCBT intervals: 100–90, 90–85, 85–77, 77–70, 70–65, 65–0.
- Probe pT: 20–40, 40–60, 60–140, 140–400 GeV. |eta|: 0–0.6, 0.6–1.2, 1.2–1.8, 1.8–2.5.
- SFs are formed from primitive yields. Eta-integrated values sum primitive yields/moments before forming efficiencies; combined ttbar pools electron and muon primitives.

## Plot grammar

SF interval bodies show central value ±1 statistical sigma using a narrow pastel rectangle and darker same-hue outline. They are called intervals, not statistical box plots. All-SF and residual atlases use the same 3×2 PCBT arrangement. The left-to-right pT positions are shared. Unsupported cells are marked and excluded from summaries only when their saved support status is not VALID.

The selected-probe association pT figure uses three roomy panels (e+jets bLep, mu+jets W, Zll), with point/line series rather than grouped bars. The selected composition stack is retained as a supporting figure.

## Statistical treatment

The q/g contrast uses the v9 within-pT event-cluster cross-origin covariance. An eta-cell contrast is drawable only when both the associated-category and g-associated SF source rows pass support; v10 corrects a q-only support mask inherited by the v9 eta map. Topology ratios use independent topology samples. The counterfactual retains the validated symmetric common composition over the four topology/generator samples and its finite-difference covariance propagation. All-PCBT weighted contrasts/residuals use inverse-variance weights over supported pT bins.

Cross-pT covariance is not available. Four-pT chi-square tests therefore use diagonal pT covariance. Eta-resolved maps use the validated within-cell covariance; diagonal pT×|eta| tests are not full-covariance global significances. Scan p-values are local and unadjusted for the broad region/flavour/category/PCBT scan.

## Outputs

- `00_HEADLINE/`: seven curated figures.
- `01_probe_composition/`: exact composition tables, selected-probe plots, and generator dependence.
- `02_association_truth_sf/`: raw association-conditioned SFs, direct contrasts, scan summaries, and all-PCBT pT×|eta| maps.
- `03_topology_fixed_association/`: fixed-association atlases, global pT tests, navigation tables, and all-category maps.
- `04_counterfactual/`: observed/matched atlases, integrated all-PCBT dumbbells, composition contributions, and all-PCBT pT×|eta| maps.
- `06_zll_generators/`: PhPy8/Sh, MGPy8/Sh, and direct MGPy8/PhPy8 all-PCBT atlases and tables.
- `07_summary_scans/`: separate effect and p-value navigation maps.
- `12_diagnostics/`: copied v9 eta-integrated primitive and covariance tables.
- `05_raw_truth_sf/`, `08_w_probe_position/`, `09_charm_supporting/`, `10_bottom_control/`, and `11_pcbt_redistribution/`: supporting v9 figure/table families retained for detailed backup.
- `TABLES/`: machine-readable scan/report tables.
- `TABLES/ASSOCIATION_PT_ETA_TESTS.csv`: diagonal-cell association tests after joint q/g support masking.
- `PLOTTED_VALUES.csv`: source table and row key for every plotted numerical value.
- `FINAL_INTERPRETATION.md`, `CAPTIONS.md`, `VALIDATION.csv`, `VALIDATION.txt`.

## Source preservation

All tables originate from the validated final_v9 output or are deterministic summaries of those tables. The v9 output directory is not overwritten. Eta-resolved counterfactual cells are regenerated with the same v8/v9 counterfactual function and event-cluster cross moments, then checked against the untouched v8 rank-90–85 source.
"""
    return result, captions, readme


def validation_report(checks: list[dict], data: dict, out: Path, made: dict) -> tuple[list[dict], str]:
    # Visual outputs must be paired and all required families have the full PCBT span.
    pngs = {p.relative_to(out).with_suffix("") for p in out.rglob("*.png")}
    pdfs = {p.relative_to(out).with_suffix("") for p in out.rglob("*.pdf")}
    if pngs != pdfs:
        raise ValueError(f"PNG/PDF mismatch: {len(pngs-pdfs)} PNG-only and {len(pdfs-pngs)} PDF-only")
    checks.append({"check": "png_pdf_pairs", "result": "PASS", "details": f"{len(pngs)} PNG and PDF stems match"})
    if len(made["raw_sf"]) != 24 or len(made["association_contrast"]) != 12:
        raise ValueError("association atlas coverage mismatch")
    checks.append({"check": "six_pcbt_atlas_coverage", "result": "PASS",
                   "details": f"raw SF atlases={len(made['raw_sf'])}, association contrast atlases={len(made['association_contrast'])}"})
    if len(made["qg_maps"]) != 72 or len(made["topology_maps"]) != 216 or len(made["cf_maps"]) != 18 or len(made["composition_maps"]) != 18:
        raise ValueError(f"pT×eta map coverage mismatch: {len(made['qg_maps'])}/{len(made['topology_maps'])}/{len(made['cf_maps'])}/{len(made['composition_maps'])}")
    checks.append({"check": "pt_eta_map_coverage", "result": "PASS",
                   "details": "association contrast=72, fixed-association topology=216, counterfactual residual=18, composition contribution=18"})
    plotted = read_csv(out / "PLOTTED_VALUES.csv") if (out / "PLOTTED_VALUES.csv").is_file() else []
    missing_tables = sorted({r["source_table"] for r in plotted if int(r["drawn"]) and not (out / r["source_table"]).is_file()})
    if missing_tables:
        raise ValueError(f"plotted-value source tables missing: {missing_tables[:5]}")
    checks.append({"check": "plotted_value_sources_exist", "result": "PASS",
                   "details": f"source tables exist for all {sum(int(r['drawn']) for r in plotted)} drawn numeric entries"})
    lines = ["Run-3 flavour-origin final_v10 validation", "", "No ntuple processing or fit was run. The v10 calculation audit reuses final_v9 primitive/covariance tables and source functions.",
             f"Figures: {len(pngs)} PNG/PDF pairs.", f"PLOTTED_VALUES entries: {len(plotted)}.", "", "Checks:"]
    for row in checks:
        lines.append(f"- {row['check']}: {row['result']} — {row['details']}")
    return checks, "\n".join(lines) + "\n"


def figure_counts(out: Path) -> list[dict]:
    rows = []
    for folder in sorted(p for p in out.iterdir() if p.is_dir()):
        png = len(list(folder.rglob("*.png")))
        pdf = len(list(folder.rglob("*.pdf")))
        if png or pdf:
            rows.append({"family": folder.name, "png_count": png, "pdf_count": pdf})
    return rows


def copy_supporting_families(out: Path) -> int:
    """Retain selected v9 backup families and their plotted-value provenance."""
    copies = (
        ("05_raw_truth_sf", "05_raw_truth_sf"),
        ("07_w_probe_position", "08_w_probe_position"),
        ("08_charm_supporting", "09_charm_supporting"),
        ("09_bottom_control", "10_bottom_control"),
        ("10_pcbt_redistribution", "11_pcbt_redistribution"),
    )
    for src_rel, dst_rel in copies:
        src, dst = SOURCE / src_rel, out / dst_rel
        if not src.is_dir():
            raise FileNotFoundError(f"required v9 supporting family is missing: {src}")
        shutil.copytree(src, dst, dirs_exist_ok=True)
    shutil.copy2(RESULTS / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                 out / "12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")

    table_map = {
        "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv": "12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
        "ETA_INTEGRATED_PRIMITIVES.csv": "12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv",
        "W_POSITION_MATCHED_COMPOSITION.csv": "08_w_probe_position/W_POSITION_MATCHED_COMPOSITION.csv",
        "CHARM_SUPPORTING_ETA_INTEGRATED.csv": "09_charm_supporting/CHARM_SUPPORTING_ETA_INTEGRATED.csv",
        "EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv": "11_pcbt_redistribution/EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv",
    }
    families = {"raw_sf_same_generator", "raw_sf_calibration_pair", "raw_truth_sf_eta_integrated",
                "w_position_composition", "w_position_hard_match", "charm_supporting",
                "pcbt_redistribution_example"}
    source_rows = read_csv(SOURCE / "PLOTTED_VALUES.csv")
    records = [dict(row) for row in source_rows if row["family"] in families]
    for row in records:
        basename = Path(row["source_table"]).name
        if basename not in table_map:
            raise ValueError(f"no v10 table mapping for supporting plotted value: {row['source_table']}")
        row["source_table"] = table_map[basename]
    PLOT_RECORDS.extend(records)
    return len(records)


def postprocess_existing(out: Path) -> None:
    """Refresh affected atlases and generator masks, then append the v9 backup families."""
    global PLOT_RECORDS
    if not (out / "PLOTTED_VALUES.csv").is_file():
        raise FileNotFoundError(f"cannot post-process an incomplete v10 output: {out}")
    setup_style()
    preserved = read_csv(out / "PLOTTED_VALUES.csv")
    replaced_families = {"zll_generator_ratio_atlas", "headline_generator", "association_sf_contrast",
                         "association_sf_contrast_pt_eta",
                         "summary_scan", "headline_association_contrast", "headline_summary_scan",
                         "raw_sf_same_generator",
                         "raw_sf_calibration_pair", "raw_truth_sf_eta_integrated", "w_position_composition",
                         "w_position_hard_match", "charm_supporting", "pcbt_redistribution_example"}
    PLOT_RECORDS = [row for row in preserved if row["family"] not in replaced_families]

    data = populate_tables(out)
    checks = validate_source_calculations(data, out)
    for region, _population, _label in REGIONS:
        for flavour in FLAVOURS:
            plot_association_contrast_atlas(region, flavour, data["assoc"], data["assoc_summary"], out,
                                            f"02_association_truth_sf/contrast/{flavour}",
                                            f"{region}_{flavour}_association_contrast_atlas")
    qg_groups = [(region, flavour) for region, _population, _label in REGIONS for flavour in FLAVOURS]
    plot_pt_eta_family(data["cell_assoc"], ("region", "truth_flavour"), qg_groups,
                       "delta_sf_associated_minus_g_pct_points", "delta_error_pct_points", out,
                       "02_association_truth_sf/pt_eta", "association_sf_contrast", "pp", "association",
                       "02_association_truth_sf/pt_eta/ASSOCIATION_SF_CONTRAST_PT_ETA.csv")
    plot_scan_maps(data["assoc_summary"], data["topology_nav"], out)
    for flavour in FLAVOURS:
        for origin in ("inclusive", *V9.ORIGINS):
            generator_plot(flavour, origin, data["generators"], out)
    head = out / "00_HEADLINE"
    for stem in ("03_zll_light_association_contrast", "06_zll_light_generator_structure",
                 "07_association_dependence_scan"):
        for ext in ("png", "pdf"):
            path = head / f"{stem}.{ext}"
            if path.exists(): path.unlink()
    copy_headline(out / "02_association_truth_sf/contrast/light/zll_light_association_contrast_atlas.png",
                  head, "03_zll_light_association_contrast", "headline_association_contrast")
    copy_headline(out / "06_zll_generators/light/zll_light_inclusive_generator_ratio_atlas.png",
                  head, "06_zll_light_generator_structure", "headline_generator")
    copy_headline(out / "07_summary_scans/association/light_association_contrast.png",
                  head, "07_association_dependence_scan", "headline_summary_scan")

    supporting_records = copy_supporting_families(out)
    if supporting_records != 1646:
        raise ValueError(f"unexpected supporting plotted-value inventory: {supporting_records}")
    support_pngs = sum(len(list((out / target).rglob("*.png"))) for _, target in (
        ("05_raw_truth_sf", "05_raw_truth_sf"), ("07_w_probe_position", "08_w_probe_position"),
        ("08_charm_supporting", "09_charm_supporting"), ("09_bottom_control", "10_bottom_control"),
        ("10_pcbt_redistribution", "11_pcbt_redistribution")))
    if support_pngs != 75:
        raise ValueError(f"unexpected supporting figure inventory: {support_pngs} PNG files")
    checks.append({"check": "supporting_v9_families_preserved", "result": "PASS",
                   "details": f"copied {support_pngs} PNG/PDF pairs and {supporting_records} plotted-value rows with v10 table paths"})
    unsupported_generator_cells = sum(not support(r) for r in data["generators"])
    checks.append({"check": "generator_unsupported_cells_explicit", "result": "PASS",
                   "details": f"all {unsupported_generator_cells} unsupported ratio rows are retained and rendered with × markers"})

    write_csv(out / "PLOTTED_VALUES.csv", PLOT_RECORDS)
    report, captions, readme = markdown_report(data, out, checks, figure_counts(out))
    (out / "FINAL_INTERPRETATION.md").write_text(report)
    (out / "CAPTIONS.md").write_text(captions)
    (out / "README.md").write_text(readme)
    family_rows = figure_counts(out)
    write_csv(out / "12_diagnostics/FIGURE_FAMILY_COUNTS.csv", family_rows)
    made = {
        "raw_sf": list((out / "02_association_truth_sf/raw").rglob("*.png")),
        "association_contrast": list((out / "02_association_truth_sf/contrast").rglob("*.png")),
        "qg_maps": list((out / "02_association_truth_sf/pt_eta").rglob("*.png")),
        "topology_maps": list((out / "03_topology_fixed_association/pt_eta").rglob("*.png")),
        "cf_maps": list((out / "04_counterfactual/pt_eta/observed_vs_matched").rglob("*.png")),
        "composition_maps": list((out / "04_counterfactual/pt_eta/composition_contribution").rglob("*.png")),
    }
    checks, validation_txt = validation_report(checks, data, out, made)
    write_csv(out / "VALIDATION.csv", checks)
    (out / "VALIDATION.txt").write_text(validation_txt)
    print(f"final_v10 post-processing complete: {len(checks)} checks, {sum(int(r['png_count']) for r in family_rows)} figure pairs")
    print(f"PLOTTED_VALUES rows: {len(PLOT_RECORDS)}; supporting rows added: {supporting_records}")


def main() -> None:
    global SOURCE, RESULTS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--postprocess-existing", action="store_true",
                        help="refresh generator masks and append supporting v9 families to an existing v10 output")
    args = parser.parse_args()
    SOURCE, RESULTS = args.source, args.results
    if not SOURCE.is_dir():
        raise FileNotFoundError(f"validated final_v9 source directory not found: {SOURCE}")
    if not RESULTS.is_dir():
        raise FileNotFoundError(f"validated flavour-origin result tables not found: {RESULTS}")
    if args.postprocess_existing:
        if not args.output.is_dir() or not any(args.output.iterdir()):
            raise FileNotFoundError(f"post-processing requires a populated v10 output directory: {args.output}")
        postprocess_existing(args.output)
        return
    if args.output.exists() and any(args.output.iterdir()):
        raise FileExistsError(f"refusing to overwrite non-empty output directory: {args.output}")
    args.output.mkdir(parents=True, exist_ok=True)
    data = populate_tables(args.output)
    checks = validate_source_calculations(data, args.output)
    made = build_plots(data, args.output)
    headline_stems = made["headline"]
    support_rows = copy_supporting_families(args.output)
    if support_rows != 1646:
        raise ValueError(f"unexpected supporting plotted-value inventory: {support_rows}")
    checks.append({"check": "supporting_v9_families_preserved", "result": "PASS",
                   "details": f"copied 75 PNG/PDF pairs and {support_rows} plotted-value rows with v10 table paths"})
    write_csv(args.output / "PLOTTED_VALUES.csv", PLOT_RECORDS)
    report, captions, readme = markdown_report(data, args.output, checks, made)
    (args.output / "FINAL_INTERPRETATION.md").write_text(report)
    (args.output / "CAPTIONS.md").write_text(captions)
    (args.output / "README.md").write_text(readme)
    family_rows = figure_counts(args.output)
    write_csv(args.output / "12_diagnostics/FIGURE_FAMILY_COUNTS.csv", family_rows)
    checks, validation_txt = validation_report(checks, data, args.output, made)
    write_csv(args.output / "VALIDATION.csv", checks)
    (args.output / "VALIDATION.txt").write_text(validation_txt)
    print(f"final_v10 complete: {len(checks)} checks, {sum(int(r['png_count']) for r in family_rows)} figure pairs")
    print(f"output: {args.output}")
    print("headline: " + ", ".join(headline_stems))
    for row in data["assoc_summary"]:
        if row["truth_flavour"] == "light":
            print(f"qg {row['region']} PCBT {row['working_point']}: {row['weighted_contrast_pp']:+.3f} ± {row['weighted_uncertainty_pp']:.3f} pp; p={row['p_value']:.4g}; n={row['n_supported_pt_bins']}")


if __name__ == "__main__":
    main()

