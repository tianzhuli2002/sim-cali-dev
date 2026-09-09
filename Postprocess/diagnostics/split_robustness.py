"""Conditional split fractions from published ROOT children, never Fit inputs.

Nominal and alternative share the configured backgrounds. Their covariance is
retained when comparing fractions/odds. Different representations overlap and
are NEVER pooled into one goodness-of-fit test.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

from config_tools import arguments_utils, region_splits, wprobe_model
from config_tools.d1c_migration import exclusion_reason
from config_tools.region_renderer import cl_enhanced_sv_mass_binning
from config_tools.yield_io import FittedSampleYieldReader
from postprocess_context import load_context
from selection_catalogue import score_category_tokens, wprobe_score_label


def binary_migration(nominal, alternative, shared_variances):
    """Delta-method log odds ratio with shared-background covariance."""
    ln, hn = (point[0] for point in nominal)
    la, ha = (point[0] for point in alternative)
    value = math.log(ha / la) - math.log(hn / ln)
    variance = sum(v / y**2 for y, v in (*nominal, *alternative))
    variance -= 2 * (shared_variances[0] / (ln * la) + shared_variances[1] / (hn * ha))
    if variance < -1e-12 or not math.isfinite(variance):
        raise ValueError(f"Invalid log-odds variance {variance}")
    error = math.sqrt(max(0, variance))
    return {"odds_nominal": hn / ln, "odds_alternative": ha / la,
            "mu_alt": math.exp(value), "log_mu_alt": value,
            "log_mu_error": error, "mu_error": math.exp(value) * error,
            "migration_significance": value / error if error > 0 else None}


def common_log_odds(rows):
    selected = [r for r in rows if r.get("log_mu_error", 0) > 0 and not r["exclusion"]]
    if not selected:
        return {"cells": 0}
    weights = np.array([1/r["log_mu_error"]**2 for r in selected])
    values = np.array([r["log_mu_alt"] for r in selected])
    mean = float(np.dot(weights, values) / weights.sum())
    chi2 = float(np.dot(weights, (values-mean)**2))
    dof = len(selected)-1
    from scipy.stats import chi2 as chi2_distribution
    return {"cells": len(selected), "log_mu": mean, "mu": math.exp(mean),
            "log_mu_error": float(1/math.sqrt(weights.sum())), "chi2": chi2,
            "dof": dof, "pvalue": float(chi2_distribution.sf(chi2, dof)) if dof else None,
            "positive_cells": int(sum(values > 0)), "negative_cells": int(sum(values < 0)),
            "positive_gt3sigma": sum(r["migration_significance"] > 3 for r in selected),
            "negative_gt3sigma": sum(r["migration_significance"] < -3 for r in selected),
            "candidate_relative_scale": float(np.expm1(np.sqrt(np.mean(values**2)))),
            "noise_subtracted_relative_scale": float(np.expm1(np.sqrt(max(0, np.mean(values**2)-np.mean([r["log_mu_error"]**2 for r in selected]))))),
            "note": "Descriptive generator RMS only; not an independently validated prior"}


def _write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader(); writer.writerows(rows)


def build(settings_path, postprocess_config, output, min_neff=25):
    parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(parser.parse_args(["--settings", str(settings_path)]), parser)
    if not args.fit_model.ttbar_sl.enabled or not args.fit_model.ttbar_sl.alternative_source:
        raise ValueError("Split robustness requires explicit nominal/alternative ttbar samples")
    if not math.isfinite(min_neff) or min_neff <= 0:
        raise ValueError("min_neff must be positive and finite")
    context = load_context(Path(postprocess_config), required_job="split", required_topology="ttbar")
    regime = args.fit_model.ttbar_sl
    suffix = "_run2" if args.isRun2 else "_run3"
    sources = {
        "nominal": tuple(s+suffix for s in regime.nominal_samples),
        "alternative": (regime.alternative_source+suffix, *tuple(s+suffix for s in regime.nominal_samples[1:])),
        "shared": tuple(s+suffix for s in regime.nominal_samples[1:]),
    }
    variants = [("raw_gn2", "raw_gn2", "raw_gn2_t6", "binary", args.wprobe_gn2_pairs, ("GN2lt6", "GN2ge6"))]
    for split in context.split_wprobe_score_splits("ttbar"):
        variants.append(("charm_score", split.score, split.name, split.mode, split.parents,
                         score_category_tokens(wprobe_score_label(split.score), split.mode, split.edges)))
    rows, binary_rows, missing, multinomial_rows = [], [], [], []
    with FittedSampleYieldReader(args.split_dir) as reader:
        for family, score, variant, mode, parents, categories in variants:
            for parent in parents:
                w1, w2 = parent.split("x")
                edges = tuple(float(x) for x in cl_enhanced_sv_mass_binning(w1, w2).split(","))
                for pt1, pt2 in wprobe_model.native_pair_cells(tuple(tuple(p) for p in args.jet_pt.values())):
                    for flavour in region_splits.W_PROBE_PAIR_FLAVOURS:
                        identity = {"split_family": family, "score": score, "variant": variant, "parent": parent,
                                    "w1_pt_low": pt1[0], "w1_pt_high": pt1[1], "w2_pt_low": pt2[0], "w2_pt_high": pt2[1], "flavour": flavour}
                        points = {source: [] for source in sources}
                        try:
                            for category in categories:
                                name = (region_splits.muon_histoname(args.reco_alg, w1, w2, category, flavour, pt1, pt2)
                                        if family == "raw_gn2" else
                                        region_splits.wprobe_score_histoname(args.reco_alg, w1, w2, category, flavour, pt1, pt2))
                                for source, tokens in sources.items():
                                    block = {"Sample": f"{variant}_{parent}_{flavour}_{pt1}_{pt2}_{category}",
                                             "HistoFiles": ",".join(tokens), "HistoNames": name}
                                    points[source].append(reader(block, edges))
                        except RuntimeError as exc:
                            # Optional published candidates may be absent. Record exact
                            # missing input; never turn it into zero or a nominal fraction.
                            if "Required fitted TH1 missing/wrong class" not in str(exc):
                                raise
                            missing.append({**identity, "reason": str(exc)})
                            continue
                        nvalid = len(categories) - (family != "raw_gn2")
                        exclusion = "; ".join(filter(None, (
                            exclusion_reason({categories[i]: p for i, p in enumerate(points[source][:nvalid])}, min_neff)
                            for source in ("nominal", "alternative"))))
                        binary = {}
                        if mode == "binary" and not exclusion:
                            binary = binary_migration(points["nominal"][:2], points["alternative"][:2], [x[1] for x in points["shared"][:2]])
                            binary_rows.append({**identity, **binary, "exclusion": ""})
                        if mode == "ordered" and not exclusion:
                            # All four fractions have a singular covariance because
                            # they sum to one. Use its rank, not four independent pulls.
                            vectors = {s: np.array([p[0] for p in points[s][:nvalid]]) for s in ("nominal", "alternative")}
                            totals = {s: v.sum() for s, v in vectors.items()}
                            jac = {s: np.eye(nvalid)/totals[s]-np.outer(v, np.ones(nvalid))/totals[s]**2 for s,v in vectors.items()}
                            covariance = sum(jac[s] @ np.diag([p[1] for p in points[s][:nvalid]]) @ jac[s].T for s in jac)
                            shared = jac["nominal"] @ np.diag([p[1] for p in points["shared"][:nvalid]]) @ jac["alternative"].T
                            covariance -= shared+shared.T
                            difference = vectors["alternative"]/totals["alternative"]-vectors["nominal"]/totals["nominal"]
                            rank = int(np.linalg.matrix_rank(covariance, tol=np.max(np.abs(covariance))*1e-10))
                            chi2 = float(difference @ np.linalg.pinv(covariance, rcond=1e-10) @ difference)
                            multinomial_rows.append({**identity, "chi2":chi2, "rank":rank})
                        for i, category in enumerate(categories):
                            row = {**identity, "category": category, "exclusion": exclusion,
                                   "fraction_population": "valid" if i < nvalid else "all including invalid"}
                            fractions, fraction_variances, gradients = {}, {}, {}
                            for source in ("nominal", "alternative"):
                                y, v = points[source][i]
                                row.update({f"{source}_sumw": y, f"{source}_sumw2": v,
                                            f"{source}_neff": y*y/v if v > 0 else None})
                                count = nvalid if i < nvalid else len(categories)
                                values = np.array([p[0] for p in points[source][:count]])
                                variances = np.array([p[1] for p in points[source][:count]])
                                total = float(sum(values))
                                if total > 0 and np.all(np.isfinite(values)) and np.all(np.isfinite(variances)):
                                    f = y/total
                                    gradient = np.full(count, -y/total**2); gradient[i] += 1/total
                                    gradients[source] = gradient
                                    fractions[source] = f
                                    fraction_variances[source] = float(np.dot(gradient**2, variances))
                                    row[f"{source}_fraction"] = f
                            if len(fractions) == 2:
                                delta = fractions["alternative"]-fractions["nominal"]
                                count = len(gradients["nominal"])
                                covariance = float(np.dot(gradients["nominal"]*gradients["alternative"], [p[1] for p in points["shared"][:count]]))
                                variance = sum(fraction_variances.values()) - 2*covariance
                                row.update({"fraction_difference": delta, "absolute_fraction_difference": abs(delta),
                                            "relative_fraction_difference": delta/fractions["nominal"] if fractions["nominal"] > 0 else None,
                                            "fraction_difference_error": math.sqrt(max(0, variance))})
                                if all(v > 0 for v in fractions.values()):
                                    row["log_fraction_ratio"] = math.log(fractions["alternative"]/fractions["nominal"])
                            row.update(binary if i < nvalid else {})
                            rows.append(row)
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    _write(output/"split_fractions.csv", rows)
    _write(output/"split_odds.csv", binary_rows)
    _write(output/"missing_children.csv", missing)
    _write(output/"ordered_multinomial.csv", multinomial_rows)
    grouped = []
    for variant in sorted({r["variant"] for r in binary_rows}):
        selected = [r for r in binary_rows if r["variant"] == variant]
        for dimension in ("parent", "flavour", "w1_pt_low", "w2_pt_low"):
            for value in sorted({r[dimension] for r in selected}):
                grouped.append({"variant":variant,"dimension":dimension,"value":value,
                                **common_log_odds([r for r in selected if r[dimension] == value])})
    _write(output/"migration_group_summary.csv", grouped)
    summaries = []
    for variant in sorted({r["variant"] for r in binary_rows}):
        selected = [r for r in binary_rows if r["variant"] == variant]
        global_fit = common_log_odds(selected)
        per_parent = {p: common_log_odds([r for r in selected if r["parent"] == p]) for p in sorted({r["parent"] for r in selected})}
        parent_chi2 = sum(r.get("chi2", 0) for r in per_parent.values())
        from scipy.stats import chi2 as chi2_distribution
        delta = global_fit.get("chi2",0)-parent_chi2
        summaries.append({"variant": variant, "global": global_fit, "per_parent": per_parent,
                          "per_parent_chi2": parent_chi2, "delta_chi2": global_fit.get("chi2", 0)-parent_chi2,
                          "delta_dof": len(per_parent)-1,
                          "delta_pvalue": float(chi2_distribution.sf(delta,len(per_parent)-1)) if len(per_parent)>1 else None})
    report = {"settings": str(Path(settings_path).resolve()), "sources": sources,
              "split_dir": args.split_dir, "min_neff": min_neff, "category_rows": len(rows),
              "excluded_category_rows": sum(bool(r["exclusion"]) for r in rows),
              "missing_cells": len(missing), "summaries": summaries,
              "ordered_multinomial_cells":len(multinomial_rows),
              "ordered_multinomial_chi2":sum(r["chi2"] for r in multinomial_rows),
              "ordered_multinomial_rank":sum(r["rank"] for r in multinomial_rows),
              "interpretation": "Weighted delta-method diagnostics, shared backgrounds correlated. Variants overlap; do not pool. Ordered scores have multinomial fractions, no binary mu."}
    (output/"split_robustness.json").write_text(json.dumps(report, indent=2)+"\n")
    _plots(output, rows, binary_rows)
    return report


def _plots(output, rows, binary_rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for variant in sorted({r["variant"] for r in binary_rows}):
        cells = [r for r in binary_rows if r["variant"] == variant]
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        for parent in sorted({r["parent"] for r in cells}):
            subset = [r for r in cells if r["parent"] == parent]
            axes[0].errorbar(range(len(subset)), [r["log_mu_alt"] for r in subset], yerr=[r["log_mu_error"] for r in subset], fmt=".", label=parent)
            axes[1].hist([r["migration_significance"] for r in subset], bins=25, histtype="step", label=parent)
        axes[0].axhline(0, color="grey"); axes[0].set(xlabel="Eligible cell index (CSV order within parent)", ylabel="log alternative/nominal odds")
        axes[1].set(xlabel="Migration / weighted MC uncertainty", ylabel="Cells")
        axes[0].legend(); axes[1].legend(); fig.suptitle(variant)
        fig.tight_layout(); fig.savefig(output/(variant+"_migration.png")); plt.close(fig)
    fig, ax = plt.subplots()
    for score in sorted({r["score"] for r in rows}):
        selected = [r for r in rows if r["score"] == score and not r["exclusion"] and "nominal_fraction" in r and "alternative_fraction" in r and "invalid" not in r["category"]]
        ax.scatter([r["nominal_fraction"] for r in selected], [r["alternative_fraction"] for r in selected], s=6, alpha=.5, label=score)
    ax.plot([0,1], [0,1], color="grey"); ax.set(xlabel="Nominal category fraction", ylabel="Alternative category fraction"); ax.legend()
    fig.tight_layout(); fig.savefig(output/"nominal_vs_alternative_fractions.png"); plt.close(fig)
    fig, ax = plt.subplots()
    for score in sorted({r["score"] for r in rows}):
        values = [r["log_fraction_ratio"] for r in rows if r["score"]==score and not r["exclusion"] and "log_fraction_ratio" in r and "invalid" not in r["category"]]
        if values:
            ax.hist(values,bins=30,histtype="step",label=score,density=True)
    ax.set(xlabel="log alternative/nominal category fraction (overlapping variants)",ylabel="Density"); ax.legend()
    fig.tight_layout(); fig.savefig(output/"log_fraction_distributions.png"); plt.close(fig)
