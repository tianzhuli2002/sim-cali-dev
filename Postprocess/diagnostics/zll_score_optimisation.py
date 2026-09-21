#!/usr/bin/env python3
"""Dense, read-only Zll auxiliary-score optimisation from rich parents.

The module deliberately keeps the scan at the compact-parent level.  It does
not materialise every threshold in ``splitByPt`` and does not use data to rank
candidate regions.  Rows retain the physical tagger, physical PCBT parent,
auxiliary score, pT scheme and pT bin so a score coordinate cannot be confused
with the calibrated response coordinate.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[2]
for item in (REPO, REPO / "Postprocess", REPO / "Fit/src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from diagnostics.fullstat_charm_study import _iter_sparse, _open_parent
from selection_catalogue import (
    ZLL_NATIVE_PT_INTERVALS,
    ZLL_PCBT_BY_RANK,
    ZLL_RAW_GN2_AXIS_HIGH,
    ZLL_RAW_GN2_AXIS_LOW,
    ZLL_RAW_GN2_AXIS_STEP,
    ZLL_SCORE_AXIS_STEP,
)
from zll_projection import (
    RAW_ZLL_TRUTH_PARENT,
    RAW_ZLL_TRUTH_VARIABLES,
    RAW_ZLL_AXIS,
    SHARED_ZLL_TRUTH_PARENT,
    SHARED_ZLL_TRUTH_VARIABLES,
    SHARED_ZLL_AXIS,
)


COMMON_PT_INTERVALS = ((20, 40), (40, 60), (60, 140), (140, 400))
FLAVOURS = ("light", "charm", "bottom")
TAGGERS = ("GN2v01", "GN2Flip")
PARENT_LABELS = tuple(item.label for item in ZLL_PCBT_BY_RANK.values())


@dataclass
class Histogram:
    sumw: np.ndarray
    sumw2: np.ndarray
    invalid: float = 0.0
    invalid2: float = 0.0

    @classmethod
    def make(cls, size: int) -> "Histogram":
        return cls(np.zeros(size, dtype=float), np.zeros(size, dtype=float))

    def add(self, index: int, sumw: float, sumw2: float) -> None:
        if 0 <= index < len(self.sumw):
            self.sumw[index] += sumw
            self.sumw2[index] += sumw2

    def add_invalid(self, sumw: float, sumw2: float) -> None:
        self.invalid += sumw
        self.invalid2 += sumw2


def _pt_label(value: float, scheme: str) -> str | None:
    intervals = ZLL_NATIVE_PT_INTERVALS if scheme == "native" else COMMON_PT_INTERVALS
    for low, high in intervals:
        if low <= value < high:
            return f"{low}_{high}"
    return None


def _pt_intervals(scheme: str):
    return ZLL_NATIVE_PT_INTERVALS if scheme == "native" else COMMON_PT_INTERVALS


def _neff(sumw: float, sumw2: float) -> float:
    if sumw2 <= 0.0 or not math.isfinite(sumw) or not math.isfinite(sumw2):
        return 0.0
    return sumw * sumw / sumw2


def _safe_fraction(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator else math.nan


def _compact_parent(path: Path, parent: str, variables):
    return _open_parent(path, parent, variables)


def _new_store():
    return {}


def _hist(store, key, size: int) -> Histogram:
    value = store.get(key)
    if value is None:
        value = Histogram.make(size)
        store[key] = value
    return value


def _record_source(store, path: Path, sample: str, *, score: bool, axis_step: float) -> tuple[float, ...]:
    parent_name = SHARED_ZLL_TRUTH_PARENT if score else RAW_ZLL_TRUTH_PARENT
    variables = SHARED_ZLL_TRUTH_VARIABLES if score else RAW_ZLL_TRUTH_VARIABLES
    axis_map = SHARED_ZLL_AXIS if score else RAW_ZLL_AXIS
    root_file, parent, key = _compact_parent(path, parent_name, variables)
    score_axis = parent.GetAxis(axis_map["score"] if score else axis_map["raw_b"])
    nscore = int(score_axis.GetNbins()) + 2
    centres = tuple(
        float(score_axis.GetBinCenter(index))
        for index in range(int(score_axis.GetNbins()) + 2)
    )
    try:
        for coordinates, values, sumw, sumw2 in _iter_sparse(parent, path, key):
            pt = values[axis_map["pt"]]
            schemes = ("native", "common")
            rank_values = {
                "GN2Flip": round(values[axis_map["flip_rank"]]),
                "GN2v01": round(values[axis_map["nominal_rank"]]),
            }
            flavour_code = round(values[axis_map["flavour"]])
            if flavour_code not in (0, 1, 2):
                continue
            flavour = FLAVOURS[flavour_code]
            status = round(values[axis_map["status"]])
            coordinate = int(coordinates[axis_map["score"] if score else axis_map["raw_b"]])
            for scheme in schemes:
                pt_label = _pt_label(pt, scheme)
                if pt_label is None:
                    continue
                for tagger, rank in rank_values.items():
                    if rank not in ZLL_PCBT_BY_RANK:
                        continue
                    parent_label = ZLL_PCBT_BY_RANK[rank].label
                    h = _hist(
                        store,
                        (sample, tagger, scheme, pt_label, parent_label, flavour),
                        nscore,
                    )
                    if status != 0:
                        h.add_invalid(sumw, sumw2)
                    else:
                        h.add(coordinate, sumw, sumw2)
    finally:
        parent.Delete()
        root_file.Close()
    return centres


def _aggregate(store, sample, tagger, scheme, parent_labels, flavour, pt=None):
    selected = []
    for parent in parent_labels:
        if pt is None:
            keys = (
                key for key in store
                if key[0] == sample and key[1] == tagger and key[2] == scheme
                and key[3] != "aggregate" and key[4] == parent and key[5] == flavour
            )
            selected.extend(store[key] for key in keys)
        else:
            key = (sample, tagger, scheme, pt, parent, flavour)
            if key in store:
                selected.append(store[key])
    if not selected:
        return None
    result = Histogram.make(len(selected[0].sumw))
    for item in selected:
        result.sumw += item.sumw
        result.sumw2 += item.sumw2
        result.invalid += item.invalid
        result.invalid2 += item.invalid2
    # Aggregation creates a new Histogram, so preserve the physical score
    # coordinate cache used by _state_values.  Falling back to array indices
    # here silently turns a score threshold into a bin-number threshold.
    if hasattr(selected[0], "centres"):
        result.centres = np.asarray(selected[0].centres, dtype=float)
    return result


def _state_values(histograms, threshold: float, *, raw: bool):
    valid = [item for item in histograms if item is not None]
    if not valid:
        return {"low": (0.0, 0.0), "high": (0.0, 0.0), "invalid": (0.0, 0.0)}
    low = high = low2 = high2 = invalid = invalid2 = 0.0
    for item in valid:
        centres = np.arange(len(item.sumw), dtype=float)
        # Store the actual score centres on the histogram as a private array
        # attribute at scan construction time.  Falling back to the coordinate
        # is only a guard for malformed diagnostic input.
        centres = getattr(item, "centres", centres)
        mask = centres < threshold
        low += float(np.sum(item.sumw[mask]))
        low2 += float(np.sum(item.sumw2[mask]))
        high += float(np.sum(item.sumw[~mask]))
        high2 += float(np.sum(item.sumw2[~mask]))
        invalid += item.invalid
        invalid2 += item.invalid2
    return {"low": (low, low2), "high": (high, high2), "invalid": (invalid, invalid2)}


def _composition_information(states, first: str, second: str) -> float:
    """Two-flavour Poisson information determinant used only for ranking."""
    matrix = np.zeros((2, 2), dtype=float)
    for state in ("low", "high"):
        y_first = states[state].get(first, (0.0, 0.0))[0]
        y_second = states[state].get(second, (0.0, 0.0))[0]
        total = y_first + y_second
        if total > 0.0:
            vector = np.array((y_first, y_second), dtype=float)
            matrix += np.outer(vector, vector) / total
    determinant = float(np.linalg.det(matrix))
    return max(determinant, 0.0) if math.isfinite(determinant) else 0.0


def _migration(nominal, alternative, first: str, second: str) -> float:
    shifts = []
    for state in ("low", "high"):
        n_first = nominal[state].get(first, (0.0, 0.0))[0]
        n_second = nominal[state].get(second, (0.0, 0.0))[0]
        a_first = alternative[state].get(first, (0.0, 0.0))[0]
        a_second = alternative[state].get(second, (0.0, 0.0))[0]
        n_fraction = _safe_fraction(n_first, n_first + n_second)
        a_fraction = _safe_fraction(a_first, a_first + a_second)
        if math.isfinite(n_fraction) and math.isfinite(a_fraction):
            shifts.append(abs(a_fraction - n_fraction) * 100.0)
    return max(shifts, default=0.0)


def _metric_row(nominal, alternative, *, tagger, parent, score, scheme, pt, threshold, mode):
    def composition(source):
        states = {state: {} for state in ("low", "high", "invalid")}
        for flavour in FLAVOURS:
            item = source.get(flavour)
            state_values = _state_values([item] if item else [], threshold, raw=mode == "raw_gn2")
            for state, pair in state_values.items():
                states[state][flavour] = pair
        return states

    nstates = composition(nominal)
    astates = composition(alternative)
    def total(states, state):
        return sum(states[state].get(flavour, (0.0, 0.0))[0] for flavour in FLAVOURS)

    def fractions(states, state):
        denominator = total(states, state)
        return {
            flavour: _safe_fraction(states[state].get(flavour, (0.0, 0.0))[0], denominator)
            for flavour in FLAVOURS
        }

    nominal_fractions = {state: fractions(nstates, state) for state in ("low", "high", "invalid")}
    alternative_fractions = {state: fractions(astates, state) for state in ("low", "high", "invalid")}
    if mode == "raw_gn2":
        signal, other = "bottom", "nonbottom"
        for states in (nstates, astates):
            for state in states:
                b = states[state].get("bottom", (0.0, 0.0))[0]
                nonb = sum(states[state].get(f, (0.0, 0.0))[0] for f in ("light", "charm"))
                states[state][other] = (nonb, 0.0)
        contrast = nominal_fractions["high"][signal] - nominal_fractions["low"][signal]
        info = _composition_information(nstates, signal, other)
    else:
        signal, other = "charm", "light"
        contrast = (
            _safe_fraction(nstates["high"][signal][0], nstates["high"].get(signal, (0.0, 0.0))[0] + nstates["high"].get(other, (0.0, 0.0))[0])
            - _safe_fraction(nstates["low"][signal][0], nstates["low"].get(signal, (0.0, 0.0))[0] + nstates["low"].get(other, (0.0, 0.0))[0])
        )
        info = _composition_information(nstates, signal, other)
    child_neff = []
    for state in ("low", "high"):
        child_neff.append(_neff(*sum_pairs(nstates[state][flavour] for flavour in FLAVOURS)))
    invalid_neff = _neff(*sum_pairs(nstates["invalid"][flavour] for flavour in FLAVOURS))
    row = {
        "physical_tagger": tagger,
        "physical_parent": parent,
        "auxiliary_score": "gn2v01_raw_b" if mode == "raw_gn2" else "gn2v01_c_vs_light",
        "mode": "binary",
        "pT_scheme": scheme,
        "pT_bin": pt,
        "threshold": threshold,
        "nominal_low_yield": total(nstates, "low"),
        "nominal_high_yield": total(nstates, "high"),
        "nominal_invalid_yield": total(nstates, "invalid"),
        "alternative_low_yield": total(astates, "low"),
        "alternative_high_yield": total(astates, "high"),
        "alternative_invalid_yield": total(astates, "invalid"),
        "low_neff": child_neff[0],
        "high_neff": child_neff[1],
        "invalid_neff": invalid_neff,
        "min_child_neff": min(child_neff),
        "low_signal_fraction": nominal_fractions["low"][signal],
        "high_signal_fraction": nominal_fractions["high"][signal],
        "composition_contrast": contrast,
        "information_proxy": info,
        "generator_migration_percent": _migration(nstates, astates, signal, other),
        "low_flavour_fractions": nominal_fractions["low"],
        "high_flavour_fractions": nominal_fractions["high"],
    }
    for state in ("low", "high", "invalid"):
        for flavour in FLAVOURS:
            row[f"nominal_{state}_{flavour}_fraction"] = nominal_fractions[state][flavour]
            row[f"alternative_{state}_{flavour}_fraction"] = alternative_fractions[state][flavour]
    for flavour in FLAVOURS:
        row[f"{flavour}_fraction_contrast"] = nominal_fractions["high"][flavour] - nominal_fractions["low"][flavour]
    row["bottom_enrichment"] = row["bottom_fraction_contrast"]
    row["c_over_cl_low"] = _safe_fraction(nstates["low"].get("charm", (0.0, 0.0))[0], nstates["low"].get("charm", (0.0, 0.0))[0] + nstates["low"].get("light", (0.0, 0.0))[0])
    row["c_over_cl_high"] = _safe_fraction(nstates["high"].get("charm", (0.0, 0.0))[0], nstates["high"].get("charm", (0.0, 0.0))[0] + nstates["high"].get("light", (0.0, 0.0))[0])
    row["c_over_cl_contrast"] = row["c_over_cl_high"] - row["c_over_cl_low"]
    return row


def sum_pairs(pairs):
    # ``pairs`` is commonly a generator over flavours.  Consuming it once for
    # each component would leave the second sum empty and make every Neff
    # appear to be zero.
    sumw = sumw2 = 0.0
    for pair in pairs:
        sumw += pair[0]
        sumw2 += pair[1]
    return sumw, sumw2


def _csv(path: Path, rows):
    if not rows:
        raise RuntimeError(f"Refusing to write empty diagnostic table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = []
    for row in rows:
        for key in row:
            if key not in fields and not isinstance(row[key], dict):
                fields.append(key)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _balanced_score(row):
    contrast = abs(float(row.get("composition_contrast", 0.0)))
    info = max(float(row.get("information_proxy", 0.0)), 0.0)
    neff = max(float(row.get("min_child_neff", 0.0)), 0.0)
    migration = max(float(row.get("generator_migration_percent", 0.0)), 0.0)
    return contrast * math.sqrt(info + 1e-12) * min(1.0, neff / 100.0) / (1.0 + migration / 100.0)


def _thresholds(edges, low, high):
    values = sorted({round(float(x), 10) for x in edges if low < float(x) < high})
    return values


def _attach_centres(store, centres):
    for item in store.values():
        # Histogram instances are intentionally mutable only for this local
        # diagnostic coordinate cache; physics contents remain numeric arrays.
        item.centres = np.asarray(centres, dtype=float)


def _scan(mode, nominal_files, alternative_files, output):
    raw = mode == "raw_gn2"
    nominal_store = _new_store(); alternative_store = _new_store()
    edge_values = None
    for sample, paths, store in (("nominal", nominal_files, nominal_store), ("alternative", alternative_files, alternative_store)):
        for path in paths:
            print(f"reading {mode} {sample}: {path}", flush=True)
            edges = _record_source(store, Path(path), sample, score=not raw, axis_step=ZLL_RAW_GN2_AXIS_STEP if raw else ZLL_SCORE_AXIS_STEP)
            if edge_values is None: edge_values = edges
            elif tuple(edge_values) != tuple(edges): raise RuntimeError("incompatible score axes across inputs")
    # The edge list is not enough to map coordinate bins, so use the exact
    # source axis centres for evaluation.  Regular axis conventions are part of
    # the maintained parent contract.
    if raw:
        thresholds = _thresholds(np.arange(ZLL_RAW_GN2_AXIS_LOW, ZLL_RAW_GN2_AXIS_HIGH + 0.5 * ZLL_RAW_GN2_AXIS_STEP, ZLL_RAW_GN2_AXIS_STEP), ZLL_RAW_GN2_AXIS_LOW, ZLL_RAW_GN2_AXIS_HIGH)
    else:
        thresholds = _thresholds(np.arange(0.0, 1.0 + 0.5 * ZLL_SCORE_AXIS_STEP, ZLL_SCORE_AXIS_STEP), 0.0, 1.0)
    centres = np.asarray(edge_values, dtype=float)
    _attach_centres(nominal_store, centres); _attach_centres(alternative_store, centres)
    rows=[]
    for tagger in TAGGERS:
        for scheme in ("native", "common"):
            for parent in PARENT_LABELS:
                for threshold in thresholds:
                    nominal = {}
                    alternative = {}
                    for flavour in FLAVOURS:
                        nominal[flavour] = _aggregate(nominal_store, "nominal", tagger, scheme, (parent,), flavour)
                        alternative[flavour] = _aggregate(alternative_store, "alternative", tagger, scheme, (parent,), flavour)
                    if not any(nominal.values()): continue
                    rows.append(_metric_row(nominal, alternative, tagger=tagger, parent=parent, score="", scheme=scheme, pt="aggregate", threshold=threshold, mode=mode))
                    for pt in (f"{lo}_{hi}" for lo,hi in _pt_intervals(scheme)):
                        nominal_pt={f:_aggregate(nominal_store,"nominal",tagger,scheme,(parent,),f,pt=pt) for f in FLAVOURS}
                        alternative_pt={f:_aggregate(alternative_store,"alternative",tagger,scheme,(parent,),f,pt=pt) for f in FLAVOURS}
                        if any(nominal_pt.values()):
                            rows.append(_metric_row(nominal_pt,alternative_pt,tagger=tagger,parent=parent,score="",scheme=scheme,pt=pt,threshold=threshold,mode=mode))
    for row in rows:
        row["balanced_score"] = _balanced_score(row)
    return rows, nominal_store, alternative_store, thresholds


def _subset_rows(nominal_store, alternative_store, thresholds, mode):
    rows=[]
    for tagger in TAGGERS:
        for scheme in ("native", "common"):
            for threshold in thresholds:
                for mask in range(1, 1 << len(PARENT_LABELS)):
                    parents=tuple(PARENT_LABELS[i] for i in range(len(PARENT_LABELS)) if mask & (1<<i))
                    nominal={f:_aggregate(nominal_store,"nominal",tagger,scheme,parents,f) for f in FLAVOURS}
                    alternative={f:_aggregate(alternative_store,"alternative",tagger,scheme,parents,f) for f in FLAVOURS}
                    if not any(nominal.values()): continue
                    row=_metric_row(nominal,alternative,tagger=tagger,parent=",".join(parents),score="",scheme=scheme,pt="aggregate",threshold=threshold,mode=mode)
                    row["parent_count"]=len(parents); row["parent_subset"]=",".join(parents); row["balanced_score"]=_balanced_score(row)
                    rows.append(row)
    return rows


def _plot_raw(rows, output):
    for tagger in TAGGERS:
        subset=[r for r in rows if r['physical_tagger']==tagger and r['pT_scheme']=='native' and r['pT_bin']=='aggregate']
        subset.sort(key=lambda r:r['threshold'])
        if not subset: continue
        x=[r['threshold'] for r in subset]
        fig,axes=plt.subplots(3,1,figsize=(7.5,7.8),sharex=True)
        axes[0].plot(x,[r['low_signal_fraction'] for r in subset],label='low b fraction')
        axes[0].plot(x,[r['high_signal_fraction'] for r in subset],label='high b fraction')
        axes[0].plot(x,[r['composition_contrast'] for r in subset],label='high − low')
        axes[1].plot(x,[r['low_neff'] for r in subset],label='low')
        axes[1].plot(x,[r['high_neff'] for r in subset],label='high')
        axes[1].plot(x,[r['min_child_neff'] for r in subset],label='minimum')
        axes[1].set_yscale('log')
        axes[2].plot(x,[r['generator_migration_percent'] for r in subset],label='composition migration')
        for ax in axes: ax.grid(alpha=.2); ax.legend(frameon=False,fontsize=8)
        axes[0].set_ylabel('bottom fraction / contrast'); axes[1].set_ylabel('N_eff'); axes[2].set(xlabel='raw GN2v01 b threshold',ylabel='migration [%]')
        axes[2].axvline(3.5,color='black',ls='--',lw=.8,label='reference 3.5')
        fig.suptitle(f'Zll {tagger} PCBT65 raw-GN2 threshold scan')
        fig.tight_layout(); fig.savefig(output/f'zll_raw65_threshold_scan_{tagger}.png',dpi=160); plt.close(fig)


def _plot_cvslight(rows, subsets, output):
    for tagger in TAGGERS:
        parent_rows=[r for r in rows if r['physical_tagger']==tagger and r['pT_scheme']=='native' and r['pT_bin']=='aggregate']
        if parent_rows:
            parents=list(PARENT_LABELS); thresholds=sorted({r['threshold'] for r in parent_rows})
            matrix=np.full((len(parents),len(thresholds)),np.nan)
            for r in parent_rows: matrix[parents.index(r['physical_parent']),thresholds.index(r['threshold'])]=r['composition_contrast']
            fig,ax=plt.subplots(figsize=(8,4.6)); im=ax.imshow(matrix,aspect='auto',origin='lower',cmap='coolwarm'); fig.colorbar(im,ax=ax,label='c/(c+l) high − low'); ax.set(yticks=np.arange(len(parents)),yticklabels=parents,xticks=np.arange(0,len(thresholds),max(1,len(thresholds)//8)),xticklabels=[f'{thresholds[i]:.2f}' for i in range(0,len(thresholds),max(1,len(thresholds)//8))],xlabel='c_vs_light threshold',ylabel='physical PCBT parent'); fig.tight_layout(); fig.savefig(output/f'cvslight_parent_summary_{tagger}.png',dpi=160); plt.close(fig)
        subset_rows=[r for r in subsets if r['physical_tagger']==tagger and r['pT_scheme']=='native']
        if subset_rows:
            best_by_size=[]
            for size in range(1,7):
                choices=[r for r in subset_rows if r['parent_count']==size]
                if choices: best_by_size.append(max(choices,key=lambda r:r['balanced_score']))
            fig,ax=plt.subplots(figsize=(7.2,4.2)); ax.plot([r['parent_count'] for r in best_by_size],[r['balanced_score'] for r in best_by_size],'o-'); ax.set(xlabel='number of physical parents',ylabel='best balanced proxy',title=f'Zll {tagger} c_vs_light subset proxy'); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(output/f'cvslight_parent_subset_gain_{tagger}.png',dpi=160); plt.close(fig)


def run(nominal_files, alternative_files, output: Path):
    output=Path(output); output.mkdir(parents=True,exist_ok=True)
    raw_rows, raw_nominal, raw_alternative, raw_thresholds=_scan('raw_gn2',nominal_files,alternative_files,output)
    cvl_rows, cvl_nominal, cvl_alternative, cvl_thresholds=_scan('c_vs_light',nominal_files,alternative_files,output)
    raw_dir=output/'raw65'; cvl_dir=output/'cvslight'; raw_dir.mkdir(exist_ok=True); cvl_dir.mkdir(exist_ok=True)
    _csv(raw_dir/'zll_raw65_threshold_scan.csv',raw_rows)
    raw_rank=[r for r in raw_rows if r['pT_scheme']=='native' and r['pT_bin']=='aggregate']
    _csv(raw_dir/'zll_raw65_candidate_ranking.csv',sorted(raw_rank,key=lambda r:r['balanced_score'],reverse=True))
    raw_pt_stability = [
        row for row in raw_rows
        if row['pT_bin'] != 'aggregate'
        and any(math.isclose(float(row['threshold']), reference, abs_tol=1.0e-9)
                for reference in (3.5, 0.6))
    ]
    _csv(raw_dir/'zll_raw65_pt_stability.csv', raw_pt_stability)
    _csv(cvl_dir/'zll_cvslight_parent_threshold_scan.csv',cvl_rows)
    cvl_subsets=_subset_rows(cvl_nominal,cvl_alternative,cvl_thresholds,'c_vs_light')
    _csv(cvl_dir/'zll_cvslight_subset_scan.csv',cvl_subsets)
    cvl_rank=[r for r in cvl_rows if r['pT_scheme']=='native' and r['pT_bin']=='aggregate']
    _csv(cvl_dir/'zll_cvslight_parent_ranking.csv',sorted(cvl_rank,key=lambda r:r['balanced_score'],reverse=True))
    cvl_pt_stability = [
        row for row in cvl_rows
        if row['pT_bin'] != 'aggregate'
        and math.isclose(float(row['threshold']), 0.90, abs_tol=1.0e-9)
    ]
    _csv(cvl_dir/'zll_cvslight_pt_stability.csv', cvl_pt_stability)
    _plot_raw(raw_rows,raw_dir); _plot_cvslight(cvl_rows,cvl_subsets,cvl_dir)
    summary={'nominal_files':[str(x) for x in nominal_files],'alternative_files':[str(x) for x in alternative_files],'raw65':{'threshold_count':len(raw_thresholds),'reference_threshold':3.5,'rows':len(raw_rows)},'c_vs_light':{'threshold_count':len(cvl_thresholds),'reference_threshold':0.88,'rows':len(cvl_rows),'subset_rows':len(cvl_subsets)},'outputs':[str(output/'raw65'),str(output/'cvslight')]}
    (output/'zll_optimisation_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nominal',action='append',type=Path,required=True)
    parser.add_argument('--alternative',action='append',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args(argv)
    if len(args.nominal)!=len(args.alternative): parser.error('--nominal and --alternative must have equal lengths')
    print(json.dumps(run(args.nominal,args.alternative,args.output),indent=2))
    return 0


if __name__=='__main__':
    raise SystemExit(main())
