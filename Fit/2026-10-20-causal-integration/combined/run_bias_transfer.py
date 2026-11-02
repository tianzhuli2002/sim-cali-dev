#!/usr/bin/env python3
"""Linearised combined ttbar+Zll bias transfer at a common SF reference.

This combines independent likelihood blocks from the validated standalone
workspaces.  It releases the SFs fixed by the standalone fits and identifies
same-named SF coordinates across topologies.  All other floating parameters
are placed at their nominal source values (unit multiplicative factors,
zero-centred shape nuisances), then profiled jointly as topology-local terms.

The observed generator stresses are the existing workspace Asimov data minus
the corresponding nominal-template prediction at that common reference point.
This is a first-order transfer study, not an exact simultaneous TREx fit.
"""
from __future__ import annotations

import argparse
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FIT = HERE.parents[1]
sys.path.insert(0, str(FIT / "2026-10-20-causal-integration/tools"))
sys.path.insert(0, str(FIT / "2026-10-20-causal-integration/z"))
sys.path.insert(0, str(FIT / "2026-10-20-causal-integration/w"))
from linear_projection import LinearFit  # noqa: E402
import zll_cv_analysis as zca  # noqa: E402
import analyze_zll_causal_oracles as zoracle  # noqa: E402
import ttbar_closure as ttc  # noqa: E402
import w_likelihood_directions as wld  # noqa: E402

REF = Path("/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20")
TT_IDS = {"Sherpa": "tt_sh_bnf3", "Herwig": "tt_hw_bnf3"}
Z_IDS = {
    "MadGraph": "zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0",
    "Powheg": "zll_causal_sherpa_powheg_cvslall_hier3_sf65_start_1p0",
}
Z_RUNS = FIT / "2026-10-18-causal-physics-next/runs"
Z_WPS = ("90", "85", "77", "70", "65")
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
SF_RE = re.compile(r"^SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$")
W_DECOMP = HERE.parent / "w/results/W_MIXTURE_WITHINM_DECOMPOSITION.csv"


def standalone_paths(topology: str, source: str):
    if topology == "ttbar":
        job = TT_IDS[source]
        sub = REF / job / "trex" / f"SIM_CAL_GN2v01_PCBT_HyPER_{job}"
    else:
        job = Z_IDS[source]
        sub = Z_RUNS / job / "trex" / f"SIM_CAL_GN2v01_PCBT_HyPER_{job}"
    return (
        sub / "RooStats" / f"{sub.name}_combined_{sub.name}_model.root",
        sub / "Fits" / f"{sub.name}.root",
    )


def read_linearfit(topology: str, source: str) -> LinearFit:
    ws, fit = standalone_paths(topology, source)
    if not ws.is_file() or not fit.is_file():
        raise FileNotFoundError(f"Missing validated {topology}/{source} workspace or fit: {ws} ; {fit}")
    out = LinearFit(ws, fit)
    if out.fit_status != 0 or out.cov_qual != 3:
        raise RuntimeError(f"Unhealthy source fit {topology}/{source}: status={out.fit_status}, covQual={out.cov_qual}")
    return out


def sf_names(L: LinearFit) -> list[str]:
    return sorted(v.GetName() for v in L.ws.allVars() if SF_RE.match(v.GetName()))


def source_nominal(v) -> float:
    """Nominal source value for supported fit nuisance names; fail on unknowns."""
    name = v.GetName()
    if SF_RE.match(name):
        return 1.0
    if re.search(r"(^|_)(alpha|theta)(_|$)", name, re.IGNORECASE):
        return 0.0
    if name.startswith(("Norm_", "Ratio_", "gamma_", "gammaStat_", "stat_")):
        return 1.0
    # Some channel-specific normalisation factors have physics names (for
    # example WAntiMigration_b) but are positive multiplicative coordinates.
    # Accept the unit point only when positivity makes that interpretation
    # unambiguous; otherwise require an explicit name rule above.
    if v.getMin() > 0.0 and v.getMin() <= 1.0 <= v.getMax():
        return 1.0
    raise RuntimeError(f"No explicit nominal source value rule for floating parameter {name}")


@dataclass
class Block:
    topology: str
    source: str
    fit: LinearFit
    sf_names: list[str]
    local_names: list[str]
    coords: list[str]
    samples: dict
    mu: np.ndarray
    J: np.ndarray
    K: np.ndarray
    data: np.ndarray


def make_block(topology: str, source: str) -> Block:
    L = read_linearfit(topology, source)
    sfs = sf_names(L)
    sf_set = set(sfs)
    local = [name for name in L.params if name not in sf_set]
    # Restore explicit source-reference values and release physical SFs that
    # were fixed in the standalone channel fit.
    for name in L.params:
        v = L.ws.var(name)
        if name in sf_set:
            v.setVal(1.0)
        else:
            v.setVal(source_nominal(v))
    for name in sfs:
        v = L.ws.var(name)
        if not v:
            raise RuntimeError(f"workspace SF is missing: {name}")
        v.setVal(1.0)
        v.setConstant(False)

    # Evaluate every sample at the same physical reference point.
    samples = L.sample_yields()
    mu = L.total(samples)
    data = L.data.copy()
    # The component stress uses the observed generator Asimov in the saved
    # workspace.  Replacing it with mu produces a nominal/reference closure.

    # Same SF identifier is a shared global coordinate.  Every other fit
    # parameter remains local to this topology and its source model.
    vars_by_name = {name: L.ws.var(name) for name in (*sfs, *local)}
    deps_by_name = {
        name: [ch for ch in L.channels if L.ws.pdf(f'{ch}_model').dependsOn(vars_by_name[name])]
        for name in vars_by_name
    }
    coords = [f"SF|{name}" for name in sfs] + [f"{topology}|{name}" for name in local]
    J = np.zeros((L.nbins, len(coords)))
    for p, coord in enumerate(coords):
        name = coord.partition("|")[2]
        v = vars_by_name[name]
        x0 = float(v.getVal())
        # Shape nuisance derivatives are evaluated symmetrically around zero;
        # all other factors use a relative step around their nominal source.
        h = 1e-3 if x0 == 0.0 else 1e-3 * max(abs(x0), 0.01)
        if x0 - h < v.getMin():
            lo, hi = x0, x0 + h
        elif x0 + h > v.getMax():
            lo, hi = x0 - h, x0
        else:
            lo, hi = x0 - h, x0 + h
        v.setVal(lo)
        deps = deps_by_name[name]
        low_y = {ch: L._channel_sample_yields(ch) for ch in deps}
        v.setVal(hi)
        high_y = {ch: L._channel_sample_yields(ch) for ch in deps}
        v.setVal(x0)
        span = hi - lo
        for ch in deps:
            o = L.offsets[ch]
            J[o:o + len(L.width[ch]), p] = (
                np.sum(high_y[ch], axis=0) - np.sum(low_y[ch], axis=0)
            ) / span

    # Constraint curvature is only attached to existing local floated terms.
    local_k = L.constraint_curvature()
    K = np.zeros(len(coords))
    local_pos = {name: len(sfs) + i for i, name in enumerate(local)}
    for i, name in enumerate(L.params):
        if name in local_pos:
            K[local_pos[name]] = local_k[i]
    # Restore the reference expectation after the last finite difference.
    samples = L.sample_yields()
    mu = L.total(samples)
    return Block(topology, source, L, sfs, local, coords, samples, mu, J, K, data)


@dataclass
class JointModel:
    coords: list[str]
    offsets: dict[str, int]
    blocks: dict[str, Block]
    mu: np.ndarray
    J: np.ndarray
    F: np.ndarray


def combine_blocks(blocks: dict[str, Block]) -> JointModel:
    coords = []
    for block in blocks.values():
        for c in block.coords:
            global_name = c.partition("|")[2] if c.startswith("SF|") else c
            if global_name not in coords:
                coords.append(global_name)
    offsets = {}
    total_bins = 0
    for key, block in blocks.items():
        offsets[key] = total_bins
        total_bins += block.fit.nbins
    J = np.zeros((total_bins, len(coords)))
    mu = np.zeros(total_bins)
    K = np.zeros(len(coords))
    for key, block in blocks.items():
        off = offsets[key]
        mu[off:off + block.fit.nbins] = block.mu
        for j, cname in enumerate(block.coords):
            global_name = cname.partition("|")[2] if cname.startswith("SF|") else cname
            k = coords.index(global_name)
            J[off:off + block.fit.nbins, k] += block.J[:, j]
            K[k] += block.K[j]
    W = 1.0 / np.clip(mu, 1e-12, None)
    F = J.T @ (W[:, None] * J) + np.diag(K)
    return JointModel(coords, offsets, blocks, mu, J, F)


def make_stress(joint: JointModel, selections: dict[str, str | None]) -> np.ndarray:
    """Compose independent source residuals by topology; None means closure."""
    delta = np.zeros(len(joint.mu))
    for key, source in selections.items():
        if source is None:
            continue
        block = joint.blocks[key]
        if source != block.source:
            raise RuntimeError(f"stress source {source} does not match model block {key}/{block.source}")
        off = joint.offsets[key]
        delta[off:off + block.fit.nbins] = block.data - block.mu
    return delta


def augment(joint: JointModel, delta: np.ndarray, directions: list[tuple[str, np.ndarray, float]]):
    """Profile source-template directions; prior precision is supplied per mode."""
    J = joint.J
    W = 1.0 / np.clip(joint.mu, 1e-12, None)
    D = np.column_stack([d for _, d, _ in directions]) if directions else np.zeros((len(mu := joint.mu), 0))
    P = np.diag([p for _, _, p in directions]) if directions else np.zeros((0, 0))
    A = np.block([
        [joint.F, J.T @ (W[:, None] * D)],
        [D.T @ (W[:, None] * J), D.T @ (W[:, None] * D) + P],
    ]) if directions else joint.F
    score = np.concatenate([J.T @ (W * delta), D.T @ (W * delta)]) if directions else J.T @ (W * delta)
    eig = np.linalg.eigvalsh(A)
    if eig[0] <= max(eig[-1] * 1e-12, 1e-12):
        raise RuntimeError(f"joint Fisher matrix is singular/ill-conditioned: min={eig[0]:.3g}, max={eig[-1]:.3g}")
    cov = np.linalg.inv(A)
    shift = cov @ score
    return shift, cov, eig


def z_charm_directions(block: Block, T, B) -> dict[str, np.ndarray]:
    """Build parent-preserving Z+jets charm C×V stress directions in workspace bins."""
    L = block.fit
    # Keep L.delta_mu's source sample scaling at the common nominal point.
    L.mu_samples = [block.samples[ch] for ch in L.channels]
    L.mu_samples = {ch: block.samples[ch] for ch in L.channels}
    L.mu = block.mu
    # The current candidate is a source-derived logit tilt for normal WP
    # parents only; HIER3 stays untouched.  A unit amplitude is the first-order
    # PW-vs-Sherpa source difference while each parent total remains fixed.
    powheg = {}
    mg = {}
    for (flav, low, high, kind, _wp), regions in zca.parents().items():
        if flav != "c" or kind != "normal":
            continue
        vS, _ = zca.cat_vector(T, "Sherpa", flav, low, high, regions)
        vPW, _ = zca.cat_vector(T, "Powheg", flav, low, high, regions)
        vMG, _ = zca.cat_vector(T, "MadGraph", flav, low, high, regions)
        nchild = len(regions)
        total = float(vS.sum())
        if total <= 0 or np.any(vS <= 0) or np.any(vPW <= 0) or np.any(vMG <= 0):
            raise RuntimeError(f"non-positive C×V source probability in charm parent {low}-{high}/{kind}/{_wp}")
        pS = (vS / total).reshape(nchild, 3)
        for vAlt, target in ((vPW, powheg), (vMG, mg)):
            pAlt = (vAlt / vAlt.sum()).reshape(nchild, 3)
            log_ratio = np.log(pAlt / pS)
            tangent = total * pS * (log_ratio - np.sum(pS * log_ratio))
            for i, region in enumerate(regions):
                target[(flav, low, high, region)] = tangent[i]
    one = zca.relative_changes(L, T, B, powheg)
    mg_delta = zca.relative_changes(L, T, B, mg)
    return {
        "Z_CV_c_Powheg": one,
        "Z_CV_c_common": 0.5 * (one + mg_delta),
        "Z_CV_c_difference": 0.5 * (one - mg_delta),
    }


def w_composition_direction(block: Block) -> np.ndarray:
    """Interim epsilon-neutral Herwig→Pythia selected-pair composition mode."""
    if not W_DECOMP.is_file():
        raise FileNotFoundError(W_DECOMP)
    table = pd.read_csv(W_DECOMP)
    table = table[table.alternative.eq("HerwigSL")]
    cell = {"20_40": "2040", "40_60": "4060", "60_140": "60140", "140_400": "140400"}
    source = {}
    for _, row in table.iterrows():
        if row.P_alt <= 0:
            raise RuntimeError(f"non-positive source pair probability for {row.pair}/{row.W1_pt}/{row.W2_pt}")
        key = (row.pair, cell[row.W1_pt], cell[row.W2_pt])
        source[key] = (row.P_pythia - row.P_alt) / row.P_alt
    relative = {}
    for ch in block.fit.channels:
        for sample in block.fit.samples[ch]:
            match = wld.SAMPLE.fullmatch(sample)
            if not match:
                continue
            key = (match["pair"], match["c1"], match["c2"])
            if key in source:
                relative[(ch, sample)] = source[key]
    if not relative:
        raise RuntimeError(f"no W-probe samples matched source composition direction in {block.source}")
    block.fit.mu_samples = block.samples
    return block.fit.delta_mu(relative)


def w_response_direction(block: Block) -> tuple[np.ndarray, str]:
    """Use the exact corrected W-B response API when it is available."""
    try:
        import wb_portability as wb  # noqa: PLC0415
    except ImportError:
        wb = None
    if wb is not None and hasattr(wb, "response_delta"):
        delta = wb.response_delta(block.fit, target_source=block.source)
        delta = np.asarray(delta, dtype=float)
        if delta.shape != (block.fit.nbins,) or not np.all(np.isfinite(delta)):
            raise RuntimeError(f"invalid exact W-B response for {block.source}: {delta.shape}")
        return delta, "W_B_CORRECTED_ALLFILES"
    return w_composition_direction(block), "W_SOURCE_PAIR_COMPOSITION_INTERIM"


def direct_truths():
    tt = {g: ttc.truth(g.lower()) for g in ("Herwig", "Sherpa")}
    z = {g: zoracle.load_direct_truth() for g in ("MadGraph", "Powheg")}
    return tt, z


def canonical_truth(gen: str, name: str, tt_truth, z_truth):
    m = SF_RE.match(name)
    flav, wp, lo, hi = m.groups()
    if gen in tt_truth:
        return float(tt_truth[gen][name]) if name in tt_truth[gen] else None
    if gen in z_truth:
        # direct Z truth table stores exact (generator,pT,flavour,WP) keys
        table = z_truth[gen]
        key = (gen, int(lo), int(hi), flav, wp)
        return float(table[key]) if key in table else None
    return None


def build_blocks():
    # The model blocks are the nominal templates for each stress: Herwig or
    # corrected Sherpa in ttbar, Sherpa in Zll.  Generator Asimovs supply the
    # stress data, while nuisance parameters remain at source nominal values.
    return {
        "tt_herwig": make_block("ttbar", "Herwig"),
        "tt_sherpa": make_block("ttbar", "Sherpa"),
        "z_mg": make_block("zll", "MadGraph"),
        "z_pw": make_block("zll", "Powheg"),
    }


def scenario_rows(outdir: Path):
    blocks = build_blocks()
    T, B = zca.load_templates()
    zdirs = z_charm_directions(blocks["z_mg"], T, B)
    # Source-labelled rows are retained separately to show whether the
    # topology-specific direct truths are mutually compatible.
    tt_truth, z_truth = direct_truths()
    scenarios = {
        "C0": ("tt_sherpa", "z_mg", None, None),
        "C1": ("tt_herwig", "z_mg", "Herwig", "MadGraph"),
        "C2": ("tt_sherpa", "z_mg", "Sherpa", "MadGraph"),
        "C3": ("tt_sherpa", "z_pw", None, "Powheg"),
        "C4": ("tt_herwig", "z_pw", "Herwig", "Powheg"),
    }
    all_rows = []; summary_rows = []
    for sid, (tt_key, z_key, tt_stress, z_stress) in scenarios.items():
        for arch in ("A0", "AW", "AZ", "AWZ"):
            selected_blocks = {"tt": blocks[tt_key], "z": blocks[z_key]}
            joint = combine_blocks(selected_blocks)
            delta = make_stress(joint, {
                "tt": selected_blocks["tt"].source if tt_stress else None,
                "z": selected_blocks["z"].source if z_stress else None,
            })
            dirs = []
            if arch in ("AW", "AWZ"):
                wlocal, w_direction_name = w_response_direction(selected_blocks["tt"])
                wd = np.zeros(len(joint.mu)); off = joint.offsets["tt"]
                wd[off:off + selected_blocks["tt"].fit.nbins] = wlocal
                dirs.append((f"theta_W_{w_direction_name}", wd, 1.0))
            else:
                w_direction_name = "not_in_architecture"
            if arch in ("AZ", "AWZ"):
                zblock = selected_blocks["z"]
                zoffset = joint.offsets["z"]
                dlocal = zdirs["Z_CV_c_Powheg"]
                d = np.zeros(len(joint.mu)); d[zoffset:zoffset + zblock.fit.nbins] = dlocal
                # Provisional unit Gaussian prior; the exact candidate fit sets
                # the final constraint width.
                dirs.append(("theta_Z_CV_c_Powheg", d, 1.0))
            shift, cov, eig = augment(joint, delta, dirs)
            nsf = len(joint.coords)
            coord_ix = {name: i for i, name in enumerate(joint.coords)}
            nuisance_offset = joint.J.shape[1]
            errors = np.sqrt(np.diag(cov))
            sf_positions = {name: i for name, i in coord_ix.items() if SF_RE.match(name)}
            cross_flavour_corr = {}
            for left, right in (("b", "c"), ("b", "l"), ("c", "l")):
                values = []
                for a, ia in sf_positions.items():
                    fa = SF_RE.match(a).group(1)
                    if fa != left:
                        continue
                    for b, ib in sf_positions.items():
                        fb = SF_RE.match(b).group(1)
                        if fb != right:
                            continue
                        values.append(cov[ia, ib] / math.sqrt(cov[ia, ia] * cov[ib, ib]))
                cross_flavour_corr[f"max_abs_corr_SF{left}_SF{right}"] = max(map(abs, values)) if values else np.nan
            sf_error_ratio = {}
            if arch == "A0":
                scenario_rows_baseline_errors = {
                    name: errors[i] for name, i in coord_ix.items() if SF_RE.match(name)
                }
            else:
                # The architecture loop always evaluates baseline first.
                sf_error_ratio = {
                    name: errors[i] / scenario_rows_baseline_errors[name]
                    for name, i in coord_ix.items() if SF_RE.match(name)
                }
            max_corr = 0.0; max_corr_name = ""
            theta_wz_corr = np.nan
            for ni, (nname, _, _) in enumerate(dirs):
                alpha_i = nuisance_offset + ni
                for sfname in [x for x in joint.coords if SF_RE.match(x)]:
                    si = coord_ix[sfname]
                    corr = cov[alpha_i, si] / math.sqrt(cov[alpha_i, alpha_i] * cov[si, si])
                    if abs(corr) > abs(max_corr):
                        max_corr, max_corr_name = corr, f"{nname}:{sfname}"
            if len(dirs) == 2:
                wi = nuisance_offset + next(i for i, (n, _, _) in enumerate(dirs) if n.startswith("theta_W"))
                zi = nuisance_offset + next(i for i, (n, _, _) in enumerate(dirs) if n.startswith("theta_Z"))
                theta_wz_corr = cov[wi, zi] / math.sqrt(cov[wi, wi] * cov[zi, zi])
            # Data-only identifiability after profiling the physical parameters.
            # A value near zero means the response is absorbed by SF/NF terms;
            # the Gaussian prior above must not be mistaken for data constraint.
            if dirs:
                D = np.column_stack([d for _, d, _ in dirs])
                W = 1.0 / np.clip(joint.mu, 1e-12, None)
                conditional = D.T @ (W[:, None] * D) - (D.T @ (W[:, None] * joint.J)) @ np.linalg.solve(
                    joint.F, joint.J.T @ (W[:, None] * D))
                conditional = 0.5 * (conditional + conditional.T)
                mode_data_errors = [float(1 / math.sqrt(x)) if x > 1e-12 else math.inf for x in np.diag(conditional)]
            else:
                conditional = np.zeros((0, 0)); mode_data_errors = []
            # Keep per-topology truths independent.  C0 is a direct nominal
            # reference; generator stress truths are supplied by their own
            # source topology and do not get hidden in a combined weighted ratio.
            truth_tt_name = tt_stress
            truth_z_name = z_stress
            group_stats = {"ttbar": {}, "zll": {}}
            for coord, i in coord_ix.items():
                m = SF_RE.match(coord)
                if not m:
                    continue
                flav = m.group(1)
                truth_tt = canonical_truth(truth_tt_name, coord, tt_truth, z_truth) if truth_tt_name else 1.0
                truth_z = canonical_truth(truth_z_name, coord, tt_truth, z_truth) if truth_z_name else 1.0
                val = float(1.0 + shift[i])
                err = float(errors[i])
                pt = f"{m.group(3)}_{m.group(4)}"
                all_rows.append({
                    "scenario": sid, "architecture": arch, "sf": coord,
                    "w_direction": w_direction_name,
                    "fit_value": val, "fit_error": err,
                    "truth_ttbar": truth_tt, "pull_ttbar": (val - truth_tt) / err if truth_tt is not None else np.nan,
                    "truth_zll": truth_z, "pull_zll": (val - truth_z) / err if truth_z is not None else np.nan,
                    "ttbar_stress": truth_tt_name or "reference",
                    "zll_stress": truth_z_name or "reference",
                    "nuisance_amplitudes": ";".join(f"{n}={shift[nuisance_offset+j]:.5g}+-{errors[nuisance_offset+j]:.5g}" for j, (n, _, _) in enumerate(dirs)),
                    "sf_error_ratio_vs_baseline": sf_error_ratio.get(coord, 1.0),
                    "theta_W_data_only_error": next((mode_data_errors[j] for j, (n, _, _) in enumerate(dirs) if n.startswith("theta_W")), np.nan),
                    "theta_Z_data_only_error": next((mode_data_errors[j] for j, (n, _, _) in enumerate(dirs) if n.startswith("theta_Z")), np.nan),
                    "theta_W_theta_Z_corr": theta_wz_corr,
                    **cross_flavour_corr,
                    "max_abs_nuisance_sf_corr": abs(max_corr), "max_corr_pair": max_corr_name,
                    "fisher_min_eigenvalue": float(eig[0]), "fisher_max_eigenvalue": float(eig[-1]),
                    "fit_kind": "LINEARISED", "fit_status": "not_applicable", "covQual": "not_applicable",
                })
                topology_truths = []
                if sid == "C0":
                    topology_truths.extend((("ttbar", (val - 1.0) / err), ("zll", (val - 1.0) / err)))
                if truth_tt_name and truth_tt is not None:
                    topology_truths.append(("ttbar", (val - truth_tt) / err))
                if truth_z_name and truth_z is not None:
                    topology_truths.append(("zll", (val - truth_z) / err))
                for topology, pull in topology_truths:
                    group_stats[topology].setdefault(flav, []).append(pull)
            for topology, flavours in group_stats.items():
                for flav, pulls in flavours.items():
                    if pulls:
                        summary_rows.append({"scenario": sid, "architecture": arch, "topology_truth": topology,
                                             "flavour": flav, "pull_rms": float(np.sqrt(np.mean(np.square(pulls)))),
                                             "worst_pull": float(pulls[np.argmax(np.abs(pulls))]),
                                             "worst_abs_pull": float(np.max(np.abs(pulls))),
                                             "max_nuisance_sf_corr": abs(max_corr), "max_corr_pair": max_corr_name,
                                             "fit_kind": "LINEARISED"})
    outdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(all_rows).to_csv(outdir / "COMBINED_STRESS_MATRIX.csv", index=False)
    pd.DataFrame(summary_rows).to_csv(outdir / "COMBINED_STRESS_SUMMARY.csv", index=False)
    print(pd.DataFrame(summary_rows).to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=HERE)
    args = parser.parse_args()
    scenario_rows(args.output_dir)


if __name__ == "__main__":
    main()
