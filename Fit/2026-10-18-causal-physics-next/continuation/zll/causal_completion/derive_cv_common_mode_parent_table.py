#!/usr/bin/env python3
"""Expand the saved Zll C×V leading-mode result to per-parent cells.

This reads the previously validated joint-response support table; it does not
reopen ROOT files.  Sumw2 is retained per collapsed C×V cell and the SVD sign
is fixed so both same-ray generator amplitudes are positive.
"""
from __future__ import annotations

import csv
import argparse
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[2]
SOURCE = CAMPAIGN / "continuation/zll/results/ZLL_JOINT_RESPONSE_SUPPORT.csv"
OUT = HERE / "ZLL_CV_COMMON_MODE_PARENT_CELLS.csv"
SUMMARY = HERE / "ZLL_CV_COMMON_MODE_PARENT_GEOMETRY.csv"
GENS = ("MadGraph", "Powheg")
CHILDREN = ("C_low_t0p90", "C_high_t0p90")
MASS = ("-1000_0", "0_3000", "3000_6000")
STATES = ("no_usable_SV", "usable_SV")


def write(path, rows):
    if path.exists():
        raise FileExistsError(path)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--output-dir",type=Path,default=HERE)
    args=parser.parse_args()
    out=args.output_dir
    out.mkdir(parents=True,exist_ok=True)
    parent_out=out/"ZLL_CV_COMMON_MODE_PARENT_CELLS.csv"
    summary_out=out/"ZLL_CV_COMMON_MODE_PARENT_GEOMETRY.csv"
    if not SOURCE.is_file():
        raise FileNotFoundError(SOURCE)
    raw = {}
    with SOURCE.open(newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            key = (r["generator"], r["truth_flavour"], int(r["pt_low_GeV"]), int(r["pt_high_GeV"]), r["exclusive_pc_bt_interval"], r["pcbt_parameter"])
            raw.setdefault(key, {})[(r["cvsl_child"], r["sv_mass_state"])] = (float(r["sumw"]), float(r["sumw2"]))
    parent_keys = sorted({k[1:] for k in raw if k[0] == "Sherpa"})
    if len(parent_keys) != 60:
        raise RuntimeError(f"Expected 60 fit-facing parents, found {len(parent_keys)}")
    groups = {}; block = {}; q={g:[] for g in GENS}
    for parent in parent_keys:
        distributions={}
        for g in ("Sherpa", *GENS):
            ys=[]; vs=[]
            for child in CHILDREN:
                no=raw[(g,*parent)][(child,MASS[0])]
                usable=[raw[(g,*parent)][(child,m)] for m in MASS[1:]]
                ys.extend((no[0], math.fsum(x[0] for x in usable)))
                vs.extend((no[1], math.fsum(x[1] for x in usable)))
            y=np.asarray(ys,float); v=np.asarray(vs,float); total=math.fsum(map(float,y))
            if total<=0 or not np.all(np.isfinite(y)) or not np.all(np.isfinite(v)) or np.any(v<0):
                raise RuntimeError(f"Invalid parent support: {g}/{parent}/{y}/{v}")
            p=y/total; jac=(np.eye(4)-p[:,None]*np.ones((1,4)))/total; cov=jac@np.diag(v)@jac.T
            distributions[g]={"y":y,"v":v,"p":p,"cov":0.5*(cov+cov.T)}
        ref=distributions["Sherpa"]
        pooled=ref["cov"]+0.5*(distributions["MadGraph"]["cov"]+distributions["Powheg"]["cov"])
        e,u=np.linalg.eigh(0.5*(pooled+pooled.T)); largest=max(float(np.max(e)),0.0); keep=e>largest*1e-10
        if largest<=0 or not np.any(keep): raise RuntimeError(f"No covariance support {parent}")
        vals=e[keep]; basis=u[:,keep]; block[parent]=(vals,basis)
        groups[parent]=distributions
        for g in GENS:
            q[g].append(basis.T@(distributions[g]["p"]-ref["p"])/np.sqrt(vals))
    q={g:np.concatenate(q[g]) for g in GENS}
    mat=np.vstack([q[g] for g in GENS]); _u,s,vh=np.linalg.svd(mat,full_matrices=False); mode=vh[0]
    amp={g:float(q[g]@mode) for g in GENS}
    if sum(amp.values())<0: mode=-mode; amp={g:float(q[g]@mode) for g in GENS}
    rows=[]; summary=[]; cursor=0; residual={g:[] for g in GENS}
    for parent in parent_keys:
        vals,basis=block[parent]; n=len(vals); start,stop=cursor,cursor+n; cursor=stop
        flavour,low,high,interval,parameter=parent
        ref=groups[parent]["Sherpa"]["p"]
        for g in GENS:
            source=groups[parent][g]["p"]
            dq=amp[g]*mode[start:stop]
            delta=basis@(np.sqrt(vals)*dq)
            rem=(source-ref)-delta
            target=source-delta
            residual[g].append(basis.T@(source-ref)/np.sqrt(vals)-dq)
            for i,(child,state) in enumerate((c,s) for c in CHILDREN for s in STATES):
                y=groups[parent][g]["y"][i]; v=groups[parent][g]["v"][i]
                rows.append({
                    "generator":g,"truth_flavour":flavour,"pt_low_GeV":low,"pt_high_GeV":high,
                    "exclusive_pc_bt_interval":interval,"pcbt_parameter":parameter,
                    "cvsl_child":child,"SV_state":state,"sumw":f"{y:.12g}","sumw2":f"{v:.12g}",
                    "effective_count":f"{y*y/v:.12g}" if v>0 else "",
                    "Sherpa_probability":f"{ref[i]:.12g}","alternative_probability":f"{source[i]:.12g}",
                    "source_residual_alt_minus_Sherpa":f"{(source-ref)[i]:.12g}",
                    "first_common_mode_correction":f"{delta[i]:.12g}","after_first_mode_probability":f"{target[i]:.12g}",
                    "residual_probability_after_first_mode":f"{rem[i]:.12g}","mode_amplitude":f"{amp[g]:.12g}",
                    "probability_simplex_valid":str(bool(np.all(target>=-1e-10) and abs(float(np.sum(target))-1)<2e-9)).lower(),
                })
    remainder=np.vstack([np.concatenate(residual[g]) for g in GENS])
    sr=np.linalg.svd(remainder,full_matrices=False)[1]
    total=float(s@s); rem=float(sr@sr)
    cosine=float(q["MadGraph"]@q["Powheg"]/(np.linalg.norm(q["MadGraph"])*np.linalg.norm(q["Powheg"])))
    summary.append({"parent_count":len(parent_keys),"generator_cosine":f"{cosine:.15g}",
                   "one_mode_fraction":f"{s[0]**2/total:.15g}","second_mode_fraction":f"{s[1]**2/total:.15g}",
                   "same_ray_amplitudes":str(amp["MadGraph"]*amp["Powheg"]>0).lower(),
                   "MadGraph_amplitude":f"{amp['MadGraph']:.15g}","Powheg_amplitude":f"{amp['Powheg']:.15g}",
                   "residual_energy_fraction":f"{rem/total:.15g}",
                   "residual_MG_Powheg_cosine":f"{np.dot(*remainder)/(np.linalg.norm(remainder[0])*np.linalg.norm(remainder[1])):.15g}",
                   "interpretation":"rank-1 common C×V source response; residual is the second, opposite-sign generator mode"})
    write(parent_out,rows); write(summary_out,summary)
    print(f"Wrote {len(rows)} parent-cell rows")


if __name__=="__main__":main()
