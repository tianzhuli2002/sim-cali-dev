#!/usr/bin/env python3
"""Extract exact Zll 70-65 and 65-0 flavour composition from current split inputs."""
from __future__ import annotations
import argparse
import csv
import math
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[3]
FIT = REPO / "Fit"
for path in (REPO, FIT / "src"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from config_tools import arguments_utils, fit_yield_contract, samples_utils

PT_BINS = ((20, 50), (50, 100), (100, 150), (150, 300))
FLAVOURS = (("l", "light"), ("c", "charm"), ("b", "bottom"))
# These exact passWP regions map to the disjoint intervals in
# selection_catalogue.ZLL_PCBT_INTERVALS: WP70 -> 70-65; WP65 -> 65-0.
CATEGORIES = (("70_65", "70"), ("65_0", "65"))


def ratio_unc(num: float, num2: float, den: float, den2: float) -> float:
    if den <= 0 or not all(math.isfinite(x) for x in (num, num2, den, den2)):
        raise ValueError(f"Invalid ratio inputs num={num}, den={den}")
    return math.sqrt(num2 / den**2 + num**2 * den2 / den**4)


def main() -> None:
    parser=argparse.ArgumentParser()
    parser.add_argument("--settings",type=Path,required=True)
    parser.add_argument("--output-dir",type=Path,required=True)
    cli=parser.parse_args()
    settings_parser=arguments_utils.parser_arguments()
    parsed=settings_parser.parse_args(["--settings",str(cli.settings)])
    args=arguments_utils.args_from_config(parsed,settings_parser)
    if args.fit_target != "alt_mc" or args.fit_model.zll is None:
        raise ValueError("Zll tight source study requires a Zll alt_mc settings file")
    args.zll_parent_tagger="GN2v01"
    # The shared resolver deliberately appends nominal backgrounds for NF truth.
    # Composition here is the Z+jets signal composition only, so select the
    # exact primary source at index zero and verify it against resolved settings.
    nominal_sources=samples_utils.resolve_yield_source_samples(args,"zll",source_kind="nominal",with_run_tag=True)
    alternative_sources=samples_utils.resolve_yield_source_samples(args,"zll",source_kind="alt",with_run_tag=True)
    if not nominal_sources or not alternative_sources:
        raise RuntimeError(f"Unresolved Z+jets sources: nominal={nominal_sources}, alternative={alternative_sources}")
    nominal=[nominal_sources[0]]
    alternative=[alternative_sources[0]]
    if not nominal[0].startswith(args.fit_model.zll.nominal_source+"_") or not alternative[0].startswith(args.fit_model.zll.alternative_source+"_"):
        raise RuntimeError(f"Resolved primary samples disagree with Zll source settings: {nominal}, {alternative}")
    rows=[]
    for low,high in PT_BINS:
        for label,wp in CATEGORIES:
            yields={}
            for role,samples in (("nominal",nominal),("alternative",alternative)):
                for flavour,flavour_name in FLAVOURS:
                    total=variance=0.0
                    for sample in samples:
                        value,var=fit_yield_contract.zll_truth_interval_point(args,sample,flavour,wp,low,high)
                        total+=float(value); variance+=float(var)
                    if not (math.isfinite(total) and math.isfinite(variance) and total>=0 and variance>=0):
                        raise RuntimeError(f"Invalid yield for {role}/{flavour_name}/{label}/{low}-{high}: {total}, {variance}")
                    yields[(role,flavour_name)]=(total,variance)
            fractions={}
            for role in ("nominal","alternative"):
                total=sum(yields[(role,name)][0] for _,name in FLAVOURS)
                if total<=0: raise RuntimeError(f"Non-positive total for {role}/{label}/{low}-{high}")
                for _,name in FLAVOURS:
                    fractions[(role,name)]=yields[(role,name)][0]/total
            n_l,n_l2=yields[("nominal","light")]
            n_c,n_c2=yields[("nominal","charm")]
            n_b,n_b2=yields[("nominal","bottom")]
            a_l,a_l2=yields[("alternative","light")]
            a_c,a_c2=yields[("alternative","charm")]
            a_b,a_b2=yields[("alternative","bottom")]
            if min(n_l,a_l)<=0: raise RuntimeError(f"Non-positive light denominator in {label}/{low}-{high}")
            comp_nom_c,comp_alt_c=n_c/n_l,a_c/a_l
            comp_nom_b,comp_alt_b=n_b/n_l,a_b/a_l
            rows.append({
                "pT_low":low,"pT_high":high,"pT_convention":"[low, high)","category":label,
                "stored_interval":f"passPCBTWP{wp}",
                "nominal_samples":",".join(nominal),"alternative_samples":",".join(alternative),
                "N_l_nominal":n_l,"SumW2_l_nominal":n_l2,"N_c_nominal":n_c,"SumW2_c_nominal":n_c2,"N_b_nominal":n_b,"SumW2_b_nominal":n_b2,
                "f_l_nominal":fractions[("nominal","light")],"f_c_nominal":fractions[("nominal","charm")],"f_b_nominal":fractions[("nominal","bottom")],
                "N_eff_l_nominal":n_l*n_l/n_l2 if n_l2>0 else 0,"N_eff_c_nominal":n_c*n_c/n_c2 if n_c2>0 else 0,"N_eff_b_nominal":n_b*n_b/n_b2 if n_b2>0 else 0,
                "N_l_alternative":a_l,"SumW2_l_alternative":a_l2,"N_c_alternative":a_c,"SumW2_c_alternative":a_c2,"N_b_alternative":a_b,"SumW2_b_alternative":a_b2,
                "f_l_alternative":fractions[("alternative","light")],"f_c_alternative":fractions[("alternative","charm")],"f_b_alternative":fractions[("alternative","bottom")],
                "N_eff_l_alternative":a_l*a_l/a_l2 if a_l2>0 else 0,"N_eff_c_alternative":a_c*a_c/a_c2 if a_c2>0 else 0,"N_eff_b_alternative":a_b*a_b/a_b2 if a_b2>0 else 0,
                "C_over_L_nominal":comp_nom_c,"C_over_L_alternative":comp_alt_c,"C_over_L_transfer":comp_alt_c/comp_nom_c if comp_nom_c>0 else "",
                "B_over_L_nominal":comp_nom_b,"B_over_L_alternative":comp_alt_b,"B_over_L_transfer":comp_alt_b/comp_nom_b if comp_nom_b>0 else "",
                "truth_SFl_alternative_over_nominal":a_l/n_l,"truth_SFl_unc":ratio_unc(a_l,a_l2,n_l,n_l2),
                "truth_SFc_alternative_over_nominal":a_c/n_c if n_c>0 else "","truth_SFc_unc":ratio_unc(a_c,a_c2,n_c,n_c2) if n_c>0 else "",
                "truth_SFb_alternative_over_nominal":a_b/n_b if n_b>0 else "","truth_SFb_unc":ratio_unc(a_b,a_b2,n_b,n_b2) if n_b>0 else "",
            })
    out=cli.output_dir
    out.mkdir(parents=True,exist_ok=True)
    with (out/"SOURCE_COMPOSITION.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    sf_fields=["pT_low","pT_high","pT_convention","category","flavour","nominal_yield","nominal_SumW2","alternative_yield","alternative_SumW2","N_eff_nominal","N_eff_alternative","truth_SF_alternative_over_nominal","truth_SF_unc","nominal_samples","alternative_samples"]
    sf_rows=[]
    for r in rows:
        for flavour,short in (("light","l"),("charm","c"),("bottom","b")):
            n=float(r[f"N_{short}_nominal"]);n2=float(r[f"SumW2_{short}_nominal"])
            a=float(r[f"N_{short}_alternative"]);a2=float(r[f"SumW2_{short}_alternative"])
            sf_rows.append({"pT_low":r["pT_low"],"pT_high":r["pT_high"],"pT_convention":r["pT_convention"],"category":r["category"],"flavour":flavour,"nominal_yield":n,"nominal_SumW2":n2,"alternative_yield":a,"alternative_SumW2":a2,"N_eff_nominal":n*n/n2 if n2>0 else 0,"N_eff_alternative":a*a/a2 if a2>0 else 0,"truth_SF_alternative_over_nominal":a/n if n>0 else "","truth_SF_unc":ratio_unc(a,a2,n,n2) if n>0 else "","nominal_samples":r["nominal_samples"],"alternative_samples":r["alternative_samples"]})
    with (out/"TRUTH_SF_COMPARISON.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=sf_fields);writer.writeheader();writer.writerows(sf_rows)
    print(f"Wrote {len(rows)} composition cells and {len(sf_rows)} truth-SF rows from {nominal} -> {alternative}")

if __name__=="__main__": main()
