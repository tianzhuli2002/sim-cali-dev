#!/usr/bin/env python3
"""Summarize supported cells from the canonical flavour/origin CSV tables."""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median


def read(path):
    if not path.is_file():
        raise FileNotFoundError(f"missing required study table: {path}")
    with path.open(newline="") as stream:
        rows=list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"empty required study table: {path}")
    return rows


def number(row,key):
    try: value=float(row.get(key,""))
    except (TypeError,ValueError): return math.nan
    return value if math.isfinite(value) else math.nan


def group_summary(rows, group_fields, value_field, error_field=None):
    groups=defaultdict(list)
    finite=Counter()
    for row in rows:
        key=tuple(row.get(field,"") for field in group_fields)
        value=number(row,value_field)
        if math.isfinite(value): finite[key]+=1
        if row.get("status",row.get("support_status","VALID"))=="VALID" and math.isfinite(value):
            error=number(row,error_field) if error_field else math.nan
            groups[key].append((value,error))
    output=[]
    keys=sorted(set(groups)|set(finite))
    for key in keys:
        pairs=groups[key]
        values=[v for v,_ in pairs]
        errors=[e for _,e in pairs if math.isfinite(e)]
        output.append({
            **dict(zip(group_fields,key)),"finite_cells":finite[key],"valid_cells":len(values),
            "median_value":median(values) if values else math.nan,
            "median_cell_error":median(errors) if errors else math.nan,
            "cell_fraction_1sigma_contains_unity":sum(abs(v-1)<=e for v,e in pairs if math.isfinite(e))/len(values) if values else math.nan,
        })
    return output


def write_csv(path,rows):
    if not rows: return
    path.parent.mkdir(parents=True,exist_ok=True)
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction="ignore",lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:("" if isinstance(v,float) and not math.isfinite(v) else v) for k,v in row.items()})


def fmt(value):
    return "—" if not math.isfinite(value) else f"{value:.3f}"


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables",type=Path,default=Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results"))
    parser.add_argument("--report",type=Path,default=Path(__file__).resolve().parents[1]/"QUANTITATIVE_INTERPRETATION.md")
    args=parser.parse_args()
    composition=read(args.tables/"ORIGIN_COMPOSITION.csv")
    topology=read(args.tables/"TOPOLOGY_RATIOS.csv")
    regions=read(args.tables/"REGION_TOPOLOGY_RATIOS.csv")
    counterfactual=read(args.tables/"COMPOSITION_REWEIGHTING.csv")
    zll_gen=read(args.tables/"ZLL_GENERATOR_COMPARISON.csv")
    h7=read(args.tables/"TTBAR_H7_COMPARISON.csv")
    period=read(args.tables/"PERIOD_COMPARISON.csv")

    comp_summary=[]
    comp_groups=defaultdict(list)
    for row in composition:
        if row["period"]!="Run3": continue
        value=number(row,"fraction_sumw")
        if math.isfinite(value):
            key=(row["probe_population"],row["truth_flavour"],row["generator"],row["origin"])
            comp_groups[key].append(value)
    for key,values in sorted(comp_groups.items()):
        comp_summary.append(dict(zip(("probe_population","truth_flavour","generator","origin"),key),
                                 cells=len(values),median_selected_probe_fraction=median(values),
                                 min_fraction=min(values),max_fraction=max(values)))

    q_summary=group_summary(topology,("probe_population","truth_flavour","origin"),"Q_tt_over_zll","Q_error_independent_samples")
    region_summary=group_summary(regions,("probe_population","truth_flavour","origin"),"Q_tt_over_zll","Q_error_independent_samples")
    mg_summary=group_summary(zll_gen,("truth_flavour","origin"),"efficiency_MG_over_PP8","error_independent_samples")
    h7_summary=group_summary(h7,("period","probe_population","truth_flavour","origin"),"efficiency_H7_over_PP8","error_independent_samples")
    period_summary=group_summary(period,("probe_population","truth_flavour","origin"),"run3_over_run2","error_independent_periods")

    cf_summary=[]
    cf_groups=defaultdict(list)
    for row in counterfactual:
        if row["probe_population"]!="tt_combined": continue
        actual_tt=number(row,"actual_tt_transfer"); actual_z=number(row,"actual_zll_transfer")
        cf=number(row,"composition_reweighted_tt_transfer")
        if all(map(math.isfinite,(actual_tt,actual_z,cf))):
            gap=abs(actual_tt-actual_z)
            bridge=1-abs(cf-actual_z)/gap if gap>0 else math.nan
            key=(row["truth_flavour"],row["origin"] if "origin" in row else "inclusive")
            cf_groups[key].append((gap,bridge,number(row,"composition_reweighted_tt_transfer_error"),row.get("status","")))
    for key,values in sorted(cf_groups.items()):
        valid=[x for x in values if x[3]=="VALID"]
        gaps=[x[0] for x in valid]; bridges=[x[1] for x in valid if math.isfinite(x[1])]
        errors=[x[2] for x in valid if math.isfinite(x[2])]
        cf_summary.append({"truth_flavour":key[0],"origin":"inclusive","finite_cells":len(values),"valid_cells":len(valid),
                           "median_absolute_actual_tt_z_transfer_gap":median(gaps) if gaps else math.nan,
                           "median_fraction_of_gap_bridged_by_tt_with_z_composition":median(bridges) if bridges else math.nan,
                           "median_counterfactual_transfer_error":median(errors) if errors else math.nan})

    out=args.tables/"INTERPRETATION_SUMMARY.csv"
    rows=[]
    for table_name,summary in (("composition",comp_summary),("topology_ratio",q_summary),("region_ratio",region_summary),
                               ("zll_mg_over_pp8",mg_summary),("ttbar_h7_over_pp8",h7_summary),("run3_over_run2",period_summary),
                               ("composition_counterfactual",cf_summary)):
        for row in summary: rows.append({"summary_family":table_name,**row})
    write_csv(out,rows)

    valid_q=[r for r in q_summary if r["valid_cells"]]
    valid_comp=[r for r in comp_summary if r["cells"]]
    text=[
        "# Quantitative interpretation",
        "",
        "Generated from the canonical Run-3 PP8/Sherpa and selected-probe tables. The CSV beside this report retains all grouped values; the source tables retain every pT×|η|×WP cell.",
        "",
        "Heavy-flavour `quark-associated` and `gluon-associated` categories use leading ghost-associated parton labels. They are association proxies, not literal heavy-quark parent ancestry.",
        "",
        "Medians below summarize cells; they are descriptive and are not global significances. A cell is counted as valid only when the canonical support state is `VALID`. The one-sigma coverage column counts individual cell intervals that include unity and does not combine cells.",
        "",
        "## Run-3 selected-probe composition",
        "",
        "Fractions are pre-PCBT, signed-SumW fractions. Each row summarizes the median across the common 4×4 pT×|η| grid.",
        "",
        "| Population | Flavour | Generator | Origin | Cells | Median fraction | Range |",
        "|---|---|---|---|---:|---:|---:|",
    ]
    for r in comp_summary:
        text.append(f"| {r['probe_population']} | {r['truth_flavour']} | {r['generator']} | {r['origin']} | {r['cells']} | {fmt(r['median_selected_probe_fraction'])} | {fmt(r['min_fraction'])}–{fmt(r['max_fraction'])} |")
    text += ["","## Run-3 combined ttbar/Zll topology ratios","",
             "`Q = SF(ttbar combined)/SF(Zll)`. `1σ cells` counts valid per-cell intervals containing unity; no covariance-across-bins or global test is formed.",
             "","| Flavour | Origin | Finite cells | Valid cells | Median Q | Median cell error | 1σ cells / valid |","|---|---|---:|---:|---:|---:|---:|"]
    for r in q_summary:
        text.append(f"| {r.get('truth_flavour','')} | {r.get('origin','')} | {r['finite_cells']} | {r['valid_cells']} | {fmt(r['median_value'])} | {fmt(r['median_cell_error'])} | {fmt(r['cell_fraction_1sigma_contains_unity']*r['valid_cells']) if math.isfinite(r['cell_fraction_1sigma_contains_unity']) else '—'} / {r['valid_cells']} |")
    text += ["","## Electron and muon region ratios","",
             "Per-region `Q = SF(region)/SF(Zll)` summaries identify whether the combined residual is associated more strongly with the selected electron bLep or muon W-probe environment.",
             "","| Population | Flavour | Origin | Finite cells | Valid cells | Median Q | Median cell error | 1σ cells / valid |","|---|---|---|---:|---:|---:|---:|---:|"]
    for r in region_summary:
        text.append(f"| {r.get('probe_population','')} | {r.get('truth_flavour','')} | {r.get('origin','')} | {r['finite_cells']} | {r['valid_cells']} | {fmt(r['median_value'])} | {fmt(r['median_cell_error'])} | {fmt(r['cell_fraction_1sigma_contains_unity']*r['valid_cells']) if math.isfinite(r['cell_fraction_1sigma_contains_unity']) else '—'} / {r['valid_cells']} |")
    text += ["","## Composition-reweighting counterfactual","",
             "The bridge fraction is `1 - |SF(tt with Zll origin fractions) - SF(Zll)| / |SF(tt actual) - SF(Zll)|`. Positive values reduce the central inclusive gap; values above one cross the Zll value and negative values move farther away. Counterfactual transfer errors use event-cluster delta propagation with cross-origin covariance. The bridge fraction is descriptive because its covariance with the actual transfers is not formed.",
             "","| Flavour | Finite cells | Valid cells | Median actual tt–Z gap | Median fraction of gap bridged | Median counterfactual SF error |","|---|---:|---:|---:|---:|---:|"]
    for r in cf_summary:
        text.append(f"| {r['truth_flavour']} | {r['finite_cells']} | {r['valid_cells']} | {fmt(r['median_absolute_actual_tt_z_transfer_gap'])} | {fmt(r['median_fraction_of_gap_bridged_by_tt_with_z_composition'])} | {fmt(r['median_counterfactual_transfer_error'])} |")
    text += ["","## Secondary generator and period comparisons","",
             "Ratios compare efficiencies with the shared Sherpa denominator cancelled where appropriate. These medians are descriptive across valid cells only.",
             "","| Comparison | Period | Population | Flavour | Origin | Finite cells | Valid cells | Median ratio | Median cell error |","|---|---|---|---|---|---:|---:|---:|---:|"]
    for family,summary in (("Zll MG/PP8",mg_summary),("ttbar H7/PP8",h7_summary),("Run3/Run2",period_summary)):
        for r in summary:
            text.append(f"| {family} | {r.get('period','Run3')} | {r.get('probe_population','Zll')} | {r.get('truth_flavour','')} | {r.get('origin','')} | {r['finite_cells']} | {r['valid_cells']} | {fmt(r['median_value'])} | {fmt(r['median_cell_error'])} |")
    text += ["","## Reading the result","",
             "Use the per-cell `TOPOLOGY_RATIOS.csv`, `REGION_TOPOLOGY_RATIOS.csv`, and `COMPOSITION_REWEIGHTING.csv` alongside these summaries. A weakly supported or missing origin cell is inconclusive. The heavy-flavour classification remains proxy-level under the audited branch contract.",""]
    args.report.parent.mkdir(parents=True,exist_ok=True)
    args.report.write_text("\n".join(text))
    print(f"wrote {out} and {args.report}; topology summary groups={len(q_summary)}; composition groups={len(comp_summary)}")


if __name__=="__main__":
    main()
