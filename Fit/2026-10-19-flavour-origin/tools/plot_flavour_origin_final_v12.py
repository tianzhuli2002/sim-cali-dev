#!/usr/bin/env python3
"""Create the layered final_v12 presentation suite from validated v10 products."""
from __future__ import annotations
import argparse, csv, importlib.util, math, pickle, shutil, sys
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

TOOLS = Path(__file__).resolve().parent
def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None: raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec); sys.modules[name] = module; spec.loader.exec_module(module)
    return module
V10 = load_module("flavour_origin_v10_for_v12", TOOLS / "plot_flavour_origin_final_v10.py")
V9, V8 = V10.V9, V10.V9.V8
PLOTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots")
SOURCE_V10 = PLOTS / "final_v10"
RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
OUTPUT = PLOTS / "final_v12"
PT, PT_LABELS, ETA = tuple(V10.PT), tuple(V10.PT_LABELS), tuple(V10.ETA)
ETA_LABELS = ("|η| < 0.6", "0.6 ≤ |η| < 1.2", "1.2 ≤ |η| < 1.8", "1.8 ≤ |η| < 2.5")
RANKS, WPS = tuple(V10.RANKS), tuple(V10.WPS)
FLAVOURS = ("light", "c", "b")
FLAVOUR_LABEL = {"light":"Light jets","c":"Charm jets","b":"Bottom jets"}
ASSOC_ORIGIN = {"light":"quark-associated","c":"quark-associated","b":"quark-associated"}
ASSOC_LABEL = {"light":"uds-associated","c":"c-associated","b":"b-associated"}
POPS = {"e":("tt_e_blep","e+jets bLep"),"mu":("tt_mu_wprobe","mu+jets W"),
        "combined":("tt_combined","ttbar combined"),"zll":("zll_leading","Zll")}
PAIR_INTERNAL = {"PhPy8/Sherpa":"PP8/Sherpa","MGPy8/Sherpa":"MadGraph/Sherpa"}
GEN_LABEL = {"pp8":"PhPy8","madgraph":"MGPy8","sherpa":"Sherpa"}
COLORS = {"associated":"#39866A","gluon-associated":"#C86F43","inclusive":"#536E7D",
          "e":"#376F93","mu":"#8164A2","combined":"#3F8067","zll":"#C86F43",
          "observed":"#456F88","matched":"#C98252","composition":"#548D6F",
          "PhPy8/Sherpa":"#3F738E","MGPy8/Sherpa":"#C66E48","MGPy8/PhPy8":"#588769"}
MARKERS = {"e":"o","mu":"s","combined":"D","zll":"^","associated":"o",
           "gluon-associated":"s","inclusive":"D","PhPy8/Sherpa":"o",
           "MGPy8/Sherpa":"s","MGPy8/PhPy8":"^"}
TEXT, GRID = "#263740", "#E0E7EA"
PLOT_VALUES, SUPPORT_ROWS = [], []
POINT_AUDIT = []
AXIS_AUDIT = []
AUDIT_PRIMITIVES = {}
from diagnose_flavour_origin_v12 import primitive_support
FAMILY_COUNTS = defaultdict(int)
SAVE_POOL = None
SAVE_PENDING = []

def correct_integrated_support(data):
    global AUDIT_PRIMITIVES
    """Reclassify saved central values using their own summed primitive sources."""
    for r in data["primitives"]:
        status,nd,nn=primitive_support(r)
        r["previous_support_status"]=r["support_status"]
        r.update(status=status,support_status=status,neff_den=nd,neff_num=nn)
    idx=V10.primitive_index(data["primitives"])
    data["primitive_index"]=idx
    AUDIT_PRIMITIVES=idx
    def status(pop,flavour,origin,rank,pt,gens=("pp8","sherpa")):
        return V8.source_status([idx[(pop,flavour,origin,rank,pt[0],pt[1],g)]["status"] for g in gens])
    def cell(r):
        return int(r["rank"]),(float(r["pt_low"]),float(r["pt_high"]))
    for r in data["sf"]:
        r["previous_support_status"]=r["support_status"]
        rank,pt=cell(r)
        r["support_status"]=status(r["probe_population"],r["truth_flavour"],r["association"],rank,pt)
    for r in data["assoc"]:
        r["previous_support_status"]=r["support_status"]
        rank,pt=cell(r)
        r["support_status"]=V8.source_status([status(r["probe_population"],r["truth_flavour"],o,rank,pt)
            for o in ("quark-associated","gluon-associated")])
    for r in data["topology"]:
        r["previous_support_status"]=r["support_status"]
        rank,pt=cell(r)
        r["support_status"]=V8.source_status([status(pop,r["truth_flavour"],r["association"],rank,pt)
            for pop in (r["probe_population"],"zll_leading")])
    for r in data["cf"]:
        r["previous_support_status"]=r["support_status"]
        rank,pt=cell(r)
        pops=(r["probe_population"],"zll_leading")
        obs=V8.source_status([status(pop,"light","inclusive",rank,pt) for pop in pops])
        matched=V8.source_status([status(pop,"light",o,rank,pt) for pop in pops for o in V9.ORIGINS])
        r.update(observed_support_status=obs,matched_support_status=matched,
            composition_contribution_support_status=V8.source_status([obs,matched]),support_status=matched)
    # Eta-resolved ordinary topology uses exactly its inclusive source cell.
    for r in data["cf_eta"]:
        rank,pt=cell(r)
        sources=[q for q in data["cell_topology"] if q["region"]==r["region"] and
            q["truth_flavour"]=="light" and q["association"]=="inclusive" and
            int(q["rank"])==rank and float(q["pt_low"])==pt[0] and float(q["eta_low"])==float(r["eta_low"])]
        if len(sources)!=1: raise ValueError(f"counterfactual inclusive eta lookup: {r}")
        obs=sources[0]["support_status"]; matched=r["support_status"]
        r.update(observed_support_status=obs,matched_support_status=matched,
            composition_contribution_support_status=V8.source_status([obs,matched]))
    data["assoc_summary"]=V10.association_summary(data["assoc"])
    data["topology_tests"],data["topology_nav"]=V10.topology_summary(data["topology"])
    data["cf_summary"]=independent_cf_summary(data["cf"])
    data["generators"]=V10.generator_table_with_status(data["generators"],idx)
    return data

def independent_cf_summary(rows):
    result=[]
    for quantity,field in (("observed","observed_support_status"),("qg_matched","matched_support_status"),
                           ("composition","composition_contribution_support_status")):
        selected=[dict(r,support_status=r[field]) for r in rows]
        result.extend(r for r in V10.counterfactual_summary(selected) if r["quantity"]==quantity)
    return result

def persist_corrected_tables(data,out):
    for path,name in (
        ("12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv","primitives"),
        ("02_association_truth_sf/raw/ASSOCIATION_CONDITIONED_TRUTH_SF.csv","sf"),
        ("02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_ETA_INTEGRATED.csv","assoc"),
        ("03_topology_fixed_association/TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv","topology"),
        ("04_counterfactual/observed_vs_matched/COUNTERFACTUAL_ETA_INTEGRATED.csv","cf"),
        ("04_counterfactual/pt_eta/COUNTERFACTUAL_PT_ETA.csv","cf_eta"),
        ("04_counterfactual/integrated/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv","cf_summary"),
        ("06_zll_generators/ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv","generators"),
        ("02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_SUMMARY.csv","assoc_summary"),
        ("03_topology_fixed_association/TOPOLOGY_GLOBAL_TESTS.csv","topology_tests"),
        ("TABLES/ASSOCIATION_DEPENDENCE_SCAN.csv","assoc_summary"),
        ("TABLES/TOPOLOGY_DEPENDENCE_SCAN.csv","topology_nav"),
        ("TABLES/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv","cf_summary"),
        ("TABLES/ZLL_GENERATOR_COMPARISON.csv","generators")):
        write_csv(out/path,data[name])
    save_tables(data,out)

def targeted_validation(data,full,out):
    configure();idx=indexes(data,full)
    fields=("truth_sf_PhPy8_over_Sherpa","truth_sf_error")
    _,sfs,contrasts,topology=V9.build_sf_rows(data["primitive_index"],data["moments"])
    for generated,saved in zip(sfs,data["sf"]):
        for field in fields:
            if not V10.close(generated[field],saved[field]): raise ValueError(f"raw SF closure {saved}")
        if generated["support_status"]!=saved["support_status"]: raise ValueError(f"raw support {saved}")
    tindex={(r["region"],int(r["rank"]),float(r["pt_low"])):r for r in topology
            if r["truth_flavour"]=="light" and r["association"]=="inclusive"}
    for r in data["cf"]:
        t=tindex[(r["region"],int(r["rank"]),float(r["pt_low"]))]
        if r["observed_support_status"]!=t["support_status"]: raise ValueError(f"observed support {r}")
        if not V10.close(r["delta_observed_pct"],t["topology_residual_pct"]): raise ValueError(f"observed closure {r}")
    add_composition_headlines({},data,out)
    regional_contrast(data,out)
    for region in ("combined","mu","zll"):
        six_pc(f"Light q/g source support · {POPS[region][1]}",
            lambda rank,region=region:assoc_series("light",rank,[(region,"PhPy8/Sherpa")],data,idx),
            out,"targeted",f"light_{region}_qg","targeted_qg")
    for configs,name in (([("combined","PhPy8/Sherpa"),("zll","PhPy8/Sherpa")],"combined_zll"),
                         ([("e","PhPy8/Sherpa"),("mu","PhPy8/Sherpa"),("zll","PhPy8/Sherpa")],"regions")):
        six_pc("Light inclusive topology · "+name,
            lambda rank,configs=configs:topo_series("light",rank,configs,"inclusive",data,idx),
            out,"targeted","light_inclusive_"+name,"targeted_topology")
    make_counterfactual(data,out)
    make_mirrored_counterfactual(data,out,RESULTS)
    finish_saves()
    write_point_audit(out)
    write_csv(out/"12_diagnostics/AXIS_LIMITS.csv",AXIS_AUDIT)
    from audit_flavour_origin_v12 import validate_saved_numerics
    checks=validate_saved_numerics(out,full_suite=False)
    write_csv(out/"TARGETED_VALIDATION.csv",checks)
    print(f"targeted PASS: {len(sfs)} raw SF rows; {len(data['cf'])} observed baseline rows; {len(POINT_AUDIT)} draw decisions")

def validate_support_semantics(data):
    idx=data["primitive_index"];count=0
    fields=("den_entries","num_entries","den_sumw","num_sumw","den_sumw2","num_sumw2",
            "cluster_sumw2_den","cluster_sumw2_num","cluster_cov_num_den","denominator_events","numerator_events")
    for key,r in idx.items():
        if primitive_support(r)[0]!=r["support_status"]: raise ValueError(f"primitive support {key}")
        if key[0]=="tt_combined":
            e,m=idx[("tt_e_blep",*key[1:])],idx[("tt_mu_wprobe",*key[1:])]
            for field in fields:
                if not math.isclose(float(r[field]),float(e[field])+float(m[field]),rel_tol=1e-11,abs_tol=1e-8):
                    raise ValueError(f"pooled primitive closure {key}/{field}")
            count+=1
    _,sf,assoc,topology=V9.build_sf_rows(idx,data["moments"])
    for name,generated in (("sf",sf),("assoc",assoc),("topology",topology)):
        for a,b in zip(generated,data[name]):
            if a["support_status"]!=b["support_status"]: raise ValueError(f"quantity support {name}/{b}")
    observed={(r["region"],int(r["rank"]),float(r["pt_low"])):r for r in topology
              if r["truth_flavour"]=="light" and r["association"]=="inclusive"}
    for r in data["cf"]:
        t=observed[(r["region"],int(r["rank"]),float(r["pt_low"]))]
        if r["observed_support_status"]!=t["support_status"]: raise ValueError(f"observed mask {r}")
        for a,b in (("delta_observed_pct","topology_residual_pct"),("delta_observed_error_pct","topology_residual_error_pct")):
            if not V10.close(num(r,a),num(t,b),rtol=3e-5,atol=3e-7): raise ValueError(f"observed closure {a}/{r}")
        if not V10.close(num(r,"delta_composition_pct_points"),num(r,"delta_observed_pct")-num(r,"delta_matched_pct"),rtol=0,atol=3e-8):
            raise ValueError(f"composition closure {r}")
    for n in range(1,9):
        if max(abs(x) for x in compact_offsets(n))>.151: raise ValueError("offset cluster too wide")
    return [
        {"check":"v12_pooled_support_recomputed","result":"PASS","details":f"{count} combined cells x {len(fields)} primitive fields close; all {len(idx)} primitive statuses recomputed"},
        {"check":"v12_quantity_specific_raw_contrast_topology_support","result":"PASS","details":f"{len(sf)} raw SF, {len(assoc)} joint q/g, {len(topology)} topology statuses reproduce primitive dependencies"},
        {"check":"v12_independent_observed_matched_support","result":"PASS","details":f"{len(data['cf'])} observed baselines match ordinary topology values/errors/status; composition algebra closes"},
        {"check":"v12_compact_categorical_offsets","result":"PASS","details":"1–8 series remain within 0.15 of categorical pT centre; no connecting lines"}]

def write_v12_docs(out,data):
    primary=[r for r in data["cf_summary"] if r["region"]=="combined" and int(r["rank"])==2]
    table="| Quantity | Supported pT bins | Mean [%] | Error [%] | Local vector p |\n|---|---:|---:|---:|---:|\n"
    for r in primary:
        table+=f"| {r['quantity']} | {r['n_supported_pt_bins']} | {fmt_num(num(r,'weighted_mean'))} | {fmt_num(num(r,'weighted_error'))} | {fmt_num(num(r,'p_value'),'.4g')} |\n"
    text="""# Corrected v12 interpretation

The v11 blank combined-ttbar points were partly caused by inherited constituent
support after eta summation and e+mu pooling. V12 recomputes the established
support criterion from the saved pooled yields and event-cluster moments.
Central SFs and propagated uncertainties are unchanged. The source tables in
v3–v11 are preserved.

There were two primitive-status defects. Eta summation and e+mu pooling
inherited constituent statuses. Separately, the saved mu-W index assigned
VALID whenever its denominator was positive, bypassing the effective-statistics
criterion. All 45 previously VALID primitives that now fail support are mu-W
rows. V12 evaluates the same criterion on every final primitive, using the
existing event-cluster moments; it neither loosens thresholds nor changes yields.

Raw associated and g-associated SFs use independent source generator pairs;
their contrast requires both. The raw renderer already used separate masks in
v11; the inherited primitive statuses were the problem. Eta-resolved contrasts
retain the corrected joint rule: mu-W light 70–65 remains 0/16 supported cells.

Direct MGPy8/PhPy8 eta ratios require only the two numerator-generator sources; unrelated Sherpa support no longer suppresses them. Three drawable eta ratios are restored by this dependency correction.

Observed counterfactual baselines use ordinary inclusive topology support.
Matched quantities require all conditional category primitives. Composition
contributions require both. Valid observed points therefore remain visible
when matched points are absent. Low-support and invalid points are omitted,
with numerical reasons in 12_diagnostics/POINT_RENDER_AUDIT.csv.
The unchanged effective-entry thresholds are 25 for denominators and 10 for
numerators, using squared weighted sums divided by event-cluster second moments;
the signed-weight stability threshold remains 0.05.

Reclassification admits the combined 90–85 140–400 GeV matched point:
other-category numerator effective counts are 86.62/54.34 for ttbar
PhPy8/Sherpa and 38.31/266.46 for Zll PhPy8/Sherpa, above the threshold 10.
This changes the supported-pT summary. It does not change any central cell
value or demonstrate a physical mechanism.

The former mu-W light 70–65 four-pT association-contrast significance does not
survive the corrected support criterion. Only 20–40 GeV remains supported:
67.08 ± 43.14 pp, local vector p=0.120 instead of the old four-bin p≈5.3e-5.
Sherpa g-associated numerator effective counts at 40–60 and 60–140 are 5.13
and 6.05; the PhPy8 140–400 numerator effective count is 1.88. These fail the
unchanged threshold of 10. This is a support correction, not a changed response
calculation or evidence for a mechanism. The eta map remains 0/16 supported.

"""+table+"""

Each quantity's integrated summary uses its own supported pT subset. Its
observed inverse-variance weights follow the existing convention. Integrated
means with different subsets need not satisfy the cellwise decomposition;
the composition=observed−matched identity is validated within each cell.

The controlled topology comparison uses PhPy8/Sherpa for both ttbar and Zll.
The mirrored calibration-generator comparison uses MGPy8/Sherpa for Zll;
it changes the numerator generator and does not isolate topology alone.
Final-jet association is a PartonTruthLabelID proxy, not hard-process ancestry.
Cross-pT covariance is unavailable; vector tests use diagonal pT bins and local
p-values are not corrected for the scan.

Measurements use categorical pT centres with compact offsets up to ±0.15.
Each PCBT panel contains all supported errors and the reference; near-unity SF
panels span at least 0.95–1.05. No lines connect pT categories.

The first three headlines compare e+jets bLep, mu+jets W, pooled ttbar and Zll.
The q−g headline compares all four regions. Detailed primitive counts and
omission reasons belong to the diagnostic tables.
"""
    (out/"FINAL_INTERPRETATION.md").write_text(text)
    (out/"README.md").write_text("""# final_v12

Corrected plotting suite from saved Run-3 primitives. No fits, production,
sidecar extraction or ntuple scans were run. Existing v3–v11 outputs are retained.

Folders 00–06 contain curated headlines, probe composition, q/g raw SFs and
contrasts, topology, counterfactuals, raw truth SFs and Zll generator comparisons.
Folders 07–10 retain the existing supporting W-position, charm, bottom and
PCBT redistribution examples. Current scan summaries are in TABLES/; the
*_V10.csv tables in folder 11 are explicitly historical reference copies.

`PLOTTED_VALUES.csv` and `12_diagnostics/PLOTTED_VALUE_SOURCE_ROWS.csv` map
plotted numbers to exact saved CSV rows. `POINT_RENDER_AUDIT.csv` and its
summary in `12_diagnostics` identify draw decisions and numerical omission
reasons. Their JSON-valued primitive columns list every required source.
`VALIDATION.csv`/`.txt` record numerical and structural checks.

Reproduce from Fit after `source setup.sh`:

```bash
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python 2026-10-19-flavour-origin/tools/plot_flavour_origin_final_v12.py --output /path/to/empty/output
```

A full run refuses nonempty output. `--targeted` runs the smaller diagnostic
suite. The first three composition headlines contain e, mu, combined ttbar and
Zll; the regional q−g contrast contains all four regional series.

"""+text)
    (out/"CAPTIONS.md").write_text("""# Figure captions

1. Selected-probe truth flavour: light, charm, bottom and other fractions for
   e+jets bLep, mu+jets W, pooled ttbar and Zll, with the available generators.
2. All-probe association: q-associated, g-associated and other/unclassified
   fractions for the same four selections.
3. Truth-light association versus common pT: uds-associated, g-associated and
   other/unclassified fractions; each selection is shown separately.
4–5. Light raw q/g truth SFs for combined ttbar and Zll. Each source has its own
   support requirement. Markers carry statistical errors; unsupported points
   are omitted. Association is a final-jet PartonTruthLabelID proxy.
6. Regional light q−g contrast: 100(SF_uds−SF_g) in percentage points for e,
   mu, combined ttbar and Zll. Both component SFs must pass support. The
   within-cell association covariance is retained.
7–9. Inclusive and fixed-uds topology compare absolute SFs. The primary
   pairing is PhPy8/Sherpa in both ttbar and Zll. Mirrored MGPy8/Sherpa Zll
   figures are calibration-generator comparisons.
10. Observed and common-composition matched residuals versus pT use independent
    support flags. Observed requires inclusive sources; matched requires all
    conditional primitives. A missing matched marker does not hide observed.
11. Composition contribution is observed−matched with the saved covariance.
12–13. Four-eta raw SF panels compare the same-generator and calibration-generator
    pairings. All comparisons use the four common pT bins.
14. Zll ratios compare PhPy8/Sherpa, MGPy8/Sherpa and MGPy8/PhPy8; these are
    generator-setup comparisons and do not isolate shower effects.

All pT series use compact categorical offsets and have no connecting lines.
PCBT panels use their own ranges; near-unity SF ranges include 0.95–1.05 and
all supported statistical errors. Counterfactual summaries use each quantity's
supported pT subset, so means across differing subsets need not decompose.
Detailed omissions are in 12_diagnostics/POINT_RENDER_AUDIT.csv.
""")

def compact_offsets(n):
    if n == 1: return np.array([0.])
    if n == 2: return np.array([-.07,.07])
    if n == 3: return np.array([-.10,0.,.10])
    return np.linspace(-.15,.15,n)

def measurement_support(row,field):
    if field.startswith("delta_observed"):
        return row["observed_support_status"]
    if field.startswith("delta_matched"):
        return row["matched_support_status"]
    if field.startswith("delta_composition"):
        return row["composition_contribution_support_status"]
    return row.get("support_status","")

def audit_point(family,figure,series,pi,x,p):
    finite=math.isfinite(p.get("value",math.nan)) and math.isfinite(p.get("error",math.nan)) and p.get("error",-1)>=0
    drawn=p.get("status")=="VALID" and finite
    category="" if drawn else "G" if not finite else "C" if "matched" in series.lower() else "B" if "contrast" in family else "A"
    context=p.get("context",{})
    POINT_AUDIT.append({"flavour":context.get("truth_flavour",""),"region":context.get("region",context.get("probe_population","")),
        "association":context.get("association",context.get("origin","")),"PCBT":context.get("working_point",context.get("rank","")),
        **point_primitive_statistics(context,series),
        "eta":context.get("eta_low",""),"support_rule":"inclusive topology sources" if "Observed" in series else "all conditional primitives" if "matched" in series else "quantity source generator pair",
        "figure_family":family,"figure":figure,"series":series,
        "pT":PT_LABELS[pi],"x":float(x),"value":p.get("value"),"error":p.get("error"),
        "drawn":int(drawn),"source_status":p.get("status"),"derived_status":p.get("status"),
        "omission_category":category,"omission_reason":"" if drawn else p.get("status") if finite else "nonfinite value/error",
        "source_table":p.get("table"),"source_key":p.get("key"),
        **{k:p[k] for k in ("den_entries","num_entries","den_sumw","num_sumw","neff_den","neff_num") if p.get(k,"")!=""}})

def point_primitive_statistics(context,series):
    import json
    if not context or context.get("eta_low","")!="": return {}
    if not all(context.get(k,"")!="" for k in ("truth_flavour","rank","pt_low","pt_high")): return {}
    pop=context.get("probe_population","")
    if not pop and context.get("region") in POPS: pop=POPS[context["region"]][0]
    if not pop: return {}
    pops=[pop]
    origins=[context.get("association",context.get("origin","inclusive"))]
    if "delta_matched_pct" in context:
        pops=[pop,"zll_leading"]
        origins=["inclusive"] if series=="Observed" else list(V9.ORIGINS)
    elif "delta_sf_associated_minus_g_pct_points" in context:
        origins=["quark-associated","gluon-associated"]
    sources={}
    for population in pops:
        gens=("madgraph","sherpa") if population=="zll_leading" and context.get("zll_generator_pair")=="MGPy8/Sherpa" else ("pp8","sherpa")
        for origin in origins:
            for gen in gens:
                key=(population,context["truth_flavour"],origin,int(context["rank"]),float(context["pt_low"]),float(context["pt_high"]),gen)
                if key not in AUDIT_PRIMITIVES: raise KeyError(f"audit primitive missing {key}")
                sources["|".join(map(str,key))]=AUDIT_PRIMITIVES[key]
    result={field:json.dumps({key:r[field] for key,r in sources.items()},sort_keys=True)
            for field in ("den_entries","num_entries","den_sumw","num_sumw","neff_den","neff_num")}
    result["primitive_source_keys"]=json.dumps(list(sources))
    return result

def write_point_audit(out):
    from collections import Counter
    write_csv(out/"12_diagnostics/POINT_RENDER_AUDIT.csv",POINT_AUDIT)
    counts=Counter((r["figure_family"],r["drawn"],r["omission_category"],r["omission_reason"]) for r in POINT_AUDIT)
    write_csv(out/"12_diagnostics/POINT_RENDER_AUDIT_SUMMARY.csv",[
        {"figure_family":family,"drawn":drawn,"omission_category":category,"omission_reason":reason,"count":count}
        for (family,drawn,category,reason),count in sorted(counts.items())])

def read_csv(path):
    with path.open(newline="") as f: return list(csv.DictReader(f))
def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows: raise ValueError(f"refusing to write empty table: {path}")
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows: writer.writerow(row)
def num(row,key,default=math.nan):
    try:
        x=float(row.get(key,"")); return x if math.isfinite(x) else default
    except (TypeError,ValueError): return default
def fmt_num(value,spec=".2f"):
    try:
        value=float(value)
        return format(value,spec) if math.isfinite(value) else "—"
    except (TypeError,ValueError):
        return "—"
def wp(rank): return WPS[rank-1]
def key_for(row,fields): return "|".join(str(row.get(f,"")) for f in fields)
def configure():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.5,"axes.titlesize":9.5,
        "axes.labelsize":8.5,"xtick.labelsize":7.8,"ytick.labelsize":8,"legend.fontsize":8,
        "figure.dpi":145,"savefig.dpi":250,"axes.spines.top":False,"axes.spines.right":False,
        "axes.edgecolor":"#819099","axes.labelcolor":TEXT,"xtick.color":TEXT,"ytick.color":TEXT,
        "text.color":TEXT,"pdf.fonttype":42,"ps.fonttype":42})
def save(fig,out,folder,stem,family):
    dest=out/folder; dest.mkdir(parents=True,exist_ok=True)
    if "zll_mg_sherpa_calibration_pair" in str(folder):
        fig.text(.5,-.025,"Calibration-generator comparison · ttbar: PhPy8/Sherpa; Zll: MGPy8/Sherpa",
                 ha="center",va="top",fontsize=8,color=TEXT)
    png=dest/f"{stem}.png"
    if SAVE_POOL is None:
        save_pair(fig,png)
    else:
        # Snapshot on the main thread before close() mutates callback dictionaries.
        snapshot=pickle.dumps(fig,protocol=pickle.HIGHEST_PROTOCOL)
        SAVE_PENDING.append(SAVE_POOL.submit(save_snapshot,snapshot,png))
        if len(SAVE_PENDING)>=6: SAVE_PENDING.pop(0).result()
    plt.close(fig)
    for panel,ax in enumerate(fig.axes):
        if not hasattr(ax,"_flavour_origin_values"): continue
        ref,vs,es=ax._flavour_origin_values
        lo,hi=ax.get_ylim()
        if vs and (lo>min(v-e for v,e in zip(vs,es)) or hi<max(v+e for v,e in zip(vs,es))):
            raise ValueError(f"supported error clipped: {folder}/{stem}/{panel}")
        if ref==1. and vs and (lo>.95 or hi<1.05):
            raise ValueError(f"SF panel too tightly zoomed: {folder}/{stem}/{panel}")
        AXIS_AUDIT.append({"figure":str(Path(folder)/stem),"panel":panel,"reference":ref,
            "ymin":lo,"ymax":hi,"n_drawable":len(vs),"minimum_error_extent":min((v-e for v,e in zip(vs,es)),default=math.nan),
            "maximum_error_extent":max((v+e for v,e in zip(vs,es)),default=math.nan),"result":"PASS"})
    FAMILY_COUNTS[family]+=1; return png
def save_snapshot(snapshot,png):
    save_pair(pickle.loads(snapshot),png)

def save_pair(fig,png):
    fig.savefig(png,bbox_inches="tight",facecolor="white",dpi=250)
    fig.savefig(png.with_suffix(".pdf"),bbox_inches="tight",facecolor="white")
    plt.close(fig)

def finish_saves():
    for pending in SAVE_PENDING: pending.result()
    SAVE_PENDING.clear()

def record(family,figure,table,key,measurement,value,error,unit):
    if math.isfinite(value) and (not math.isfinite(error) or error>=0):
        PLOT_VALUES.append({"family":family,"figure":str(figure),"source_table":table,
            "source_key":key,"measurement":measurement,"value":value,"error":error,"unit":unit,"drawn":1})
def row_point(row,table,fields,vkey,ekey):
    return {"value":num(row,vkey),"error":num(row,ekey),"status":measurement_support(row,vkey),
        "table":table,"key":key_for(row,fields),"den_entries":row.get("den_entries",""),
        "num_entries":row.get("num_entries",""),"den_sumw":row.get("den_sumw",""),
        "num_sumw":row.get("num_sumw",""),"neff_den":row.get("neff_den",""),"neff_num":row.get("neff_num",""),"context":dict(row)}
def support(source,key,status,drawable,reason="",**extra):
    SUPPORT_ROWS.append({"source_table":source,"source_key":key,"source_status":status,
        "drawable":int(drawable),"omission_reason":reason,**extra})
def audit_support(data,full,out):
    for r in data["primitives"]:
        st=r.get("support_status",""); good=st=="VALID"
        support("12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv",
            key_for(r,("probe_population","truth_flavour","origin","rank","pt_low","pt_high","generator")),
            st,good,"" if good else "source primitive unsupported",
            den_entries=r.get("den_entries",""),num_entries=r.get("num_entries",""),
            den_sumw=r.get("den_sumw",""),num_sumw=r.get("num_sumw",""),
            neff_den=r.get("neff_den",""),neff_num=r.get("neff_num",""))
    for r in full:
        if r.get("period")!="Run3": continue
        st=r.get("support_status",""); good=st=="VALID" and math.isfinite(num(r,"transfer_sf"))
        support("12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
            key_for(r,("probe_population","truth_flavour","origin","rank","pt_low","eta_low","generator_pair")),
            st,good,"" if good else st or "undefined source SF",
            den_entries=r.get("den_entries",""),num_entries=r.get("num_entries",""),
            den_sumw=r.get("den_sumw",""),num_sumw=r.get("num_sumw",""),
            neff_den=r.get("neff_den",""),neff_num=r.get("neff_num",""))
    for r in data["cell_assoc"]:
        both=r.get("quark_associated_support_status")=="VALID" and r.get("gluon_associated_support_status")=="VALID"
        good=both and r.get("support_status")=="VALID"
        support("02_association_truth_sf/pt_eta/ASSOCIATION_SF_CONTRAST_PT_ETA.csv",
            key_for(r,("probe_population","truth_flavour","rank","pt_low","eta_low")),
            r.get("support_status",""),good,"" if good else "both associated and g-associated sources must pass",
            quark_status=r.get("quark_associated_support_status",""),
            gluon_status=r.get("gluon_associated_support_status",""))
    write_csv(out/"SUPPORT_AUDIT.csv",SUPPORT_ROWS)
def primitive_sf(pop,flavour,origin,rank,pt,pair,idx):
    alt="pp8" if pair=="PhPy8/Sherpa" else "madgraph"
    a=idx[(pop,flavour,origin,rank,pt[0],pt[1],alt)]
    b=idx[(pop,flavour,origin,rank,pt[0],pt[1],"sherpa")]
    st=V8.source_status([a.get("support_status",""),b.get("support_status","")])
    ea,eae=V9.efficiency_primitive(a); eb,ebe=V9.efficiency_primitive(b)
    val=ea/eb if eb>0 else math.nan
    err=math.sqrt((eae/eb)**2+(ea*ebe/eb**2)**2) if eb>0 else math.nan
    return {"value":val,"error":err,"status":st,
        "table":"12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv",
        "key":f"{pop}|{flavour}|{origin}|{rank}|{pt[0]}-{pt[1]}|{alt}/sherpa",
        "den_entries":f"{a.get('den_entries','')}/{b.get('den_entries','')}",
        "num_entries":f"{a.get('num_entries','')}/{b.get('num_entries','')}",
        "den_sumw":f"{a.get('den_sumw','')}/{b.get('den_sumw','')}",
        "num_sumw":f"{a.get('num_sumw','')}/{b.get('num_sumw','')}",
        "neff_den":f"{a.get('neff_den','')}/{b.get('neff_den','')}",
        "neff_num":f"{a.get('neff_num','')}/{b.get('neff_num','')}"}
def indexes(data,full):
    sf={}
    for r in data["sf"]:
        k=(r["probe_population"],r["truth_flavour"],r["association"],int(r["rank"]),float(r["pt_low"]))
        if k in sf: raise ValueError(f"duplicate SF source {k}")
        sf[k]=r
    eta={}
    for r in full:
        if r.get("period")!="Run3" or r.get("generator_pair") not in ("PP8/Sherpa","MadGraph/Sherpa"): continue
        k=(r["probe_population"],r["truth_flavour"],r["origin"],int(r["rank"]),float(r["pt_low"]),float(r["eta_low"]),r["generator_pair"])
        if k in eta: raise ValueError(f"duplicate eta SF source {k}")
        eta[k]=r
    return {"sf":sf,"eta":eta,"primitive":V10.primitive_index(data["primitives"])}
def get_sf(data,idx,pop,flavour,origin,rank,pt,pair):
    if pair=="PhPy8/Sherpa":
        r=idx["sf"][(pop,flavour,origin,rank,pt[0])]
        return row_point(r,"02_association_truth_sf/raw/ASSOCIATION_CONDITIONED_TRUTH_SF.csv",
            ("probe_population","truth_flavour","association","rank","pt_low"),
            "truth_sf_PhPy8_over_Sherpa","truth_sf_error")
    return primitive_sf(pop,flavour,origin,rank,pt,pair,idx["primitive"])
def get_eta(idx,pop,flavour,origin,rank,pt,eta,pair):
    k=(pop,flavour,origin,rank,pt[0],eta[0],PAIR_INTERNAL[pair]); r=idx["eta"].get(k)
    if r is None: raise KeyError(f"missing eta source {k}")
    return row_point(r,"12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
        ("period","probe_population","truth_flavour","origin","rank","pt_low","eta_low","generator_pair"),
        "transfer_sf","transfer_sf_error")
def label_origin(flavour,origin):
    if origin=="inclusive": return "inclusive"
    if origin=="gluon-associated": return "g-associated"
    if origin=="quark-associated": return ASSOC_LABEL[flavour]
    return "other"
def limits(values,errors,ref=None):
    pairs=[(v,e) for v,e in zip(values,errors) if math.isfinite(v) and math.isfinite(e) and e>=0]
    if not pairs: return (0,1)
    lo=min(v-e for v,e in pairs); hi=max(v+e for v,e in pairs)
    if ref is not None: lo=min(lo,ref); hi=max(hi,ref)
    if ref == 1.: lo=min(lo,.95); hi=max(hi,1.05)
    if ref == 0.: lo=min(lo,-1.); hi=max(hi,1.)
    span=max(hi-lo,.002); return lo-.12*span,hi+.12*span
def legend(series):
    h=[Line2D([0],[0],marker=s.get("marker","o"),linestyle="none",
        markerfacecolor=s.get("face",s["color"]),markeredgecolor=s["color"],
        color=s["color"],markersize=5,label=s["label"]) for s in series]
    return h,[s["label"] for s in series]
def draw(ax,series,ref,*,family,figure,unit="SF"):
    if ref is not None: ax.axhline(ref,color="#6D7C82",lw=.9,ls=(0,(3,2)),zorder=0)
    offsets=compact_offsets(len(series))
    vs,es=[],[]
    for si,s in enumerate(series):
        for pi,p in enumerate(s.get("points",[])):
            if not p: raise ValueError(f"missing point {family}/{figure}/{si}/{pi}")
            audit_point(family,figure,s["label"],pi,pi+offsets[si],p)
            if p.get("status")!="VALID": continue
            v,e=p.get("value",math.nan),p.get("error",math.nan)
            if not math.isfinite(v) or not math.isfinite(e) or e<0: continue
            ax.errorbar(pi+offsets[si],v,yerr=e,fmt=s.get("marker","o"),color=s["color"],
                markerfacecolor=s.get("face",s["color"]),markeredgecolor=s["color"],
                markersize=4.2,elinewidth=1,capsize=2.4,capthick=.9,linestyle="none",zorder=3)
            vs.append(v);es.append(e)
            record(family,figure,p["table"],p["key"],s["label"],v,e,unit)
    ax._flavour_origin_values=(ref,list(vs),list(es))
    if vs: ax.set_ylim(*limits(vs,es,ref))
    ax.set_xlim(-.55,3.55);ax.set_xticks(range(4),PT_LABELS)
    ax.grid(axis="y",color=GRID,lw=.65);ax.set_axisbelow(True)
def six_pc(title,builder,out,folder,stem,family,ylabel="Truth SF",ref=1.,shared_y=False):
    fig,axs=plt.subplots(2,3,figsize=(13,6.8),sharex=True,constrained_layout=True)
    allv,alle=[],[]; last=[]
    for rank,ax in zip(RANKS,axs.flat):
        series=builder(rank);last=series
        for s in series:
            for p in s.get("points",[]):
                if p and p.get("status")=="VALID" and math.isfinite(p.get("value",math.nan)):
                    allv.append(p["value"]);alle.append(p["error"])
        draw(ax,series,ref,family=family,figure=stem)
        ax.set_title(f"PCBT {wp(rank)}",loc="left",pad=4);ax.set_xlabel("Probe pT [GeV]")
    if allv and shared_y:
        lim=limits(allv,alle,ref)
        for ax in axs.flat: ax.set_ylim(*lim)
    axs[0,0].set_ylabel(ylabel);axs[1,0].set_ylabel(ylabel)
    h,l=legend(last)
    if h: fig.legend(h,l,loc="upper center",ncol=min(len(l),6),frameon=False,bbox_to_anchor=(.5,1.04))
    fig.suptitle(title,fontsize=12,y=1.075)
    return save(fig,out,folder,stem,family)
def one_pt(title,series,out,folder,stem,family,ylabel="Truth SF",ref=1.,unit="SF"):
    fig,ax=plt.subplots(figsize=(8.6,4.8),constrained_layout=True)
    draw(ax,series,ref,family=family,figure=stem,unit=unit)
    ax.set_title(title,loc="left");ax.set_xlabel("Probe pT [GeV]");ax.set_ylabel(ylabel)
    h,l=legend(series)
    if h: ax.legend(h,l,frameon=False,ncol=min(len(l),5),loc="best")
    return save(fig,out,folder,stem,family)
def eta_plot(title,builder,out,folder,stem,family,ylabel="Truth SF",ref=1.):
    fig,axs=plt.subplots(2,2,figsize=(11,7),sharey=True,constrained_layout=True)
    vs,es=[],[]; gathered=[]
    for i,ax in enumerate(axs.flat):
        ss=builder(ETA[i]);gathered.append(ss)
        for s in ss:
            for p in s.get("points",[]):
                if p and p.get("status")=="VALID" and math.isfinite(p.get("value",math.nan)):
                    vs.append(p["value"]);es.append(p["error"])
        draw(ax,ss,ref,family=family,figure=stem)
        ax.set_title(ETA_LABELS[i],loc="left",pad=4);ax.set_xlabel("Probe pT [GeV]")
    if vs:
        lim=limits(vs,es,ref)
        for ax in axs.flat: ax.set_ylim(*lim)
    axs[0,0].set_ylabel(ylabel);axs[1,0].set_ylabel(ylabel)
    h,l=legend(gathered[0] if gathered else [])
    if h: fig.legend(h,l,loc="upper center",ncol=min(len(l),6),frameon=False,bbox_to_anchor=(.5,1.035))
    fig.suptitle(title,fontsize=12,y=1.075)
    return save(fig,out,folder,stem,family)

def make_composition(comp,out):
    made={}; popgens={"tt_e_blep":("pp8","sherpa"),"tt_mu_wprobe":("pp8","sherpa"),
                      "tt_combined":("pp8","sherpa"),"zll_leading":("pp8","madgraph","sherpa")}
    specs=[("truth_flavour",None,"Selected-probe truth flavour"),
           ("qg_all_probes","all selected probes","All-probe association")]
    specs += [("qg_by_truthflavour",f,f"Truth-{f} association") for f in FLAVOURS]
    palette={"light":"#B6D6C6","charm":"#89AABD","bottom":"#D6B36F","other":"#BEC7CA",
        "q-associated":"#76A88F","quark-associated":"#76A88F","uds-associated":"#76A88F","c-associated":"#76A88F",
        "b-associated":"#76A88F","gluon-associated":"#D18A69","other/unclassified":"#BEC7CA"}
    for region,(pop,_label) in POPS.items():
        for fam,flav,title in specs:
            for mode in ("integrated","by_pt"):
                selected=[r for r in comp if r["probe_population"]==pop and r["category_family"]==fam
                    and (flav is None or r["truth_flavour"]==flav) and r["generator"] in popgens[pop]
                    and ((mode=="integrated" and r["pt_bin"]=="all_common") or
                         (mode=="by_pt" and r["pt_bin"]!="all_common"))]
                if not selected: continue
                gens=[g for g in popgens[pop] if any(r["generator"]==g for r in selected)]
                fld="truth_flavour" if fam=="truth_flavour" else "association_category"
                have={r[fld] for r in selected}
                desired=( ["light","charm","bottom","other"] if fam=="truth_flavour" else
                    ["quark-associated","gluon-associated","other/unclassified"] if fam=="qg_all_probes" else
                    ["uds-associated","gluon-associated","other/unclassified"] if flav=="light" else
                    ["c-associated","gluon-associated","other/unclassified"] if flav=="c" else
                    ["b-associated","gluon-associated","other/unclassified"] )
                cats=[c for c in desired if c in have]
                folder=("01_probe_composition/truth_flavour" if fam=="truth_flavour" else
                    "01_probe_composition/all_probe_qg" if fam=="qg_all_probes" else f"01_probe_composition/by_truthflavour/{flav}")
                if mode=="integrated":
                    fig,ax=plt.subplots(figsize=(8.5,max(3.5,.66*len(gens)+1.7)))
                    y=np.arange(len(gens));left=np.zeros(len(gens))
                    stem=f"{region}_{fam}_{flav or 'all'}_{mode}"
                    for cat in cats:
                        vals=[]
                        for gen in gens:
                            r=next((r for r in selected if r["generator"]==gen and r[fld]==cat),None)
                            vals.append(num(r,"fraction",0.) if r else 0.)
                            if r:
                                record("composition",stem,"01_probe_composition/PROBE_COMPOSITION.csv",
                                    key_for(r,("category_family","generator","probe_population","truth_flavour","association_category","pt_bin")),
                                    ("q-associated" if fam=="qg_all_probes" and cat=="quark-associated" else cat),
                                    num(r,"fraction"),num(r,"fraction_error"),"fraction")
                        cat_label="q-associated" if fam=="qg_all_probes" and cat=="quark-associated" else cat
                        ax.barh(y,vals,left=left,color=palette.get(cat,"#9AA8AD"),edgecolor="white",lw=.5,label=cat_label)
                        for gi,v in enumerate(vals):
                            if v>=.12: ax.text(left[gi]+v/2,gi,f"{100*v:.0f}%",ha="center",va="center",fontsize=7)
                        left+=np.asarray(vals)
                    ax.set_yticks(y,[GEN_LABEL[g] for g in gens]);ax.set_xlim(0,1);ax.invert_yaxis()
                    ax.set_xlabel("Selected-probe fraction");ax.set_title(title,loc="left")
                    ax.grid(axis="x",color=GRID,lw=.6);ax.set_axisbelow(True)
                    handles,labels=ax.get_legend_handles_labels()
                    fig.legend(handles,labels,ncol=len(cats),frameon=False,loc="lower center",bbox_to_anchor=(.56,.035))
                    fig.subplots_adjust(left=.18,right=.98,top=.84,bottom=.28)
                else:
                    fig,axs=plt.subplots(2,2,figsize=(10.4,7.1),constrained_layout=True)
                    stem=f"{region}_{fam}_{flav or 'all'}_{mode}"
                    for pi,ax in enumerate(axs.flat):
                        ptlab=PT_LABELS[pi];y=np.arange(len(gens));left=np.zeros(len(gens))
                        for cat in cats:
                            vals=[]
                            for gen in gens:
                                r=next((r for r in selected if r["generator"]==gen and r["pt_bin"]==ptlab and r[fld]==cat),None)
                                vals.append(num(r,"fraction",0.) if r else 0.)
                                if r:
                                    record("composition",stem,"01_probe_composition/PROBE_COMPOSITION.csv",
                                        key_for(r,("category_family","generator","probe_population","truth_flavour","association_category","pt_bin")),
                                        ("q-associated" if fam=="qg_all_probes" and cat=="quark-associated" else cat),
                                        num(r,"fraction"),num(r,"fraction_error"),"fraction")
                            cat_label="q-associated" if fam=="qg_all_probes" and cat=="quark-associated" else cat
                            ax.barh(y,vals,left=left,color=palette.get(cat,"#9AA8AD"),edgecolor="white",lw=.5,label=cat_label)
                            for gi,v in enumerate(vals):
                                if v>=.18: ax.text(left[gi]+v/2,gi,f"{100*v:.0f}%",ha="center",va="center",fontsize=6.7)
                            left+=np.asarray(vals)
                        ax.set_xlim(0,1);ax.set_yticks(y,[GEN_LABEL[g] for g in gens]);ax.invert_yaxis()
                        ax.set_title(ptlab+" GeV",loc="left");ax.grid(axis="x",color=GRID,lw=.5);ax.set_axisbelow(True)
                    axs[1,0].set_xlabel("Selected-probe fraction");axs[1,1].set_xlabel("Selected-probe fraction")
                    axs[0,0].set_ylabel(title);axs[1,0].set_ylabel(title)
                    h,l=axs[0,0].get_legend_handles_labels()
                    fig.legend(h,l,loc="upper center",ncol=len(cats),frameon=False,bbox_to_anchor=(.5,1.04))
                    fig.suptitle(title+" by pT",y=1.08,fontsize=12)
                stem=f"{region}_{fam}_{flav or 'all'}_{mode}"
                made[(pop,fam,flav,mode)]=save(fig,out,folder,stem,"composition")
    return made

def assoc_configs(pair):
    return {"ttbar_combined":[("combined","PhPy8/Sherpa")],"zll":[("zll",pair)],
        "ttbar_vs_zll":[("combined","PhPy8/Sherpa"),("zll",pair)],
        "regions_e_mu_zll":[("e","PhPy8/Sherpa"),("mu","PhPy8/Sherpa"),("zll",pair)]}
def assoc_series(flavour,rank,configs,data,idx,eta=None,inclusive=False):
    origins=(ASSOC_ORIGIN[flavour],"gluon-associated")
    if inclusive: origins=("inclusive",)+origins
    result=[]
    for region,pair in configs:
        pop=POPS[region][0]
        for origin in origins:
            col="gluon-associated" if origin=="gluon-associated" else ("inclusive" if origin=="inclusive" else "associated")
            pts=[]
            for pt in PT:
                pts.append(get_sf(data,idx,pop,flavour,origin,rank,pt,pair) if eta is None
                           else get_eta(idx,pop,flavour,origin,rank,pt,eta,pair))
            label=f"{POPS[region][1]} {label_origin(flavour,origin)}" if len(configs)>1 else label_origin(flavour,origin)
            result.append({"label":label,"color":COLORS[col],"marker":MARKERS[region],"points":pts})
    return result
def make_association(data,idx,out):
    made={}
    for flav in FLAVOURS:
        for pair in ("PhPy8/Sherpa","MGPy8/Sherpa"):
            pf="primary" if pair=="PhPy8/Sherpa" else "zll_mg_sherpa"
            for name,configs in assoc_configs(pair).items():
                title=f"{FLAVOUR_LABEL[flav]} · q/g-associated truth SF · {name.replace('_',' ')}"
                stem=f"{flav}_{name}_{pf}_qg_sf_all_pcbs"
                path=six_pc(title,lambda r,c=configs,f=flav:assoc_series(f,r,c,data,idx),
                    out,f"02_qg_truth_sf/eta_integrated/overview_3x2/{flav}/{pf}",stem,"qg_sf_overview",
                    shared_y=False)
                made[("overview",flav,name,pair)]=path
                six_pc(title+" · inclusive backup",lambda r,c=configs,f=flav:assoc_series(f,r,c,data,idx,inclusive=True),
                    out,f"02_qg_truth_sf/eta_integrated/inclusive_backup/{flav}/{pf}",
                    f"{flav}_{name}_{pf}_inclusive_backup","qg_sf_inclusive_backup")
                for rank in RANKS:
                    s=assoc_series(flav,rank,configs,data,idx)
                    p=one_pt(f"{FLAVOUR_LABEL[flav]} · PCBT {wp(rank)}",s,out,
                        f"02_qg_truth_sf/eta_integrated/individual_wp/{flav}/{pf}",
                        f"{flav}_{rank}_{name}_{pf}_qg_sf_pt","qg_sf_individual_pt")
                    e=eta_plot(f"{FLAVOUR_LABEL[flav]} · PCBT {wp(rank)}",
                        lambda eta,r=rank,c=configs,f=flav:assoc_series(f,r,c,data,idx,eta),
                        out,f"02_qg_truth_sf/pt_eta/{flav}/{pf}",
                        f"{flav}_{rank}_{name}_{pf}_qg_sf_pt_eta","qg_sf_pt_eta")
                    made[("pt",flav,name,pair,rank)]=p;made[("eta",flav,name,pair,rank)]=e
    return made

def add_composition_headlines(made,data,out):
    for family,flavour,mode,stem,title in (
        ("truth_flavour",None,"integrated","all_probe_truth_flavour","Selected-probe truth flavour"),
        ("qg_all_probes","all selected probes","integrated","all_probe_association","All-probe association"),
        ("qg_by_truthflavour","light","by_pt","all_probe_light_association_pt","Truth-light association by pT")):
        made[("multi",family,flavour,mode)]=multi_probe_composition(data["comp"],out,family,flavour,
            mode=="by_pt",stem,title)

def multi_probe_composition(rows,out,family,flavour,by_pt,stem,title):
    fig,axs=plt.subplots(2,2,figsize=(13,8),constrained_layout=True)
    field="truth_flavour" if family=="truth_flavour" else "association_category"
    cats=(["light","charm","bottom","other"] if family=="truth_flavour" else
          ["uds-associated","gluon-associated","other/unclassified"] if flavour=="light" else
          ["quark-associated","gluon-associated","other/unclassified"])
    palette=["#76A88F","#D18A69","#89AABD","#BEC7CA"]
    for ax,(region,(pop,label)) in zip(axs.flat,POPS.items()):
        gens=("pp8","madgraph","sherpa") if region=="zll" else ("pp8","sherpa")
        selected=[r for r in rows if r["probe_population"]==pop and r["category_family"]==family
            and (flavour is None or r["truth_flavour"]==flavour)]
        keys=[(pt,g) for pt in PT_LABELS for g in gens] if by_pt else [("all_common",g) for g in gens]
        left=np.zeros(len(keys));ys=np.arange(len(keys))
        for cat,color in zip(cats,palette):
            vals=[]
            for pt,g in keys:
                found=[r for r in selected if r["pt_bin"]==pt and r["generator"]==g and r[field]==cat]
                if len(found)!=1: raise ValueError(f"composition source {pop}/{family}/{cat}/{pt}/{g}: {len(found)}")
                r=found[0];v=num(r,"fraction");vals.append(v)
                record("composition_headline",stem,"01_probe_composition/PROBE_COMPOSITION.csv",
                    key_for(r,("category_family","generator","probe_population","truth_flavour","association_category","pt_bin")),
                    cat,v,num(r,"fraction_error"),"fraction")
            ax.barh(ys,vals,left=left,color=color,edgecolor="white",lw=.5,label=cat.replace("quark-associated","q-associated"))
            left+=vals
        if not np.allclose(left,1,rtol=0,atol=1e-8): raise ValueError(f"headline composition closure {pop}")
        ax.set_xlim(0,1);ax.set_yticks(ys,[f"{pt} · {GEN_LABEL[g]}" if by_pt else GEN_LABEL[g] for pt,g in keys])
        ax.invert_yaxis();ax.set_title(label,loc="left");ax.set_xlabel("Selected-probe fraction")
    handles,labels=axs[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper center",bbox_to_anchor=(.5,1.04),ncol=len(cats),frameon=False)
    fig.suptitle(title,y=1.08)
    return save(fig,out,"01_probe_composition/multi_probe",stem,"composition_headline")

def regional_contrast(data,out):
    def builder(rank):
        result=[]
        for region in POPS:
            pts=[]
            for pt in PT:
                r=next(r for r in data["assoc"] if r["region"]==region and r["truth_flavour"]=="light"
                    and int(r["rank"])==rank and float(r["pt_low"])==pt[0])
                pts.append(row_point(r,"TABLES/ASSOCIATION_CONTRAST_PT.csv",
                    ("region","truth_flavour","rank","pt_low"),
                    "delta_sf_associated_minus_g_pct_points","delta_error_pct_points"))
            result.append({"label":POPS[region][1],"color":COLORS[region],"marker":MARKERS[region],"points":pts})
        return result
    return six_pc("Light uds-associated minus g-associated SF · regional comparison",builder,out,
        "02_qg_truth_sf/contrast/light","regional_light_qg_contrast_all_pcbs","regional_contrast",
        ylabel="100(SF uds − SF g) [pp]",ref=0)

def make_headlines(out,comp,assoc,topo,cf,raw,gen):
    dest=out/"00_HEADLINE";dest.mkdir(parents=True,exist_ok=True)
    picks=[
      ("01_selected_probe_truth_flavour_integrated",comp[("multi","truth_flavour",None,"integrated")]),
      ("02_selected_probe_qg_integrated",comp[("multi","qg_all_probes","all selected probes","integrated")]),
      ("03_truth_light_qg_by_pt",comp[("multi","qg_by_truthflavour","light","by_pt")]),
      ("04_light_qg_sf_ttbar_all_pcbs",assoc[("overview","light","ttbar_combined","PhPy8/Sherpa")]),
      ("05_light_qg_sf_zll_all_pcbs",assoc[("overview","light","zll","PhPy8/Sherpa")]),
      ("06_light_qg_sf_contrast_by_region",out/"02_qg_truth_sf/contrast/light/regional_light_qg_contrast_all_pcbs.png"),
      ("07_light_topology_all_pcbs_combined_vs_zll",topo[("overview","light","combined_vs_zll","PhPy8/Sherpa")]),
      ("08_light_topology_all_pcbs_regions",topo[("overview","light","e_mu_zll","PhPy8/Sherpa")]),
      ("09_light_topology_fixed_uds",topo[("fixed_pt","light","quark-associated","combined_vs_zll","PhPy8/Sherpa",2)]),
      ("10_light_counterfactual_by_pt",cf[("by_pt","combined")]),
      ("11_light_composition_contribution_by_pt",cf[("composition","combined")]),
      ("12_light_raw_sf_same_generator",raw[("PhPy8/Sherpa","light",2)]),
      ("13_light_raw_sf_calibration_pair",raw[("MGPy8/Sherpa","light",2)]),
      ("14_zll_generator_comparison",gen[("overview","light","inclusive")])]
    stems=[]
    for stem,src in picks:
        shutil.copy2(src,dest/f"{stem}.png");shutil.copy2(src.with_suffix(".pdf"),dest/f"{stem}.pdf");stems.append(stem)
    return stems

def save_tables(data,out):
    rows=[
      ("TABLES/ASSOCIATION_SCAN.csv",data["assoc_summary"]),
      ("TABLES/TOPOLOGY_GLOBAL_TESTS.csv",data["topology_tests"]),
      ("TABLES/COUNTERFACTUAL_INTEGRATED.csv",data["cf_summary"]),
      ("TABLES/ZLL_GENERATOR_RATIOS.csv",data["generators"]),
      ("TABLES/ASSOCIATION_CONTRAST_PT.csv",data["assoc"]),
      ("TABLES/TOPOLOGY_FIXED_ASSOCIATION_PT.csv",data["topology"]),
      ("TABLES/COUNTERFACTUAL_PT.csv",data["cf"]),
      ("TABLES/COUNTERFACTUAL_PT_ETA.csv",data["cf_eta"]),
      ("TABLES/ASSOCIATION_CONTRAST_PT_ETA_JOINT_SUPPORT.csv",data["cell_assoc"])]
    for rel,rs in rows: write_csv(out/rel,rs)

def copy_supporting(out):
    for src,dst in (("08_w_probe_position","07_w_probe_position"),
                    ("09_charm_supporting","08_charm_supporting"),
                    ("10_bottom_control","09_bottom_control"),
                    ("11_pcbt_redistribution","10_pcbt_redistribution")):
        p=SOURCE_V10/src
        if p.is_dir(): shutil.copytree(p,out/dst,dirs_exist_ok=True)
    for src,dst in (("TABLES/ASSOCIATION_DEPENDENCE_SCAN.csv","11_complete_systematics/ASSOCIATION_DEPENDENCE_SCAN_V10.csv"),
                    ("TABLES/TOPOLOGY_DEPENDENCE_SCAN.csv","11_complete_systematics/TOPOLOGY_DEPENDENCE_SCAN_V10.csv"),
                    ("TABLES/ASSOCIATION_PT_ETA_TESTS.csv","11_complete_systematics/ASSOCIATION_PT_ETA_TESTS_V10.csv")):
        p=SOURCE_V10/src
        if p.is_file():
            q=out/dst;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)

def redraw_charm_supporting(out):
    """Keep the saved charm control values, with compact unconnected pT points."""
    source=read_csv(out/"08_charm_supporting/CHARM_SUPPORTING_ETA_INTEGRATED.csv")
    corrected=V9.build_charm_support(V10.primitive_index(read_csv(out/"12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv")))
    if len(source)!=len(corrected): raise ValueError("charm control row-count mismatch")
    for old,new in zip(source,corrected):
        if (int(old["rank"]),num(old,"pt_low"),num(old,"pt_high"))!=(int(new["rank"]),num(new,"pt_low"),num(new,"pt_high")):
            raise ValueError("charm control bin-key mismatch")
        for field in ("R_PhPy8","R_PhPy8_error","R_Sherpa","R_Sherpa_error","Q_PhPy8_over_Sherpa","Q_error"):
            if not V10.close(num(old,field),num(new,field)): raise ValueError(f"charm control numerical closure {field}")
    write_csv(out/"08_charm_supporting/CHARM_SUPPORTING_ETA_INTEGRATED.csv",corrected)
    rows=[r for r in corrected if int(r["rank"])==4]
    if len(rows)!=4 or any(r["support_status"]!="VALID" for r in rows):
        raise ValueError("expected four supported saved charm77–70 control bins")
    fig,axs=plt.subplots(1,2,figsize=(11.4,4.5),constrained_layout=True)
    for ax,specs,ylabel in (
        (axs[0],(("R_PhPy8","R_PhPy8_error","PhPy8","#376F93","o"),
                 ("R_Sherpa","R_Sherpa_error","Sherpa","#C86F43","s")),"Efficiency ratio ttbar / Zll"),
        (axs[1],(("Q_PhPy8_over_Sherpa","Q_error","PhPy8/Sherpa","#3F8067","D"),),"Generator double ratio")):
        vs,es=[],[]
        for offset,(field,ef,label,color,marker) in zip(compact_offsets(len(specs)),specs):
            vals=[num(r,field) for r in rows];errs=[num(r,ef) for r in rows]
            if not all(math.isfinite(v) and math.isfinite(e) and e>=0 for v,e in zip(vals,errs)):
                raise ValueError("nonfinite charm control")
            ax.errorbar(np.arange(4)+offset,vals,yerr=errs,fmt=marker,color=color,capsize=2.5,linestyle="none",label=label)
            vs+=vals;es+=errs
        ax.set_ylim(*limits(vs,es,1.));ax.set_xticks(range(4),PT_LABELS)
        ax.set_xlim(-.55,3.55);ax.axhline(1,color="#66777F",ls="--",lw=.9)
        ax.set_xlabel("Probe pT [GeV]");ax.set_ylabel(ylabel);ax.legend(frameon=False)
        ax.grid(axis="y",color=GRID,lw=.6)
    fig.suptitle("Charm jets · PCBT77–70 · eta-integrated control")
    save_pair(fig,out/"08_charm_supporting/charm_supporting_77_70_eta_integrated.png")

def copy_supporting_values():
    source=SOURCE_V10/"PLOTTED_VALUES.csv"
    if not source.is_file(): raise FileNotFoundError(f"missing v10 plotted-value index: {source}")
    selected={
        ("w_position_composition","w_position_composition"):"07_w_probe_position",
        ("w_position_hard_match","w_position_composition"):"07_w_probe_position",
        ("charm_supporting","charm_77_70"):"08_charm_supporting",
        ("pcbt_redistribution_example","pcbt_exclusive_cumulative_topology_residual"):"10_pcbt_redistribution",
    }
    table_prefix={"08_w_probe_position/":"07_w_probe_position/",
                  "09_charm_supporting/":"08_charm_supporting/",
                  "11_pcbt_redistribution/":"10_pcbt_redistribution/"}
    for row in read_csv(source):
        target=selected.get((row.get("family",""),row.get("figure","")))
        if target is None: continue
        copied=dict(row)
        copied["figure"]=f"{target}/{Path(row['figure']).name}"
        for old,new in table_prefix.items():
            if copied["source_table"].startswith(old):
                copied["source_table"]=new+copied["source_table"][len(old):]
                break
        PLOT_VALUES.append(copied)

def validate_triangle(data):
    def rn(x): return {"PhPy8/Sh":"PhPy8/Sherpa","MGPy8/Sh":"MGPy8/Sherpa","MGPy8/PhPy8":"MGPy8/PhPy8"}.get(x,x)
    ix={(r["truth_flavour"],r["origin"],int(r["rank"]),float(r["pt_low"]),rn(r["generator_ratio"])):r for r in data["generators"]}
    count=0;maxdiff=0.
    for f in FLAVOURS:
      for o in ("inclusive","quark-associated","gluon-associated","other-or-unclassified"):
       for rank in RANKS:
        for pt in PT:
         a=ix.get((f,o,rank,pt[0],"PhPy8/Sherpa"));b=ix.get((f,o,rank,pt[0],"MGPy8/Sherpa"));c=ix.get((f,o,rank,pt[0],"MGPy8/PhPy8"))
         if not all(r and r.get("support_status")=="VALID" for r in (a,b,c)): continue
         d=abs(num(b,"value")/num(a,"value")-num(c,"value"));count+=1;maxdiff=max(maxdiff,d)
         if d>2e-12: raise ValueError(f"generator triangle identity failed: {f}/{o}/{rank}/{pt}, diff={d}")
    return count,maxdiff

def copy_backup_tables(out):
    for src,dst in (("TABLES/ASSOCIATION_DEPENDENCE_SCAN.csv","11_complete_systematics/ASSOCIATION_DEPENDENCE_SCAN_V10.csv"),
                    ("TABLES/TOPOLOGY_DEPENDENCE_SCAN.csv","11_complete_systematics/TOPOLOGY_DEPENDENCE_SCAN_V10.csv"),
                    ("TABLES/ASSOCIATION_PT_ETA_TESTS.csv","11_complete_systematics/ASSOCIATION_PT_ETA_TESTS_V10.csv")):
        p=SOURCE_V10/src
        if p.is_file():
            q=out/dst;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)

def write_docs(out,checks,headline,data):
    comp=data["comp"]
    qg=[r for r in comp if r["category_family"]=="qg_by_truthflavour" and r["truth_flavour"]=="light" and r["pt_bin"]=="all_common"]
    lines=["| Probe | Generator | uds-associated | g-associated | other |","|---|---|---:|---:|---:|"]
    for pop,label in POPS.values():
        for gen in ("pp8","sherpa","madgraph"):
            rs=[r for r in qg if r["probe_population"]==pop and r["generator"]==gen]
            if rs:
                d={r["association_category"]:num(r,"fraction",0.) for r in rs}
                lines.append(f"| {label} | {GEN_LABEL[gen]} | {100*d.get('uds-associated',0):.1f}% | {100*d.get('gluon-associated',0):.1f}% | {100*d.get('other/unclassified',0):.1f}% |")
    assoc=["| Region | PCBT | associated − g [pp] | uncertainty [pp] | p (supported-pT vector) | supported pT bins |","|---|---|---:|---:|---:|---:|"]
    for r in data["assoc_summary"]:
        if r["truth_flavour"]=="light":
            assoc.append(f"| {r['region']} | {r['working_point']} | {fmt_num(num(r,'weighted_contrast_pp'),'+.2f')} | {fmt_num(num(r,'weighted_uncertainty_pp'),'.2f')} | {fmt_num(num(r,'p_value'),'.3g')} | {r['n_supported_pt_bins']} |")
    cfidx={(r["region"],int(r["rank"]),r["quantity"]):r for r in data["cf_summary"]}
    cf=["| Region | PCBT | observed [%] | matched [%] | p observed | p matched |","|---|---|---:|---:|---:|---:|"]
    for region in ("e","mu","combined"):
        for rank in RANKS:
            a=cfidx.get((region,rank,"observed"));b=cfidx.get((region,rank,"qg_matched"))
            if a and b: cf.append(f"| {region}/Zll | {wp(rank)} | {fmt_num(num(a,'weighted_mean'),'+.2f')} ± {fmt_num(num(a,'weighted_error'),'.2f')} | {fmt_num(num(b,'weighted_mean'),'+.2f')} ± {fmt_num(num(b,'weighted_error'),'.2f')} | {fmt_num(num(a,'p_value'),'.3g')} | {fmt_num(num(b,'p_value'),'.3g')} |")
    vlines="\n".join(f"- **{r['result']}** {r['check']}: {r['details']}" for r in checks)
    report=f"""# Run-3 flavour-origin and topology comparison — final_v12

## Observation: selected-probe composition

Composition bars use selected-probe primitive yields before normalisation. PartonTruthLabelID categories describe association, not hard-process initiation.

{chr(10).join(lines)}

Integrated truth-flavour, all-probe association, and flavour-conditioned association are in 01_probe_composition; pT dependence is in its by_pt figures and PROBE_COMPOSITION.csv.

## Observation: association-conditioned truth SF

The following eta-integrated truth-light contrast is uds-associated minus g-associated. Eta integration sums primitive yields and event-cluster moments before SF formation. Vector tests use only supported pT bins and do not include unavailable cross-pT covariance.

{chr(10).join(assoc)}

The broad scan remains compatible with no universal q/g-associated truth-SF dependence. Zll light PCBT 90–85 has a suggestive eta-integrated trend, while its 16-cell pT×|eta| diagonal test is compatible with zero (p≈0.267). The mu-W light PCBT 70–65 contrast is a sparse candidate: the corrected pT×|eta| mask has no jointly supported cells. It is not a coherent phase-space measurement. Scan p-values are unadjusted.

## Observation: topology and fixed association

Inclusive topology plots show truth SF before association conditioning; fixed-association plots compare the same category across e+jets bLep, mu+jets W, combined ttbar, and Zll. Individual nonzero cells do not establish an intrinsic topology mechanism.

The primary pairing is ttbar PhPy8/Sherpa versus Zll PhPy8/Sherpa. The mirrored suite uses ttbar PhPy8/Sherpa versus Zll MGPy8/Sherpa and is a calibration-generator comparison.

## Observation: q/g composition counterfactual

The validated counterfactual retains each category's conditional efficiency and replaces actual fractions with the symmetric all-four common composition.

{chr(10).join(cf)}

For the primary controlled PhPy8/Sherpa pairing at PCBT 90–85, the supported-pT vector tests reproduce v10 (three supported pT bins in each comparison): e/Zll p=0.022→0.254, mu/Zll p=0.015→0.086, and combined/Zll p=0.002→0.098. Equalising composition moves each residual toward zero; these matched tests are above 0.05. The mirrored MGPy8/Sherpa Zll comparison does not show the same outcome: its 90–85 matched residuals remain locally nonzero (e/Zll +4.85 ± 1.90%, p=0.0088; mu/Zll +5.92 ± 1.53%, p=0.00075; combined/Zll +5.00 ± 1.25%, p=0.00025; also three supported pT bins each). Since that comparison changes the Zll numerator generator, it diagnoses generator-pair dependence and is not a controlled topology result. All scan p-values are local and unadjusted.

## Interpretation: generator comparison

Zll ratios retain PhPy8/Sherpa, MGPy8/Sherpa, and direct MGPy8/PhPy8. MGPy8 and PhPy8 remain relatively close compared with their separation from Sherpa. This is a multi-ingredient setup comparison, not a pure shower attribution.

## Conclusion

No universal q/g-associated truth-SF dependence is established. Zll light PCBT 90–85 merits only targeted eta-localized inspection if a follow-up is needed. Mu-W light PCBT 70–65 remains sparse and unsupported in the joint eta map.

No intrinsic topology-dependent truth-SF response is established. Fixed-uds central residuals can remain nonzero at low pT, while fixed-g residuals are generally smaller; the scan does not show a covariance-complete coherent residual requiring a new mechanism.

In the controlled PhPy8/Sherpa comparison, association composition is an important contributor to the 90–85 topology residual: matching moves all three regional residuals toward zero and removes their local supported-pT vector significance (three bins in each comparison). This conclusion is pairing-dependent. In the mirrored MGPy8/Sherpa calibration-generator comparison, matched 90–85 residuals remain locally significant. That residual cannot be assigned to intrinsic topology because the Zll generator also changed. At the primary 90–85 point, fixed-uds combined/Zll is marginal (p=0.046 before accounting for the WP/region/category scan), while fixed-g combined/Zll is compatible with zero (p=0.64); no covariance-complete coherent fixed-association residual is established.

The single high-information follow-up, if needed, is a saved-primitive counterfactual at light PCBT 90–85 that holds the primary symmetric q/g reference fractions fixed and swaps only the Zll conditional response from PhPy8 to MGPy8 by pT, eta, and association. This would locate the mirrored shift without launching new production. The current evidence does not justify u/d/s splitting, a topology nuisance, or a broad mechanism campaign.

## Statistical limitations

- Eta-integrated SFs use primitive sums and event-cluster covariance. Combined ttbar pools e+mu primitives; mu-W retains direct cross-eta event-cluster moments.
- Eta-resolved q/g contrasts require both associated and g-associated source SFs to pass support.
- Topology comparisons use independent samples. Counterfactual errors retain the validated finite-difference covariance propagation.
- Full cross-pT×|eta| covariance is unavailable. Diagonal-cell chi-square values are not full-covariance global significances.
- Local scan p-values are unadjusted.

## Validation

{vlines}

Headline pool: {", ".join("00_HEADLINE/"+s for s in headline)}.
"""
    (out/"FINAL_INTERPRETATION.md").write_text(report)
    (out/"CAPTIONS.md").write_text("""# Figure captions

1. Composition fractions are formed from selected-probe primitive weighted yields. Broad q-associated, g-associated, and other categories and truth-flavour-conditioned uds/c/b labels use the saved PartonTruthLabelID definitions.
2. Truth-SF figures show categorical-pT points with vertical statistical error bars. Horizontal offsets separate series; pT bins are not connected. Unity references are shown.
3. Topology figures compare absolute truth SFs before or after fixing association. The primary folders use ttbar and Zll PhPy8/Sherpa; `zll_mg_sherpa_calibration_pair` uses ttbar PhPy8/Sherpa and Zll MGPy8/Sherpa, so it is not a controlled topology comparison.
4. Region-separated six-PCBT overviews use panel-specific y ranges; compare points within a PCBT panel.
5. Counterfactual figures compare observed residuals with the symmetric all-four common-composition result. Composition contribution is observed minus matched. The mirrored MGPy8/Sherpa Zll result is explicitly a calibration-generator comparison.
6. Zll generator ratios are PhPy8/Sherpa, MGPy8/Sherpa, and MGPy8/PhPy8; these are setup comparisons, not a pure shower result.
7. Unsupported points are omitted from canvases. Their statuses, yields, effective entries, and omission reasons are in SUPPORT_AUDIT.csv.
""")
    (out/"README.md").write_text("""# final_v12

Layered presentation suite built from validated final_v10 products and saved Run-3 result tables. No fitting, FastFrames production, or large ntuple scan was run.

- 00_HEADLINE: curated composition, q/g response, topology, counterfactual, raw SF, and generator figures.
- 01_probe_composition: integrated and pT-resolved truth-flavour, all-probe association, and truth-flavour-conditioned stacks.
- 02_qg_truth_sf: eta-integrated all-PCBT q/g SF atlases, individual-WP pT plots, four-eta-panel details, inclusive backups, and contrast summaries.
- 03_topology: inclusive and fixed-association comparisons, with primary and mirrored Zll generator pairings.
- 04_counterfactual: primary and mirrored calibration-generator integrated, pT-resolved, pT×eta, and composition-contribution plots.
- 05_raw_truth_sf: same-generator and calibration-generator absolute SF comparisons.
- 06_zll_generators: three ratios for all flavours, PCBTs, and association categories.
- 07_w_probe_position, 08_charm_supporting, 09_bottom_control, 10_pcbt_redistribution: preserved v10 backups.
- 11_complete_systematics: saved scan tables; 12_diagnostics: primitive moments and full Run-3 source rows.
- PLOTTED_VALUES.csv maps every plotted point to a source table and key. SUPPORT_AUDIT.csv records support/yields and omission reasons.
- VALIDATION.csv and VALIDATION.txt document numerical and structural checks.

Eta-integrated quantities sum primitive yields/moments before efficiencies/SFs; combined ttbar pools e+mu primitives. Joint q/g contrast support requires both associated and g-associated rows. Full cross-pT×|eta| covariance is unavailable, so diagonal-cell tests are not full-covariance global significances; scan p-values are unadjusted.

The `primary` topology folders compare ttbar and Zll PhPy8/Sherpa. The `zll_mg_sherpa_calibration_pair` folders compare ttbar PhPy8/Sherpa with Zll MGPy8/Sherpa and are not pure topology comparisons. Region-separated six-PCBT overviews use panel-specific y ranges; compare points within each PCBT panel.
""")

def main():
    global OUTPUT, SAVE_POOL
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targeted",action="store_true")
    ap.add_argument("--output",type=Path,default=OUTPUT)
    ap.add_argument("--source-v10",type=Path,default=SOURCE_V10)
    ap.add_argument("--results",type=Path,default=RESULTS)
    args=ap.parse_args();OUTPUT=args.output
    if not args.source_v10.is_dir(): raise FileNotFoundError(f"validated final_v10 not found: {args.source_v10}")
    if not args.results.is_dir(): raise FileNotFoundError(f"result table directory not found: {args.results}")
    if OUTPUT.exists() and any(OUTPUT.iterdir()): raise FileExistsError(f"refusing to overwrite non-empty output: {OUTPUT}")
    OUTPUT.mkdir(parents=True,exist_ok=True)
    V10.SOURCE=PLOTS/"final_v9";V10.RESULTS=args.results
    data=V10.populate_tables(OUTPUT)
    checks=V10.validate_source_calculations(data,OUTPUT);source_check_count=len(checks)
    for check in checks: check["scope"]="source_reference_before_support_reclassification"
    full_src=args.source_v10/"12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"
    if not full_src.is_file(): raise FileNotFoundError(f"missing complete source SF table: {full_src}")
    shutil.copy2(full_src,OUTPUT/"12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
    full=read_csv(full_src)
    correct_integrated_support(data)
    idx=indexes(data,full)
    if any(r["support_status"]!=idx["primitive"][key]["support_status"] for key,r in data["primitive_index"].items()):
        raise ValueError("render primitive lookup contains stale support")
    persist_corrected_tables(data,OUTPUT)
    audit_support(data,full,OUTPUT);save_tables(data,OUTPUT)
    if args.targeted:
        from concurrent.futures import ProcessPoolExecutor
        SAVE_POOL=ProcessPoolExecutor(max_workers=3)
        targeted_validation(data,full,OUTPUT)
        SAVE_POOL.shutdown();SAVE_POOL=None
        return
    checks.extend(validate_support_semantics(data))
    from concurrent.futures import ProcessPoolExecutor
    SAVE_POOL=ProcessPoolExecutor(max_workers=3)
    configure()
    composition=make_composition(data["comp"],OUTPUT)
    add_composition_headlines(composition,data,OUTPUT)
    regional_contrast(data,OUTPUT)
    assoc=make_association(data,idx,OUTPUT)
    contrast_paths=make_contrasts(data,OUTPUT)
    contrast_eta_paths=make_contrast_eta(data["cell_assoc"],OUTPUT)
    topo=make_topology(data,idx,OUTPUT)
    cf=make_counterfactual(data,OUTPUT)
    mirror_cf_rows,mirror_cf_eta,mirror_cf_summary=make_mirrored_counterfactual(data,OUTPUT,args.results)
    raw=make_raw(data,idx,OUTPUT)
    gens=make_generators(data,idx,OUTPUT)
    finish_saves()
    if SAVE_POOL is not None: SAVE_POOL.shutdown()
    copy_supporting(OUTPUT)
    redraw_charm_supporting(OUTPUT)
    copy_supporting_values()
    headline=make_headlines(OUTPUT,composition,assoc,topo,cf,raw,gens)
    mirror_rows,mirror_tests,mirror_primary_checks=make_mirrored_topology_tables(OUTPUT)
    triangles,maxdiff=validate_triangle(data)
    if triangles==0: raise ValueError("no supported generator triangles checked")
    mu70=[r for r in data["cell_assoc_tests"] if r["region"]=="mu" and r["truth_flavour"]=="light" and int(r["rank"])==5]
    if len(mu70)!=1 or int(mu70[0]["n_supported_cells"])!=0: raise ValueError("mu-W light 70–65 joint support changed")
    required=[
        OUTPUT/"02_qg_truth_sf/eta_integrated/overview_3x2/light/primary/light_ttbar_combined_primary_qg_sf_all_pcbs.png",
        OUTPUT/"03_topology/inclusive/eta_integrated/overview_3x2/light/primary/light_combined_vs_zll_primary_inclusive_sf_all_pcbs.png",
        OUTPUT/"04_counterfactual/by_pt/combined_observed_vs_matched_by_pt_all_pcbs.png"]
    missing=[str(p) for p in required if not p.is_file()]
    if missing: raise FileNotFoundError(f"required suite output missing: {missing}")
    checks.extend([
      {"check":"v12_eta_integrated_plot_sources","result":"PASS","details":"pT-only SFs use eta-summed primitive/event-cluster products; primary values reproduce v10"},
      {"check":"v12_eta_resolved_plot_sources","result":"PASS","details":f"{sum(r.get('period')=='Run3' for r in full)} Run-3 source rows indexed by generator/origin"},
      {"check":"v12_joint_qg_support","result":"PASS","details":"eta-resolved q/g contrasts retain both-source v10 support mask"},
      {"check":"v12_generator_triangle","result":"PASS","details":f"{triangles} supported cells; maximum ratio identity difference {maxdiff:.3g}"},
      {"check":"v12_mirrored_topology_primitive_calculation","result":"PASS","details":f"mirrored MGPy8/Sherpa topology residuals saved for {len(mirror_rows)} cells; {mirror_primary_checks} primary PhPy8/Sherpa cells close to v10"},
      {"check":"v12_mirrored_counterfactual_primitive_closure","result":"PASS","details":f"MGPy8/Sherpa all-four counterfactual has {len(mirror_cf_rows)} eta-integrated and {len(mirror_cf_eta)} pT×eta cells; observed values/errors and own-composition closure checked from saved primitives"},
      {"check":"v12_muW_70_65_joint_support","result":"PASS","details":"mu-W truth-light PCBT 70–65 remains 0/16 supported pT×|eta| cells"},
      {"check":"v12_required_families_present","result":"PASS","details":f"all-PCBT examples exist; contrast atlases={len(contrast_paths)}, pT×eta contrast panels={len(contrast_eta_paths)}, headline pool={len(headline)}"}])
    png={p.relative_to(OUTPUT).with_suffix("") for p in OUTPUT.rglob("*.png")}
    pdf={p.relative_to(OUTPUT).with_suffix("") for p in OUTPUT.rglob("*.pdf")}
    if png!=pdf: raise ValueError(f"PNG/PDF mismatch: png-only={len(png-pdf)}, pdf-only={len(pdf-png)}")
    if not PLOT_VALUES: raise ValueError("no plotted values recorded")
    write_point_audit(OUTPUT)
    write_csv(OUTPUT/"12_diagnostics/AXIS_LIMITS.csv",AXIS_AUDIT)
    write_csv(OUTPUT/"PLOTTED_VALUES.csv",PLOT_VALUES)
    write_csv(OUTPUT/"12_diagnostics/FIGURE_FAMILY_COUNTS.csv",
        [{"family":k,"figure_count":v,"png_count":v,"pdf_count":v} for k,v in sorted(FAMILY_COUNTS.items())])
    write_csv(OUTPUT/"SUPPORT_AUDIT.csv",SUPPORT_ROWS)
    fraction_sums=defaultdict(float)
    for row in data["comp"]:
        key=(row["category_family"],row["probe_population"],row["generator"],row["pt_bin"],
             row["truth_flavour"] if row["category_family"]=="qg_by_truthflavour" else "")
        fraction_sums[key]+=num(row,"fraction")
    max_fraction_closure=max(abs(value-1.) for value in fraction_sums.values())
    if max_fraction_closure>1e-8: raise ValueError(f"composition fractions do not close: {max_fraction_closure}")
    if any(row.get("support_status")=="VALID" and
           (row.get("quark_associated_support_status")!="VALID" or row.get("gluon_associated_support_status")!="VALID")
           for row in data["cell_assoc"]):
        raise ValueError("an eta-resolved q/g contrast passed support without both source SFs")
    source_tables={row["source_table"] for row in PLOT_VALUES}
    missing_sources=[source for source in source_tables if not (OUTPUT/source).is_file()]
    if missing_sources: raise FileNotFoundError(f"plotted values reference missing tables: {missing_sources}")
    family_total=sum(FAMILY_COUNTS.values())
    if not PLOT_VALUES or family_total!=1298:
        raise ValueError(f"unexpected rendered-family structure: family_total={family_total}, plotted_values={len(PLOT_VALUES)}")
    if len(contrast_eta_paths)!=72:
        raise ValueError(f"expected 72 supported-mask eta contrast atlases, got {len(contrast_eta_paths)}")
    checks.extend([
      {"check":"v12_png_pdf_pairing","result":"PASS","details":f"{len(png)} matching PNG/PDF stems; no unmatched files"},
      {"check":"v12_systematic_family_coverage","result":"PASS","details":f"{family_total} generated figures across {len(FAMILY_COUNTS)} families; headline and supporting copies are additional"},
      {"check":"v12_composition_fraction_closure","result":"PASS","details":f"{len(fraction_sums)} integrated/pT stacks; maximum closure {max_fraction_closure:.3g}"},
      {"check":"v12_eta_resolved_association_contrast_figures","result":"PASS","details":f"{len(contrast_eta_paths)} four-eta-panel figures use the corrected both-source support mask"},
      {"check":"v12_both_source_contrast_support","result":"PASS","details":"all valid pT×eta q/g contrasts require both associated and g-associated support"},
      {"check":"v12_plotted_values_resolve","result":"PASS","details":f"{len(PLOT_VALUES)} plotted values resolve to saved source tables"}])
    write_csv(OUTPUT/"VALIDATION.csv",checks)
    (OUTPUT/"VALIDATION.txt").write_text(
        f"final_v12: {len(checks)} checks ({source_check_count} reused numerical checks + {len(checks)-source_check_count} v11 checks).\n"
        f"Figure pairs: {len(png)}; plotted values: {len(PLOT_VALUES)}; support rows: {len(SUPPORT_ROWS)}.\n"
        f"Generator triangles: {triangles}; maximum difference: {maxdiff:.6g}.\n"
        "Commands: python -m py_compile plot_flavour_origin_final_v12.py; git diff --check.\n")
    write_docs(OUTPUT,checks,headline,data)
    write_extended_report(OUTPUT)
    write_v12_docs(OUTPUT,data)
    from audit_flavour_origin_v12 import complete_audit, validate_saved_numerics
    candidates,resolutions=complete_audit(OUTPUT)
    checks.extend(validate_saved_numerics(OUTPUT))
    checks.extend([
        {"check":"v12_every_point_has_primitive_omission_reason","result":"PASS","details":f"{len(candidates)} candidates enriched with exact source rows and numerical support"},
        {"check":"v12_every_plotted_value_resolves_source_rows","result":"PASS","details":f"{len(resolutions)} plotted numbers resolve to explicit source row sets"}])
    write_csv(OUTPUT/"VALIDATION.csv",checks)
    with (OUTPUT/"VALIDATION.txt").open("a") as stream:
        stream.write(f"Final audit: {len(checks)} checks; {len(candidates)} render candidates; {len(resolutions)} plotted source resolutions.\n")
    print(f"final_v12 complete: checks={len(checks)} figure_pairs={len(png)}")
    print(f"output={OUTPUT}")
    print(f"plotted_values={len(PLOT_VALUES)} support_rows={len(SUPPORT_ROWS)}")
    print("families="+", ".join(f"{k}:{v}" for k,v in sorted(FAMILY_COUNTS.items())))
    print("headline="+", ".join(headline))

def make_contrasts(data,out):
    paths=[]
    for region,_pop,_label in V10.REGIONS:
        for flav in FLAVOURS:
            rows=[r for r in data["assoc"] if r["region"]==region and r["truth_flavour"]==flav]
            fig,axs=plt.subplots(2,3,figsize=(12.4,6.7),sharex=True,constrained_layout=True)
            vs,es=[],[]
            for rank,ax in zip(RANKS,axs.flat):
                pts=[]
                for pt in PT:
                    r=next(r for r in rows if int(r["rank"])==rank and float(r["pt_low"])==pt[0])
                    key=key_for(r,("region","truth_flavour","rank","pt_low"))
                    good=r.get("support_status")=="VALID"
                    support("02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_ETA_INTEGRATED.csv",
                        key,r.get("support_status",""),good,"" if good else "association contrast unsupported")
                    if good:
                        v=num(r,"delta_sf_associated_minus_g_pct_points");e=num(r,"delta_error_pct_points")
                        p={"value":v,"error":e,"status":"VALID","table":"02_association_truth_sf/contrast/ASSOCIATION_SF_CONTRAST_ETA_INTEGRATED.csv","key":key}
                        vs.append(v);es.append(e);pts.append(p)
                    else:
                        pts.append(row_point(r,"TABLES/ASSOCIATION_CONTRAST_PT.csv",
                            ("region","truth_flavour","rank","pt_low"),
                            "delta_sf_associated_minus_g_pct_points","delta_error_pct_points"))
                draw(ax,[{"label":f"{ASSOC_LABEL[flav]} − g-associated","color":COLORS["associated"],"marker":"o","points":pts}],
                     0,family="qg_contrast",figure=f"{region}_{flav}_{rank}",unit="percentage points")
                ax.set_title(f"PCBT {wp(rank)}",loc="left");ax.set_xlabel("Probe pT [GeV]")
            axs[0,0].set_ylabel("ΔSF [pp]");axs[1,0].set_ylabel("ΔSF [pp]")
            fig.suptitle(f"{FLAVOUR_LABEL[flav]} · {POPS[region][1]} · associated − g",y=1.03)
            paths.append(save(fig,out,f"02_qg_truth_sf/contrast/{flav}",f"{region}_{flav}_qg_contrast_all_pcbs","qg_contrast"))
    return paths

def make_contrast_eta(rows,out):
    paths=[]
    for region,_pop,_label in V10.REGIONS:
        for flav in FLAVOURS:
            for rank in RANKS:
                fig,axs=plt.subplots(2,2,figsize=(11,7),sharey=True,constrained_layout=True)
                allv,alle=[],[]
                for ei,ax in enumerate(axs.flat):
                    eta=ETA[ei];pts=[]
                    for pt in PT:
                        r=next(r for r in rows if r["region"]==region and r["truth_flavour"]==flav
                            and int(r["rank"])==rank and float(r["pt_low"])==pt[0]
                            and float(r["eta_low"])==eta[0])
                        good=(r.get("support_status")=="VALID" and
                            r.get("quark_associated_support_status")=="VALID" and
                            r.get("gluon_associated_support_status")=="VALID")
                        if good:
                            p=row_point(r,"02_association_truth_sf/pt_eta/ASSOCIATION_SF_CONTRAST_PT_ETA.csv",
                                ("region","truth_flavour","rank","pt_low","eta_low"),
                                "delta_sf_associated_minus_g_pct_points","delta_error_pct_points")
                            pts.append(p);allv.append(p["value"]);alle.append(p["error"])
                        else:
                            p=row_point(r,"02_association_truth_sf/pt_eta/ASSOCIATION_SF_CONTRAST_PT_ETA.csv",
                                ("region","truth_flavour","rank","pt_low","eta_low"),
                                "delta_sf_associated_minus_g_pct_points","delta_error_pct_points")
                            p["status"]=r["support_status"] if r["support_status"]!="VALID" else "LOW_SUPPORT"
                            pts.append(p)
                    draw(ax,[{"label":f"{ASSOC_LABEL[flav]} − g-associated","color":COLORS["associated"],
                        "marker":"o","points":pts}],0,family="qg_contrast_pt_eta",
                        figure=f"{region}_{flav}_{rank}_pt_eta",unit="percentage points")
                    ax.set_title(ETA_LABELS[ei],loc="left");ax.set_xlabel("Probe pT [GeV]")
                if allv:
                    lim=limits(allv,alle,0)
                    for ax in axs.flat: ax.set_ylim(*lim)
                axs[0,0].set_ylabel("ΔSF [pp]");axs[1,0].set_ylabel("ΔSF [pp]")
                fig.suptitle(f"{FLAVOUR_LABEL[flav]} · {POPS[region][1]} · PCBT {wp(rank)}",y=1.03)
                paths.append(save(fig,out,f"02_qg_truth_sf/contrast/pt_eta",
                    f"{region}_{flav}_{rank}_qg_contrast_pt_eta","qg_contrast_pt_eta"))
    return paths

def topology_configs(pair):
    return {"combined_vs_zll":[("combined","PhPy8/Sherpa"),("zll",pair)],
            "e_mu_zll":[("e","PhPy8/Sherpa"),("mu","PhPy8/Sherpa"),("zll",pair)]}
def topo_series(flav,rank,configs,origin,data,idx,eta=None):
    ss=[]
    for region,pair in configs:
        pop=POPS[region][0];pts=[]
        for pt in PT:
            pts.append(get_sf(data,idx,pop,flav,origin,rank,pt,pair) if eta is None
                       else get_eta(idx,pop,flav,origin,rank,pt,eta,pair))
        ss.append({"label":POPS[region][1],"color":COLORS[region],"marker":MARKERS[region],"points":pts})
    return ss
def make_topology(data,idx,out,pairs=("PhPy8/Sherpa","MGPy8/Sherpa")):
    made={}
    for flav in FLAVOURS:
        for pair in pairs:
            pf="primary" if pair=="PhPy8/Sherpa" else "zll_mg_sherpa_calibration_pair"
            for mode,configs in topology_configs(pair).items():
                title=f"{FLAVOUR_LABEL[flav]} · inclusive topology SF · {mode.replace('_',' ')}"
                p=six_pc(title,lambda r,c=configs,f=flav:topo_series(f,r,c,"inclusive",data,idx),
                    out,f"03_topology/inclusive/eta_integrated/overview_3x2/{flav}/{pf}",
                    f"{flav}_{mode}_{pf}_inclusive_sf_all_pcbs","topology_inclusive_overview",
                    shared_y=False)
                made[("overview",flav,mode,pair)]=p
                for rank in RANKS:
                    s=topo_series(flav,rank,configs,"inclusive",data,idx)
                    p=one_pt(f"{FLAVOUR_LABEL[flav]} · PCBT {wp(rank)} · inclusive",s,out,
                        f"03_topology/inclusive/eta_integrated/individual_wp/{flav}/{pf}",
                        f"{flav}_{rank}_{mode}_{pf}_inclusive_topology_pt","topology_inclusive_pt")
                    e=eta_plot(f"{FLAVOUR_LABEL[flav]} · PCBT {wp(rank)} · inclusive",
                        lambda eta,r=rank,c=configs,f=flav:topo_series(f,r,c,"inclusive",data,idx,eta),
                        out,f"03_topology/inclusive/pt_eta/{flav}/{pf}",
                        f"{flav}_{rank}_{mode}_{pf}_inclusive_topology_pt_eta","topology_inclusive_pt_eta")
                    made[("pt",flav,mode,pair,rank)]=p;made[("eta",flav,mode,pair,rank)]=e
    for flav in FLAVOURS:
        for origin in ("inclusive",ASSOC_ORIGIN[flav],"gluon-associated"):
            of=origin.replace("-associated","")
            for pair in pairs:
                pf="primary" if pair=="PhPy8/Sherpa" else "zll_mg_sherpa_calibration_pair"
                for mode,configs in topology_configs(pair).items():
                    for rank in RANKS:
                        title=f"{FLAVOUR_LABEL[flav]} · {label_origin(flav,origin)} · PCBT {wp(rank)}"
                        tag=f"{flav}_{rank}_{of}_{mode}_{pf}"
                        s=topo_series(flav,rank,configs,origin,data,idx)
                        p=one_pt(title,s,out,f"03_topology/fixed_association/eta_integrated/{flav}/{of}/{pf}",
                            tag+"_pt","topology_fixed_association_pt")
                        e=eta_plot(title,lambda eta,r=rank,c=configs,f=flav,o=origin:topo_series(f,r,c,o,data,idx,eta),
                            out,f"03_topology/fixed_association/pt_eta/{flav}/{of}/{pf}",
                            tag+"_pt_eta","topology_fixed_association_pt_eta")
                        made[("fixed_pt",flav,origin,mode,pair,rank)]=p
                        made[("fixed_eta",flav,origin,mode,pair,rank)]=e
    return made

def make_counterfactual(data,out):
    made={};rows=[r for r in data["cf"] if r["reference_mode"]=="all_four"];summary=data["cf_summary"]
    for region in ("e","mu","combined"):
        vals={q:{int(r["rank"]):r for r in summary if r["region"]==region and r["quantity"]==q}
              for q in ("observed","qg_matched")}
        fig,ax=plt.subplots(figsize=(9.2,4.8),constrained_layout=True);x=np.arange(6)
        for off,q,label,col,face in ((-.1,"observed","Observed",COLORS["observed"],COLORS["observed"]),
                                     (.1,"qg_matched","q/g matched",COLORS["matched"],"white")):
            rr=[vals[q][r] for r in RANKS];ys=[num(r,"weighted_mean") for r in rr];es=[num(r,"weighted_error") for r in rr]
            ax.errorbar(x+off,ys,yerr=es,fmt="o",linestyle="none",color=col,markerfacecolor=face,
                markeredgecolor=col,capsize=2.8,markersize=4.7,label=label)
            for r,y,e in zip(rr,ys,es):
                record("counterfactual_integrated",f"{region}_integrated",
                    "04_counterfactual/integrated/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",
                    key_for(r,("region","rank","quantity")),label,y,e,"percent")
        ax.axhline(0,color="#66777F",lw=.9,ls=(0,(3,2)));ax.set_xticks(x,WPS)
        ax.set_xlabel("PCBT interval");ax.set_ylabel("Topology residual [%]")
        ax.set_title(f"{POPS[region][1]} / Zll · q/g composition match",loc="left")
        ax.grid(axis="y",color=GRID,lw=.6);ax.legend(frameon=False)
        p=save(fig,out,"04_counterfactual/integrated",f"{region}_observed_vs_matched_integrated_all_pcbs","counterfactual_integrated")
        made[("integrated",region)]=p
        def builder(rank,region=region):
            selected=[r for r in rows if r["region"]==region and int(r["rank"])==rank]
            series=[]
            for label,vk,ek,col,face in (
                ("Observed","delta_observed_pct","delta_observed_error_pct",COLORS["observed"],COLORS["observed"]),
                ("q/g matched","delta_matched_pct","delta_matched_error_pct",COLORS["matched"],"white")):
                pts=[]
                for pt in PT:
                    r=next(r for r in selected if float(r["pt_low"])==pt[0])
                    pts.append(row_point(r,"04_counterfactual/observed_vs_matched/COUNTERFACTUAL_ETA_INTEGRATED.csv",
                        ("region","rank","pt_low","reference_mode"),vk,ek))
                series.append({"label":label,"color":col,"marker":"o","face":face,"points":pts})
            return series
        title=f"{POPS[region][1]} / Zll · observed and q/g matched"
        p=six_pc(title,builder,out,"04_counterfactual/by_pt",
            f"{region}_observed_vs_matched_by_pt_all_pcbs","counterfactual_by_pt",
            ylabel="Topology residual [%]",ref=0)
        made[("by_pt",region)]=p
        def comp_builder(rank,region=region):
            selected=[r for r in rows if r["region"]==region and int(r["rank"])==rank];pts=[]
            for pt in PT:
                r=next(r for r in selected if float(r["pt_low"])==pt[0])
                pts.append(row_point(r,"04_counterfactual/observed_vs_matched/COUNTERFACTUAL_ETA_INTEGRATED.csv",
                    ("region","rank","pt_low","reference_mode"),"delta_composition_pct_points","delta_composition_error_pct_points"))
            return [{"label":"Observed − matched","color":COLORS["composition"],"marker":"D","points":pts}]
        p=six_pc(title+" · composition contribution",comp_builder,out,"04_counterfactual/composition_contribution",
            f"{region}_composition_contribution_by_pt_all_pcbs","counterfactual_composition",
            ylabel="Composition contribution [pp]",ref=0)
        made[("composition",region)]=p
        for rank in RANKS:
            def eta_builder(eta,rank=rank,region=region):
                selected=[r for r in data["cf_eta"] if r["region"]==region and int(r["rank"])==rank
                    and float(r["eta_low"])==eta[0] and r["reference_mode"]=="all_four"]
                ss=[]
                for label,vk,ek,col,face in (
                    ("Observed","delta_observed_pct","delta_observed_error_pct",COLORS["observed"],COLORS["observed"]),
                    ("q/g matched","delta_matched_pct","delta_matched_error_pct",COLORS["matched"],"white")):
                    pts=[]
                    for pt in PT:
                        r=next(r for r in selected if float(r["pt_low"])==pt[0])
                        pts.append(row_point(r,"04_counterfactual/pt_eta/COUNTERFACTUAL_PT_ETA.csv",
                            ("region","rank","pt_low","eta_low","reference_mode"),vk,ek))
                    ss.append({"label":label,"color":col,"marker":"o","face":face,"points":pts})
                return ss
            p=eta_plot(f"{POPS[region][1]} / Zll · PCBT {wp(rank)}",eta_builder,out,
                "04_counterfactual/pt_eta",f"{region}_{rank}_observed_vs_matched_pt_eta",
                "counterfactual_pt_eta",ylabel="Topology residual [%]",ref=0)
            made[("eta",region,rank)]=p
    return made

def evaluate_mirrored_cf_cell(x,cov,order,states,missing,context):
    status=V8.source_status(states,missing)
    if missing:
        return status,np.full(3,math.nan),np.full(3,math.nan),math.nan,{}
    cov=(cov+cov.T)/2
    eig_min=float(np.linalg.eigvalsh(cov).min())
    scale=max(float(np.max(np.diag(cov))),1.)
    if eig_min < -1e-8*scale:
        raise ValueError(f"non-PSD mirrored counterfactual covariance {context}: {eig_min}")
    fn=lambda trial:V8.counterfactual_function(trial,order,"all_four")[0]
    values,details=V8.counterfactual_function(x,order,"all_four")
    jac=V8.jacobian(fn,x)
    prop=jac@cov@jac.T
    prop=(prop+prop.T)/2
    errors=np.sqrt(np.maximum(np.diag(prop),0.))
    if not V10.close(values[0],values[1]+values[2],rtol=0.,atol=3e-8):
        raise ValueError(f"mirrored counterfactual decomposition fails {context}")
    for sample,fraction in details["references"].items():
        if not V10.close(float(np.sum(fraction)),1.,rtol=0.,atol=1e-12):
            raise ValueError(f"mirrored all-four reference does not close {context}/{sample}")
    return status,values,errors,float(prop[0,1]),details

def make_mirrored_counterfactual(data,out,results):
    """Rebuild the all-four counterfactual with Zll MGPy8 from saved primitive moments."""
    prim=data["primitive_index"];cross=data["moments"];origins=tuple(V9.ORIGINS)
    rows=[]
    regions=("e","mu","combined")
    for region in regions:
        pop=POPS[region][0]
        # The zll-MGPy8 slot is labelled pp8 only inside V8's generic key lookup;
        # its x and covariance blocks below are explicitly filled from MGPy8 primitives.
        order=((region,"pp8",pop),(region,"sherpa",pop),
               ("zll","pp8","zll_leading"),("zll","sherpa","zll_leading"))
        actual_gens=("pp8","sherpa","madgraph","sherpa")
        for rank in RANKS:
            for pt in PT:
                x=np.zeros(24);cov=np.zeros((24,24));states=[];missing=False
                for si,((_top,_alias,sample_pop),gen) in enumerate(zip(order,actual_gens)):
                    cov[si*6:(si+1)*6,si*6:(si+1)*6]=V9.get_covariance(sample_pop,gen,"light",rank,pt,cross,origins)
                    for oi,origin in enumerate(origins):
                        src=prim[(sample_pop,"light",origin,rank,pt[0],pt[1],gen)]
                        x[(si*3+oi)*2:(si*3+oi)*2+2]=(num(src,"den_sumw"),num(src,"num_sumw"))
                        states.append(src.get("support_status",""));missing|=num(src,"den_sumw")<=0
                context=f"{region}/{rank}/{pt}/eta-integrated"
                status,values,errors,cov_obs_match,details=evaluate_mirrored_cf_cell(x,cov,order,states,missing,context)
                if not missing:
                    inclusives=[]
                    for sample_pop,gen in ((pop,"pp8"),(pop,"sherpa"),("zll_leading","madgraph"),("zll_leading","sherpa")):
                        inclusives.append(V9.efficiency_primitive(prim[(sample_pop,"light","inclusive",rank,pt[0],pt[1],gen)]))
                    eff=[item[0] for item in inclusives];err=[item[1] for item in inclusives]
                    q=(eff[0]/eff[1])/(eff[2]/eff[3])
                    qerr=abs(q)*math.sqrt(sum((e/v)**2 for e,v in zip(err,eff)))
                    if not V10.close(values[0],100*(q-1),rtol=3e-8,atol=3e-8):
                        raise ValueError(f"mirrored observed residual does not reproduce primitive inclusive SFs {context}")
                    if not V10.close(errors[0],100*qerr,rtol=3e-5,atol=3e-7):
                        raise ValueError(f"mirrored observed uncertainty does not reproduce primitive SF errors {context}: {errors[0]} vs {100*qerr}")
                    for sample,epsilon in details["observed_efficiencies"].items():
                        sample_pop=next(t[2] for t in order if t[0]==sample[0] and t[1]==sample[1])
                        gen="madgraph" if sample[0]=="zll" and sample[1]=="pp8" else sample[1]
                        inclusive=V9.efficiency_primitive(prim[(sample_pop,"light","inclusive",rank,pt[0],pt[1],gen)])[0]
                        if not V10.close(epsilon,inclusive,rtol=3e-8,atol=3e-10):
                            raise ValueError(f"mirrored own-composition efficiency closure fails {context}/{sample}")
                rows.append({"region":region,"region_label":POPS[region][1],"probe_population":pop,
                    "truth_flavour":"light","rank":rank,"working_point":wp(rank),
                    "pt_low":pt[0],"pt_high":pt[1],"reference_mode":"all_four",
                    "ttbar_generator_pair":"PhPy8/Sherpa","zll_generator_pair":"MGPy8/Sherpa",
                    "delta_observed_pct":values[0],"delta_observed_error_pct":errors[0],
                    "delta_matched_pct":values[1],"delta_matched_error_pct":errors[1],
                    "delta_composition_pct_points":values[2],"delta_composition_error_pct_points":errors[2],
                    "cov_observed_matched_pct2":cov_obs_match,"support_status":status,
                    "source_status":";".join(states),
                    "uncertainty_method":"finite-difference delta method; within-sample eta-integrated event-cluster origin covariance; four topology/generator samples treated independently",
                    "source_table":"12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv"})
                support("04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT.csv",
                    f"{region}|light|{rank}|{pt[0]}-{pt[1]}|PhPy8/Sherpa vs MGPy8/Sherpa",status,
                    status=="VALID","" if status=="VALID" else "one or more category primitive sources unsupported",
                    source_status=";".join(states),source_cell=context)
    # Resolve the eta cells directly from saved canonical yields and origin cross moments.
    pp_idx,mg_idx=V9.canonical_indexes(results);origin_cross=V9.cross_index(results);eta_rows=[]
    for region in regions:
        pop=POPS[region][0]
        order=((region,"pp8",pop),(region,"sherpa",pop),
               ("zll","pp8","zll_leading"),("zll","sherpa","zll_leading"))
        actual_gens=("pp8","sherpa","madgraph","sherpa")
        for rank in RANKS:
            for pt in PT:
                for eta in ETA:
                    x=np.zeros(24);cov=np.zeros((24,24));states=[];missing=False
                    for si,((_top,_alias,sample_pop),gen) in enumerate(zip(order,actual_gens)):
                        cov[si*6:(si+1)*6,si*6:(si+1)*6]=V9.cell_category_covariance(
                            sample_pop,gen,"light",rank,pt,eta,origin_cross,origins)
                        source_index=mg_idx if gen=="madgraph" else pp_idx
                        prefix="reference_" if gen=="sherpa" else ""
                        for oi,origin in enumerate(origins):
                            key=(sample_pop,"light",origin,rank,pt[0],pt[1],eta[0],eta[1])
                            src=source_index[key];raw=V9.raw_primitive(src,prefix)
                            state=src.get("reference_support_status","") if gen=="sherpa" else src.get("alternative_support_status","")
                            raw["status"]=state
                            x[(si*3+oi)*2:(si*3+oi)*2+2]=(raw["den_sumw"],raw["num_sumw"])
                            states.append(state);missing|=raw["den_sumw"]<=0
                    context=f"{region}/{rank}/{pt}/{eta}"
                    status,values,errors,cov_obs_match,details=evaluate_mirrored_cf_cell(x,cov,order,states,missing,context)
                    if not missing:
                        inclusive=[]
                        for sample_pop,gen in ((pop,"pp8"),(pop,"sherpa"),("zll_leading","madgraph"),("zll_leading","sherpa")):
                            index=mg_idx if gen=="madgraph" else pp_idx
                            _source,eff,error=V9.canonical_efficiency(index,sample_pop,"light","inclusive",rank,pt,eta,gen)
                            inclusive.append((eff,error))
                        eff=[v for v,_ in inclusive];err=[e for _,e in inclusive]
                        q=(eff[0]/eff[1])/(eff[2]/eff[3])
                        qerr=abs(q)*math.sqrt(sum((e/v)**2 for e,v in zip(err,eff)))
                        if not V10.close(values[0],100*(q-1),rtol=3e-8,atol=3e-8):
                            raise ValueError(f"mirrored eta-cell observed residual closure fails {context}")
                        if not V10.close(errors[0],100*qerr,rtol=3e-5,atol=3e-7):
                            raise ValueError(f"mirrored eta-cell observed uncertainty closure fails {context}")
                    eta_rows.append({"region":region,"region_label":POPS[region][1],"probe_population":pop,
                        "truth_flavour":"light","rank":rank,"working_point":wp(rank),
                        "pt_low":pt[0],"pt_high":pt[1],"eta_low":eta[0],"eta_high":eta[1],
                        "reference_mode":"all_four","ttbar_generator_pair":"PhPy8/Sherpa",
                        "zll_generator_pair":"MGPy8/Sherpa","delta_observed_pct":values[0],
                        "delta_observed_error_pct":errors[0],"delta_matched_pct":values[1],
                        "delta_matched_error_pct":errors[1],"delta_composition_pct_points":values[2],
                        "delta_composition_error_pct_points":errors[2],"cov_observed_matched_pct2":cov_obs_match,
                        "support_status":status,"source_status":";".join(states),
                        "uncertainty_method":"finite-difference delta method; within-sample pT×eta event-cluster origin covariance; four samples independent",
                        "source_table":"12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"})
                    support("04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT_ETA.csv",
                        f"{region}|light|{rank}|{pt[0]}-{pt[1]}|eta{eta[0]}-{eta[1]}|MGPy8/Sherpa",status,
                        status=="VALID","" if status=="VALID" else "one or more category primitive sources unsupported",
                        source_status=";".join(states),source_cell=context)
    split_mirrored_support(rows,eta_rows,data,out)
    summary=independent_cf_summary(rows)
    for r in summary:
        r["ttbar_generator_pair"]="PhPy8/Sherpa";r["zll_generator_pair"]="MGPy8/Sherpa"
    for path,table in (("04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT.csv",rows),
                       ("04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT_ETA.csv",eta_rows),
                       ("04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",summary),
                       ("TABLES/COUNTERFACTUAL_MIRRORED_CALIBRATION_PAIR_PT.csv",rows),
                       ("TABLES/COUNTERFACTUAL_MIRRORED_CALIBRATION_PAIR_PT_ETA.csv",eta_rows),
                       ("TABLES/COUNTERFACTUAL_MIRRORED_CALIBRATION_PAIR_INTEGRATED_SUMMARY.csv",summary)):
        write_csv(out/path,table)
    make_mirrored_counterfactual_plots(rows,eta_rows,summary,out)
    return rows,eta_rows,summary

def split_mirrored_support(rows,eta_rows,data,out):
    idx=indexes(data,read_csv(out/"12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"))
    for group,eta_resolved in ((rows,False),(eta_rows,True)):
        for r in group:
            rank=int(r["rank"]);pt=(float(r["pt_low"]),float(r["pt_high"]))
            eta=next(e for e in ETA if e[0]==float(r["eta_low"])) if eta_resolved else None
            getter=(lambda pop,pair:get_eta(idx,pop,"light","inclusive",rank,pt,eta,pair)) if eta_resolved else (
                lambda pop,pair:get_sf(data,idx,pop,"light","inclusive",rank,pt,pair))
            tt=getter(POPS[r["region"]][0],"PhPy8/Sherpa");z=getter("zll_leading","MGPy8/Sherpa")
            observed=V8.source_status([tt["status"],z["status"]])
            matched=r["support_status"]
            r.update(observed_support_status=observed,matched_support_status=matched,
                composition_contribution_support_status=V8.source_status([observed,matched]))
            if z["value"]!=0 and all(math.isfinite(p[k]) for p in (tt,z) for k in ("value","error")):
                q=tt["value"]/z["value"]
                error=100*math.sqrt((tt["error"]/z["value"])**2+(tt["value"]*z["error"]/z["value"]**2)**2)
                if math.isfinite(num(r,"delta_observed_pct")) and not V10.close(num(r,"delta_observed_pct"),100*(q-1)):
                    raise ValueError(f"mirrored ordinary observed closure {r}")
                r["delta_observed_pct"]=100*(q-1);r["delta_observed_error_pct"]=error

def make_mirrored_counterfactual_plots(rows,eta_rows,summary,out):
    pair_label="Calibration-generator comparison · ttbar PhPy8/Sherpa · Zll MGPy8/Sherpa"
    table="04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT.csv"
    made=[]
    for region in ("e","mu","combined"):
        selected=[r for r in summary if r["region"]==region]
        fig,ax=plt.subplots(figsize=(9.2,4.8),constrained_layout=True);x=np.arange(6)
        for off,quantity,label,color,face in ((-.1,"observed","Observed",COLORS["observed"],COLORS["observed"]),
                                             (.1,"qg_matched","q/g matched",COLORS["matched"],"white")):
            rr=[next(r for r in selected if r["quantity"]==quantity and int(r["rank"])==rank) for rank in RANKS]
            yy=[num(r,"weighted_mean") for r in rr];ee=[num(r,"weighted_error") for r in rr]
            ax.errorbar(x+off,yy,yerr=ee,fmt="o",linestyle="none",color=color,markerfacecolor=face,
                markeredgecolor=color,capsize=2.8,markersize=4.7,label=label)
            for r,y,e in zip(rr,yy,ee):
                record("counterfactual_mirrored_integrated",f"{region}_integrated",
                    "04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",
                    key_for(r,("region","rank","quantity")),label,y,e,"percent")
        ax.axhline(0,color="#66777F",lw=.9,ls=(0,(3,2)));ax.set_xticks(x,WPS)
        ax.set_xlabel("PCBT interval");ax.set_ylabel("Topology residual [%]")
        ax.set_title(f"{pair_label} · {region}/Zll",loc="left",fontsize=9.5)
        ax.grid(axis="y",color=GRID,lw=.6);ax.legend(frameon=False)
        made.append(save(fig,out,"04_counterfactual/mirrored_calibration_pair/integrated",
            f"{region}_observed_vs_matched_integrated_all_pcbs","counterfactual_mirrored_integrated"))
        title=f"{pair_label} · {region}/Zll · observed and matched"
        def both_builder(rank,region=region):
            selected=[r for r in rows if r["region"]==region and int(r["rank"])==rank]
            series=[]
            for label,vk,ek,color,face in (
                ("Observed","delta_observed_pct","delta_observed_error_pct",COLORS["observed"],COLORS["observed"]),
                ("q/g matched","delta_matched_pct","delta_matched_error_pct",COLORS["matched"],"white")):
                pts=[]
                for pt in PT:
                    row=next(r for r in selected if float(r["pt_low"])==pt[0])
                    pts.append(row_point(row,table,("region","rank","pt_low","reference_mode"),vk,ek))
                series.append({"label":label,"color":color,"marker":"o","face":face,"points":pts})
            return series
        stem=f"{region}_observed_vs_matched_by_pt_all_pcbs"
        made.append(six_pc(title,both_builder,out,"04_counterfactual/mirrored_calibration_pair/by_pt",stem,
            "counterfactual_mirrored_by_pt",ylabel="Topology residual [%]",ref=0))
        def comp_builder(rank,region=region):
            selected=[r for r in rows if r["region"]==region and int(r["rank"])==rank];pts=[]
            for pt in PT:
                row=next(r for r in selected if float(r["pt_low"])==pt[0])
                pts.append(row_point(row,table,("region","rank","pt_low","reference_mode"),
                    "delta_composition_pct_points","delta_composition_error_pct_points"))
            return [{"label":"Observed − matched","color":COLORS["composition"],"marker":"D","points":pts}]
        made.append(six_pc(title+" · composition contribution",comp_builder,out,
            "04_counterfactual/mirrored_calibration_pair/composition_contribution",
            f"{region}_composition_contribution_by_pt_all_pcbs","counterfactual_mirrored_composition",
            ylabel="Composition contribution [pp]",ref=0))
        for rank in RANKS:
            def eta_builder(eta,region=region,rank=rank):
                selected=[r for r in eta_rows if r["region"]==region and int(r["rank"])==rank and float(r["eta_low"])==eta[0]]
                series=[]
                for label,vk,ek,color,face in (
                    ("Observed","delta_observed_pct","delta_observed_error_pct",COLORS["observed"],COLORS["observed"]),
                    ("q/g matched","delta_matched_pct","delta_matched_error_pct",COLORS["matched"],"white")):
                    pts=[]
                    for pt in PT:
                        row=next(r for r in selected if float(r["pt_low"])==pt[0])
                        pts.append(row_point(row,"04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT_ETA.csv",
                            ("region","rank","pt_low","eta_low","reference_mode"),vk,ek))
                    series.append({"label":label,"color":color,"marker":"o","face":face,"points":pts})
                return series
            made.append(eta_plot(f"{pair_label} · {region}/Zll · PCBT {wp(rank)}",eta_builder,out,
                "04_counterfactual/mirrored_calibration_pair/pt_eta",
                f"{region}_{rank}_observed_vs_matched_pt_eta","counterfactual_mirrored_pt_eta",
                ylabel="Topology residual [%]",ref=0))
    return made

def make_raw(data,idx,out):
    made={}
    for pair in ("PhPy8/Sherpa","MGPy8/Sherpa"):
        folder="same_generator" if pair=="PhPy8/Sherpa" else "calibration_pair"
        for flav in FLAVOURS:
            for rank in RANKS:
                configs=[("combined","PhPy8/Sherpa"),("zll",pair)]
                p=eta_plot(f"{FLAVOUR_LABEL[flav]} · PCBT {wp(rank)} · {folder.replace('_',' ')}",
                    lambda eta,r=rank,c=configs,f=flav:topo_series(f,r,c,"inclusive",data,idx,eta),
                    out,f"05_raw_truth_sf/{folder}",f"{flav}_{rank}_{folder}_raw_sf_pt_eta","raw_truth_sf")
                made[(pair,flav,rank)]=p
    return made

def norm_ratio(x):
    return {"PhPy8/Sh":"PhPy8/Sherpa","MGPy8/Sh":"MGPy8/Sherpa","MGPy8/PhPy8":"MGPy8/PhPy8"}.get(x,x)
def eta_gen_ratio(idx,flav,origin,rank,pt,eta,ratio):
    pop="zll_leading"
    a=idx["eta"].get((pop,flav,origin,rank,pt[0],eta[0],"PP8/Sherpa"))
    b=idx["eta"].get((pop,flav,origin,rank,pt[0],eta[0],"MadGraph/Sherpa"))
    if a is None or b is None: raise KeyError(f"missing Zll generator row {flav}/{origin}/{rank}/{pt}/{eta}")
    if ratio=="PhPy8/Sherpa":
        return row_point(a,"12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
            ("period","probe_population","truth_flavour","origin","rank","pt_low","eta_low","generator_pair"),
            "transfer_sf","transfer_sf_error")
    if ratio=="MGPy8/Sherpa":
        return row_point(b,"12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
            ("period","probe_population","truth_flavour","origin","rank","pt_low","eta_low","generator_pair"),
            "transfer_sf","transfer_sf_error")
    ea,eae=num(b,"efficiency"),num(b,"efficiency_error");ep,epe=num(a,"efficiency"),num(a,"efficiency_error")
    status=V8.source_status([b["alternative_support_status"],a["alternative_support_status"]])
    val=ea/ep if ep>0 else math.nan
    err=math.sqrt((eae/ep)**2+(ea*epe/ep**2)**2) if ep>0 else math.nan
    return {"value":val,"error":err,"status":status,"table":"12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
        "key":key_for(b,("period","probe_population","truth_flavour","origin","rank","pt_low","eta_low"))+"|direct MGPy8/PhPy8"}
def make_generators(data,idx,out):
    made={};genrows=data["generators"];ratios=("PhPy8/Sherpa","MGPy8/Sherpa","MGPy8/PhPy8")
    origins=("inclusive","quark-associated","gluon-associated","other-or-unclassified")
    for flav in FLAVOURS:
        for origin in origins:
            selected=[r for r in genrows if r["truth_flavour"]==flav and r["origin"]==origin]
            def builder(rank,selected=selected):
                ss=[]
                for ratio in ratios:
                    pts=[]
                    for pt in PT:
                        r=next(r for r in selected if int(r["rank"])==rank and float(r["pt_low"])==pt[0]
                               and norm_ratio(r["generator_ratio"])==ratio)
                        pts.append(row_point(r,"06_zll_generators/ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv",
                            ("truth_flavour","origin","rank","pt_low","generator_ratio"),"value","error"))
                    ss.append({"label":ratio,"color":COLORS[ratio],"marker":MARKERS[ratio],"points":pts})
                return ss
            p=six_pc(f"Zll {FLAVOUR_LABEL[flav]} · {label_origin(flav,origin)} generator ratios",builder,out,
                f"06_zll_generators/{flav}",f"{flav}_{origin.replace('-','_')}_generator_ratios_all_pcbs",
                "zll_generator_overview",ylabel="Generator SF ratio",ref=1)
            made[("overview",flav,origin)]=p
            for rank in RANKS:
                p=one_pt(f"Zll {FLAVOUR_LABEL[flav]} · PCBT {wp(rank)} · {label_origin(flav,origin)}",
                    builder(rank),out,f"06_zll_generators/{flav}/eta_integrated",
                    f"{flav}_{rank}_{origin.replace('-','_')}_generator_ratios_pt",
                    "zll_generator_pt",ylabel="Generator SF ratio",ref=1)
                made[("pt",flav,origin,rank)]=p
                def eb(eta,rank=rank,flav=flav,origin=origin):
                    ss=[]
                    for ratio in ratios:
                        pts=[eta_gen_ratio(idx,flav,origin,rank,pt,eta,ratio) for pt in PT]
                        ss.append({"label":ratio,"color":COLORS[ratio],"marker":MARKERS[ratio],"points":pts})
                    return ss
                p=eta_plot(f"Zll {FLAVOUR_LABEL[flav]} · PCBT {wp(rank)} · {label_origin(flav,origin)}",
                    eb,out,f"06_zll_generators/{flav}/pt_eta",
                    f"{flav}_{rank}_{origin.replace('-','_')}_generator_ratios_pt_eta",
                    "zll_generator_pt_eta",ylabel="Generator SF ratio",ref=1)
                made[("eta",flav,origin,rank)]=p
    return made

def make_mirrored_topology_tables(out):
    primitive_rows=read_csv(out/"12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv")
    prim=V10.primitive_index(primitive_rows)
    primary_rows=read_csv(out/"03_topology_fixed_association/TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv")
    primary_ix={(r["region"],r["truth_flavour"],r["association"],int(r["rank"]),float(r["pt_low"])):r
                for r in primary_rows}
    rows=[]
    primary_checks=0
    origins=("inclusive","quark-associated","gluon-associated","other-or-unclassified")
    for region in ("e","mu","combined"):
        pop=POPS[region][0]
        for flav in FLAVOURS:
            for origin in origins:
                for rank in RANKS:
                    for pt in PT:
                        pp=prim[(pop,flav,origin,rank,pt[0],pt[1],"pp8")]
                        sh_tt=prim[(pop,flav,origin,rank,pt[0],pt[1],"sherpa")]
                        mg=prim[("zll_leading",flav,origin,rank,pt[0],pt[1],"madgraph")]
                        sh_z=prim[("zll_leading",flav,origin,rank,pt[0],pt[1],"sherpa")]
                        status=V8.source_status([pp.get("support_status",""),sh_tt.get("support_status",""),
                                                 mg.get("support_status",""),sh_z.get("support_status","")])
                        def ratio(a,b):
                            ea,eae=V9.efficiency_primitive(a);eb,ebe=V9.efficiency_primitive(b)
                            sf=ea/eb if eb>0 else math.nan
                            err=math.sqrt((eae/eb)**2+(ea*ebe/eb**2)**2) if eb>0 else math.nan
                            return sf,err
                        sf_tt,err_tt=ratio(pp,sh_tt)
                        sf_z,err_z=ratio(mg,sh_z)
                        residual=100*(sf_tt/sf_z-1) if sf_z>0 else math.nan
                        error=100*math.sqrt((err_tt/sf_z)**2+(sf_tt*err_z/sf_z**2)**2) if sf_z>0 else math.nan
                        rows.append({"region":region,"probe_population":pop,"truth_flavour":flav,"association":origin,
                            "rank":rank,"working_point":wp(rank),"pt_low":pt[0],"pt_high":pt[1],
                            "ttbar_generator_pair":"PhPy8/Sherpa","zll_generator_pair":"MGPy8/Sherpa",
                            "sf_ttbar":sf_tt,"sf_ttbar_error":err_tt,"sf_zll":sf_z,"sf_zll_error":err_z,
                            "residual_pct":residual,"residual_error_pct":error,"support_status":status,
                            "uncertainty_method":"independent ttbar and Zll source samples; primitive event-cluster SF errors",
                            "source_table":"12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv",
                            "source_key":f"{pop}|{flav}|{origin}|{rank}|{pt[0]}-{pt[1]}|pp8/sherpa vs zll madgraph/sherpa"})
                        # Validate the same calculation against the established controlled pairing.
                        if status=="VALID":
                            sf_z_pp,err_z_pp=ratio(prim[("zll_leading",flav,origin,rank,pt[0],pt[1],"pp8")],sh_z)
                            qpp=100*(sf_tt/sf_z_pp-1)
                            qe=100*math.sqrt((err_tt/sf_z_pp)**2+(sf_tt*err_z_pp/sf_z_pp**2)**2)
                            ref=primary_ix[(region,flav,origin,rank,pt[0])]
                            if not V10.close(qpp,num(ref,"topology_residual_pct"),rtol=1e-6,atol=1e-7) or not V10.close(qe,num(ref,"topology_residual_error_pct"),rtol=1e-6,atol=1e-7):
                                raise ValueError(f"primary topology closure failed for mirrored-table validator: {region}/{flav}/{origin}/{rank}/{pt}")
                            primary_checks+=1
    tests=[]
    from scipy.stats import chi2
    for region in ("e","mu","combined"):
        for flav in FLAVOURS:
            for origin in origins:
                for rank in RANKS:
                    selected=[r for r in rows if r["region"]==region and r["truth_flavour"]==flav and
                              r["association"]==origin and int(r["rank"])==rank and
                              r["support_status"]=="VALID" and math.isfinite(num(r,"residual_pct")) and
                              math.isfinite(num(r,"residual_error_pct")) and num(r,"residual_error_pct")>0]
                    stat=sum((num(r,"residual_pct")/num(r,"residual_error_pct"))**2 for r in selected)
                    n=len(selected);sw=sum(1/num(r,"residual_error_pct")**2 for r in selected)
                    mean=(sum(num(r,"residual_pct")/num(r,"residual_error_pct")**2 for r in selected)/sw) if sw else math.nan
                    uncertainty=math.sqrt(1/sw) if sw else math.nan
                    tests.append({"region":region,"truth_flavour":flav,"association":origin,"rank":rank,
                        "working_point":wp(rank),"weighted_residual_pct":mean,"weighted_uncertainty_pct":uncertainty,
                        "chi2_zero_vector":stat if n else math.nan,"ndf":n,
                        "p_value":float(chi2.sf(stat,n)) if n else math.nan,"n_supported_pt_bins":n,
                        "covariance_assumption":"diagonal four-pT vector; cross-pT covariance unavailable",
                        "scan_note":"unadjusted local mirrored calibration-generator comparison"})
    write_csv(out/"TABLES/TOPOLOGY_MIRRORED_CALIBRATION_PAIR_PT.csv",rows)
    write_csv(out/"TABLES/TOPOLOGY_MIRRORED_CALIBRATION_PAIR_TESTS.csv",tests)
    return rows,tests,primary_checks


def write_extended_report(out):
    comp=read_csv(out/"01_probe_composition/PROBE_COMPOSITION.csv")
    assoc=read_csv(out/"TABLES/ASSOCIATION_SCAN.csv")
    topo=read_csv(out/"TABLES/TOPOLOGY_GLOBAL_TESTS.csv")
    cf=read_csv(out/"TABLES/COUNTERFACTUAL_INTEGRATED.csv")
    mirror_cf=read_csv(out/"TABLES/COUNTERFACTUAL_MIRRORED_CALIBRATION_PAIR_INTEGRATED_SUMMARY.csv")
    gen=read_csv(out/"TABLES/ZLL_GENERATOR_RATIOS.csv")
    mirror=read_csv(out/"TABLES/TOPOLOGY_MIRRORED_CALIBRATION_PAIR_TESTS.csv")
    validation=read_csv(out/"VALIDATION.csv")
    fline=["| Probe | Generator | Light | Charm | Bottom | Other |","|---|---|---:|---:|---:|---:|"]
    for region,(pop,label) in POPS.items():
        gens=("pp8","sherpa","madgraph") if region=="zll" else ("pp8","sherpa")
        for g in gens:
            rows=[r for r in comp if r["category_family"]=="truth_flavour" and r["probe_population"]==pop and
                  r["generator"]==g and r["pt_bin"]=="all_common"]
            if not rows: continue
            d={r["truth_flavour"]:num(r,"fraction",0.) for r in rows}
            fline.append(f"| {label} | {GEN_LABEL[g]} | {100*d.get('light',0):.1f}% | {100*d.get('charm',0):.1f}% | {100*d.get('bottom',0):.1f}% | {100*d.get('other',0):.2f}% |")
    qline=["| Probe | Generator | q-associated | g-associated | other |","|---|---|---:|---:|---:|"]
    for region,(pop,label) in POPS.items():
        gens=("pp8","sherpa","madgraph") if region=="zll" else ("pp8","sherpa")
        for g in gens:
            rows=[r for r in comp if r["category_family"]=="qg_all_probes" and r["probe_population"]==pop and
                  r["generator"]==g and r["pt_bin"]=="all_common"]
            if not rows: continue
            d={r["association_category"]:num(r,"fraction",0.) for r in rows}
            qline.append(f"| {label} | {GEN_LABEL[g]} | {100*d.get('quark-associated',0):.1f}% | {100*d.get('gluon-associated',0):.1f}% | {100*d.get('other/unclassified',0):.2f}% |")
    lightline=["| Region | pT [GeV] | uds-associated | g-associated | other |","|---|---|---:|---:|---:|"]
    for region,(pop,label) in POPS.items():
        for low,high in PT:
            rows=[r for r in comp if r["category_family"]=="qg_by_truthflavour" and r["truth_flavour"]=="light" and
                  r["probe_population"]==pop and r["generator"]=="pp8" and float(r["pt_low"])==low and r["pt_bin"]!="all_common"]
            d={r["association_category"]:num(r,"fraction",0.) for r in rows}
            if d: lightline.append(f"| {label} | {int(low)}–{int(high)} | {100*d.get('uds-associated',0):.1f}% | {100*d.get('gluon-associated',0):.1f}% | {100*d.get('other/unclassified',0):.1f}% |")
    topline=["| Comparison | Association | PCBT | residual [%] | uncertainty [%] | p (supported-pT vector) | bins |","|---|---|---|---:|---:|---:|---:|"]
    for r in topo:
        if r["truth_flavour"]=="light" and r["association"] in ("inclusive","quark-associated","gluon-associated"):
            topline.append(f"| {r['region']}/Zll | {label_origin('light',r['association'])} | {r['working_point']} | {fmt_num(num(r,'weighted_residual_pct'),'+.2f')} | {fmt_num(num(r,'weighted_uncertainty_pct'),'.2f')} | {fmt_num(num(r,'p_value'),'.3g')} | {r['n_supported_pt_bins']} |")
    assoclines=["| Region | PCBT | uds − g [pp] | uncertainty [pp] | p (supported-pT vector) | supported pT bins |","|---|---|---:|---:|---:|---:|"]
    for r in assoc:
        if r["truth_flavour"]=="light":
            assoclines.append(f"| {r['region']} | {r['working_point']} | {fmt_num(num(r,'weighted_contrast_pp'),'+.2f')} | {fmt_num(num(r,'weighted_uncertainty_pp'),'.2f')} | {fmt_num(num(r,'p_value'),'.3g')} | {r['n_supported_pt_bins']} |")
    cflines=["| Comparison | PCBT | observed [%] | q/g matched [%] | p observed | p matched |","|---|---|---:|---:|---:|---:|"]
    cidx={(r["region"],int(r["rank"]),r["quantity"]):r for r in cf}
    for region in ("e","mu","combined"):
        for rank in RANKS:
            a=cidx.get((region,rank,"observed"));b=cidx.get((region,rank,"qg_matched"))
            if a and b:
                cflines.append(f"| {region}/Zll | {wp(rank)} | {fmt_num(num(a,'weighted_mean'),'+.2f')} ± {fmt_num(num(a,'weighted_error'),'.2f')} | {fmt_num(num(b,'weighted_mean'),'+.2f')} ± {fmt_num(num(b,'weighted_error'),'.2f')} | {fmt_num(num(a,'p_value'),'.3g')} | {fmt_num(num(b,'p_value'),'.3g')} |")
    genlines=["| PCBT | pT [GeV] | PhPy8/Sherpa | MGPy8/Sherpa | MGPy8/PhPy8 |","|---|---|---:|---:|---:|"]
    for rank in RANKS:
        for low,high in PT:
            d={}
            for r in gen:
                if r["truth_flavour"]=="light" and r["origin"]=="inclusive" and int(r["rank"])==rank and float(r["pt_low"])==low:
                    d[{"PhPy8/Sh":"PhPy8/Sherpa","MGPy8/Sh":"MGPy8/Sherpa"}.get(r["generator_ratio"],r["generator_ratio"])]=num(r,"value")
            if len(d)==3:
                genlines.append(f"| {wp(rank)} | {int(low)}–{int(high)} | {fmt_num(d['PhPy8/Sherpa'],'.3f')} | {fmt_num(d['MGPy8/Sherpa'],'.3f')} | {fmt_num(d['MGPy8/PhPy8'],'.3f')} |")
    mlines=["| Comparison | Association | PCBT | mirrored residual [%] | uncertainty [%] | p (supported-pT vector) | bins |","|---|---|---|---:|---:|---:|---:|"]
    for r in mirror:
        if r["truth_flavour"]=="light" and r["association"] in ("inclusive","quark-associated","gluon-associated"):
            mlines.append(f"| {r['region']}/Zll(MGPy8/Sh) | {label_origin('light',r['association'])} | {r['working_point']} | {fmt_num(num(r,'weighted_residual_pct'),'+.2f')} | {fmt_num(num(r,'weighted_uncertainty_pct'),'.2f')} | {fmt_num(num(r,'p_value'),'.3g')} | {r['n_supported_pt_bins']} |")
    mcflines=["| Comparison | PCBT | quantity | weighted residual [%] | uncertainty [%] | p (supported-pT vector) | bins |","|---|---|---|---:|---:|---:|---:|"]
    for r in mirror_cf:
        if r["quantity"] in ("observed","qg_matched"):
            mcflines.append(f"| {r['region']}/Zll(MGPy8/Sh) | {r['working_point']} | {r['quantity']} | {fmt_num(num(r,'weighted_mean'),'+.2f')} | {fmt_num(num(r,'weighted_error'),'.2f')} | {fmt_num(num(r,'p_value'),'.3g')} | {r['n_supported_pt_bins']} |")
    validation_lines="\n".join(f"- **{r['result']}** {r['check']}: {r['details']}" for r in validation)
    extra=f"""

## Detailed composition by generator

The first table gives truth-flavour composition. The second gives broad all-probe q/g-associated composition. Truth-light conditioned composition follows; the full charm and bottom conditioned tables remain in PROBE_COMPOSITION.csv and their matching figures.

{chr(10).join(fline)}

{chr(10).join(qline)}

Truth-light composition versus pT for the primary PhPy8 samples:

{chr(10).join(lightline)}

## Full association-SF scan

ASSOCIATION_SCAN.csv gives weighted associated-minus-g contrasts, uncertainties, supported pT counts, and local supported-pT vector p-values for every region, truth flavour, and PCBT. ASSOCIATION_CONTRAST_PT.csv contains the individual pT values. The eta-resolved atlas uses the corrected requirement that both q and g SF sources are supported.

The all-PCBT truth-light scan (unadjusted local p-values):

{chr(10).join(assoclines)}

The detailed row table is in TABLES/ASSOCIATION_SCAN.csv. Notable: the Zll 90–85 associated-minus-g contrast is -1.71 ± 0.58 pp (local p=0.027), but the full 16-cell diagonal pT×|eta| test is p=0.267. The mu-W 70–65 eta-integrated contrast is +85.58 ± 20.83 pp (local p=5.3e-5), yet its eta map has 0/16 jointly supported cells and is driven by sparse g-associated support. It is not evidence for a universal association response.

## Inclusive and fixed-association topology scan

The table reports weighted truth-light residuals with saved diagonal supported-pT tests (up to four bins). The larger fixed-uds residuals at PCBT 90–85 are locally marginal; the scan across WPs/regions/categories is not multiplicity-adjusted. Fixed-g residuals are generally less coherent. The summary results do not require an intrinsic topology-dependent SF mechanism.

{chr(10).join(topline)}

## Composition counterfactual for every PCBT

The observed-minus-matched composition contribution and pT details are in COUNTERFACTUAL_PT.csv. Integrated summaries use the validated all-four symmetric common composition.

{chr(10).join(cflines)}

## Zll generator ratios across PCBT and pT

These ratios are shown for truth-light inclusive probes; all flavour and association categories are in ZLL_GENERATOR_RATIOS.csv. PhPy8 and MGPy8 remain close to each other compared with the differences against Sherpa, which should be described as a broader generator-setup difference.

{chr(10).join(genlines)}

## Mirrored calibration-generator topology comparison

This comparison uses ttbar PhPy8/Sherpa and Zll MGPy8/Sherpa, so it is not a pure topology comparison. Residuals and local diagonal supported-pT tests are derived from saved eta-integrated primitives. Compare this table with the primary controlled topology table above; differences can reflect the changed Zll generator.

{chr(10).join(mlines)}

Full mirrored pT rows and tests are in TABLES/TOPOLOGY_MIRRORED_CALIBRATION_PAIR_PT.csv and TABLES/TOPOLOGY_MIRRORED_CALIBRATION_PAIR_TESTS.csv. No cross-pT covariance is available.

## Mirrored MGPy8/Sherpa counterfactual

The same symmetric all-four composition convention is recomputed with the Zll numerator taken from MGPy8. It is a calibration-generator comparison, not a pure topology test. The full pT and pT×eta values and covariance-propagated errors are saved in TABLES/COUNTERFACTUAL_MIRRORED_CALIBRATION_PAIR_*.csv.

{chr(10).join(mcflines)}

At PCBT 90–85, matching reduces the e/Zll residual from +6.62% to +4.85%, but its local supported-pT vector test (three bins) remains nonzero (p=0.0088). The mu/Zll residual is essentially unchanged (+5.87% to +5.92%, p=0.00075 after matching), and combined/Zll moves from +5.80% to +5.00% (p=0.00025 after matching). These are unadjusted local tests and use a changed Zll generator; they show that the primary composition-matching conclusion is generator-pair dependent, not that an intrinsic topology effect has been isolated.

## Validation

{validation_lines}
"""
    path=out/"FINAL_INTERPRETATION.md"
    base=path.read_text()
    marker="\n## Detailed composition by generator\n"
    base=base.split(marker)[0]
    base=base.split("\n## Validation\n")[0]
    path.write_text(base+extra)


if __name__ == "__main__":
    main()
