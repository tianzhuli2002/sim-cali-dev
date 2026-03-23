#!/usr/bin/env python3

import argparse

"""
python gen_bug_anti.py -n 100 --mode pair
python gen_bug_anti.py -n 100 --mode triplet
python gen_bug_anti.py -n 100 --mode quadruplet
"""

HEADER = """\
  CmeLabel: 13 TeV
  LumiLabel: 140 fb^{-1}
  POI: SF_001
  ReadFrom: HIST
  HistoPath: /data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt
  OutputDir: /data/leet/FFTutorial/myanalysis-fastframes/Fit/trex-output-sim/
  DebugLevel: 1
  WorkspaceCreationType: FORFIT

Fit: SIMCALIB
  FitType: SPLUSB
  FitRegion: CRSR
  NumCPU: 16

Region: B_ENHANCED_PASSPCBT90_20_60
  Type: SIGNAL
  Label: b-enh. tagged PCBT90, [20-60] GeV
  VariableTitle: SV Mass [a.u.]
  Binning: -10,0,2000,4000,6000
  DataType: DATA

Sample: b_jets_pass_pcbt90_20_60
  Type: SIGNAL
  HistoFiles: ttbar_nonallhad_run2,W_jets_run2,Z_jets_run2,single_top_run2
  Title: b-jets [20-60] GeV
  HistoNames: pTSplits/Electron_basic_final_HyPER_B_passPCBTWP90_b/jet_bLep_SV_mass_pt20to60_Electron_basic_final_HyPER_B_passPCBTWP90_b
  Regions: B_ENHANCED_PASSPCBT90_20_60

"""

# -----------------------
# Base SF
# -----------------------

def write_base_sf(f, idx):
    name = f"SF_{idx:03d}"
    f.write(f'NormFactor: "{name}"\n')
    f.write("  Nominal: 1\n")
    f.write("  Min: 0.1\n")
    f.write("  Max: 3.0\n")
    f.write("  Samples: b_jets_pass_pcbt90_20_60\n\n")

# -----------------------
# Generic N-plet expression
# -----------------------

def write_nplet_expression(f, expr_idx, arity):
    start = arity * (expr_idx - 1) + 1
    sfs = [f"SF_{i:03d}" for i in range(start, start + arity)]

    name = f"AntiExpr{arity}_{expr_idx:03d}"

    f.write(f'NormFactor: "{name}"\n')
    f.write("  Nominal: 1\n")
    f.write("  Min: 0.01\n")
    f.write("  Max: 3.0\n")

    terms = " ".join([f"- {sf}*0.2000" for sf in sfs])
    expr = f"(1 {terms})"
    deps = ",".join([f"{sf}[1,0.1,3]" for sf in sfs])

    f.write(f"  Expression: {expr}: {deps}\n")
    f.write("  Samples: b_jets_pass_pcbt90_20_60\n\n")

# -----------------------
# Main
# -----------------------

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-n", "--nexpr",
        type=int,
        required=True,
        help="Number of expressions to generate"
    )
    parser.add_argument(
        "--mode",
        choices=["pair", "triplet", "quadruplet"],
        required=True,
        help="Expression arity"
    )

    args = parser.parse_args()

    arity_map = {
        "pair": 2,
        "triplet": 3,
        "quadruplet": 4,
    }

    arity = arity_map[args.mode]
    n_sf = arity * args.nexpr

    out = f"expr_stress_test_{args.mode}_n{args.nexpr}.config"
    job_name = f"SIMCALIB_expr_{args.mode}_n{args.nexpr}"

    with open(out, "w") as f:
        f.write(f"Job: {job_name}\n")
        #f.insert("Job: SIM_CAL_GN2v01_PCBT_HyPER_Zll_only_1bins_24_1_allsamples_SFl_only")
        f.write(HEADER)

        # Base SFs
        for i in range(1, n_sf + 1):
            write_base_sf(f, i)

        # Expressions
        for i in range(1, args.nexpr + 1):
            write_nplet_expression(f, i, arity)

    print(f"[OK] Wrote {out}")
    print(f"     Mode: {args.mode} ({arity}-plet)")
    print(f"     Base SFs: {n_sf}")
    print(f"     Expressions: {args.nexpr}")

if __name__ == "__main__":
    main()
