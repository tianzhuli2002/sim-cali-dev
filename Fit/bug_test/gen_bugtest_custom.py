#!/usr/bin/env python3

import argparse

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

def write_base_sf(f, idx):
    name = f"SF_{idx:03d}"
    f.write(f'NormFactor: "{name}"\n')
    f.write("  Nominal: 1\n")
    f.write("  Min: 0.1\n")
    f.write("  Max: 3.0\n")
    f.write("  Samples: b_jets_pass_pcbt90_20_60\n\n")

def write_squared_sf(f, idx):
    base = f"SF_{idx:03d}"
    squared = f"Squared{base}"

    f.write(f'NormFactor: "{squared}"\n')
    f.write("  Nominal: 1\n")
    f.write("  Min: 0.01\n")
    f.write("  Max: 9.0\n")
    f.write(f"  Expression: {base}*{base}: {base}[1,0.1,3.0]\n")
    f.write("  Samples: b_jets_pass_pcbt90_20_60\n\n")
def main():
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-n", "--nexpr",
        type=int,
        required=True,
        help="Number of base SFs and squared expressions to generate"
    )
    parser.add_argument(
        "-o", "--output",
        type=str,
        default="expr_stress_test.config",
        help="Output config file name"
    )
    args = parser.parse_args()
    if args.output != "expr_stress_test.config":
        out = args.output + f"_n{args.nexpr}.config"
    else:
        out = f"expr_stress_test_n{args.nexpr}.config"
    job_name = f"SIMCALIB_expr_n{args.nexpr}"

    with open(out, "w") as f:
        f.write(f"Job: {job_name}\n")
        f.write(HEADER)

        for i in range(1, args.nexpr + 1):
            write_base_sf(f, i)

        for i in range(1, args.nexpr + 1):
            write_squared_sf(f, i)

    print(f"[OK] Wrote {out}")


    #print(f"[OK] Generated {args.nexpr} base SFs + {args.nexpr} expressions")

if __name__ == "__main__":
    main()
