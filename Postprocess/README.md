# Postprocess

Postprocess turns FastFrames ROOT outputs into the merged, flavour-split, and
pT-split ROOT files used by the Fit config-generation workflow.

Use the wrapper scripts first:

```bash
python3 Postprocess/runPostprocessing.py --print-jobs
python3 Postprocess/runPostprocessing.py --jobs 1
python3 Postprocess/runPostprocessing.py --jobs 1,3-true,7

python3 Postprocess/runPostprocessingZll.py --print-jobs
python3 Postprocess/runPostprocessingZll.py --jobs 3-true
```

The numeric `--jobs` interface is the stable compatibility workflow. Job
parameters are passed after the job number with hyphens, for example
`--jobs 3-true`.

## Dry Runs

Use `--dry-run` to print what would run without executing ROOT macros or Python
jobs:

```bash
python3 Postprocess/runPostprocessing.py --jobs 3-true --dry-run
python3 Postprocess/runPostprocessing.py --jobs 1,3-true,7 --dry-run
python3 Postprocess/runPostprocessingZll.py --jobs 3-true --dry-run
```

Use `--compile-only` to compile the shared C++ ROOT helper without running the
selected macro.

## Named Tasks

Named tasks are additive aliases. They do not replace the numeric `--jobs`
workflow:

```bash
python3 Postprocess/runPostprocessing.py --task merge
python3 Postprocess/runPostprocessing.py --task pt-split --write-new-files true --dry-run

python3 Postprocess/runPostprocessingZll.py --task pt-split --write-new-files true --dry-run
python3 Postprocess/runPostprocessingZll.py --task pt-eta-split --write-new-files true --pt-edges 20:40:60:140
```

## ttbar SL Jobs

`runPostprocessing.py` currently exposes:

1. Merge output files.
2. Produce flavour-fraction histograms.
3. Split output files in pT bins. Parameter: `CreateNewFiles` true/false.
4. Produce SV-mass per-flavour plots.
5. Make TRExFitter plots from `PostprocessingPython/Plotter`.
6. Check condor output files. Parameter: path to the ROOT results.
7. Produce per-flavour plots for HyPER B regions.

## Zll Jobs

`runPostprocessingZll.py` currently exposes:

1. Merge Zll output files.
2. Produce Zll flavour-fraction histograms.
3. Split Zll output files in pT bins. Optional pT edges use `:` or `;`.
4. Produce Zll SV-mass per-flavour plots.
5. Make TRExFitter plots from `PostprocessingPython/PlotterZll`.
6. Check condor output files.
7. Split Zll output files in pT x eta bins.
8. Produce per-flavour Zll histograms.
9. Run the newer Zll pT splitter.

## Directory Layout

Expected ROOT output layout:

```text
<input-base>/
  all/
  splitByPt/
```

`PostprocessingCpp/` owns the ROOT C++ helpers and macros.
`PostprocessingPython/` owns merging, output checks, and plotting helpers.
`PostprocessingPython/archive/` keeps old standalone helpers that are no longer
called by the wrappers.

## FastFrames Caveat

The muon pTSplit workflow depends on updated FastFrames YAML booking the TH3
inputs consumed by `Postprocessing.cpp::splitByTwoJetPt(...)`. After changing
FastFrames region booking, regenerate FastFrames outputs and rerun the pT split
postprocessing before using existing `splitByPt` ROOT files for TRExFitter.

## Plotting Smoke

The canonical ttbar data/MC plotting smoke is:

```bash
python3 Postprocess/PostprocessingPython/plotDataMCTtbarSL.py \
  --input-dir /data/leet/FFTutorial/sim_cali_ntuples/all \
  --channel electron \
  --region Electron_basic_final_HyPER_B \
  --variable mult3_score \
  --outdir /home/leet/FF/myanalysis-fastframes/Postprocess/dataMC_var_plots
```

`plotDataMCTtbarSL.py` resolves FastFrames region-suffixed histograms and falls
back from `probe_HyPER_score` to `hyper_TtbarLJets_mult3_Score` when needed.
