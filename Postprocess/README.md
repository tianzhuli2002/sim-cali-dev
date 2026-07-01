# Postprocess

Postprocess turns FastFrames ROOT outputs into merged, flavour-split, and
pT-split ROOT files used by the fit configuration workflow.

The supported entry points are the wrapper scripts:

```bash
python3 Postprocess/runPostprocessing.py ...
python3 Postprocess/runPostprocessingZll.py ...
```

The same scripts can also be run from inside `Postprocess/`:

```bash
cd Postprocess
python3 runPostprocessing.py ...
python3 runPostprocessingZll.py ...
```

## Job Discovery

Use `--print-jobs` to list the numeric compatibility jobs. This does not require
ROOT or an ATLAS environment. The listing includes the job scope, action kind,
parameters, and task aliases.

```bash
python3 Postprocess/runPostprocessing.py --print-jobs
python3 Postprocess/runPostprocessingZll.py --print-jobs
```

## Numeric Jobs

The numeric `--jobs` interface is the stable compatibility workflow. Pass job
parameters after the job number with hyphens:

```bash
python3 Postprocess/runPostprocessing.py --jobs 1
python3 Postprocess/runPostprocessing.py --jobs 1,3-true,7

python3 Postprocess/runPostprocessingZll.py --jobs 1
python3 Postprocess/runPostprocessingZll.py --jobs 1,3-true,7-true-20:40:60:140:400,8
```

ttbar jobs:

1. `merge`
2. `flavour-fractions`
3. `pt-split`, parameter: `CreateNewFiles` true/false
4. `sv-mass`
5. `plots`
6. `check-outputs`, parameter: path to ROOT results
7. `per-flavour-variable-vs-svmass`
   aliases: `per-flavour-var-svmass`, `hyper-b`, `per-flavour`
8. `alt-nom-plots`, parameters: nominal ROOT file, alternative ROOT file,
   histogram path, output image
   aliases: `plot-alt-nom`, `ttbar-alt-nom-plots`

Zll jobs:

1. `merge`
2. `flavour-fractions`
3. `pt-split`, parameter: `CreateNewFiles` true/false.
   Existing non-configurable Zll split using `RunPtSplitZll.cpp`.
4. `sv-mass`
5. `plots`
6. `check-outputs`, parameter: path to ROOT results
7. `pt-eta-split`, parameters: `CreateNewFiles`, optional pT edges
8. `zll-per-flavour-variable-vs-svmass`
   aliases: `zll-per-flavour-var-svmass`, `zll-per-flavour`, `per-flavour`
10. `zll-alt-nom-plots`, parameters: nominal ROOT file, alternative ROOT file,
    histogram path, output image
    aliases: `plot-alt-nom-zll`, `alt-nom-plots`
11. `zll-flavour-yields-by-pt-and-variable`, parameters: nominal ROOT file,
    alternative ROOT file, output directory, y variable, channel
    aliases: `flavour-yields-by-variable`, `flavour-yield-plots`

## Named Tasks

Named tasks are convenience aliases for one wrapper job:

```bash
python3 Postprocess/runPostprocessing.py --task pt-split --write-new-files true
python3 Postprocess/runPostprocessing.py --task per-flavour-var-svmass
python3 Postprocess/runPostprocessing.py --task alt-nom-plots \
  --plot-nominal nominal.root --plot-alt alternative.root \
  --plot-hist 'NOSYS/Region/histogram' --plot-output alt_nom.png
python3 Postprocess/runPostprocessingZll.py --task pt-split --write-new-files true
python3 Postprocess/runPostprocessingZll.py --task zll-per-flavour-var-svmass
python3 Postprocess/runPostprocessingZll.py --task flavour-yields-by-variable \
  --plot-nominal nominal.root --plot-alt alternative.root \
  --plot-outdir zll_flavour_yields --plot-yvar jet1_eta --plot-channel inclusive
```

## Dry Runs

Use `--dry-run` to print the Python action or ROOT command without executing it:

```bash
python3 Postprocess/runPostprocessing.py --task pt-split --write-new-files true --dry-run
python3 Postprocess/runPostprocessing.py --jobs 1,3-true,7 --dry-run

python3 Postprocess/runPostprocessingZll.py --task pt-split --write-new-files true --dry-run
python3 Postprocess/runPostprocessingZll.py --jobs 1,3-true,7-true-20:40:60:140:400,8 --dry-run
python3 Postprocess/runPostprocessingZll.py --task zll-alt-nom-plots --dry-run
```

Use `--compile-only` to load/compile `PostprocessingCpp/Postprocessing.cpp`
without running the selected ROOT macro:

```bash
python3 Postprocess/runPostprocessing.py --task pt-split --write-new-files true --compile-only
```

## Config-Driven Postprocessing

The postprocessing-only config uses `paths`, `sample_sets`, and `jobs`:

```bash
python3 Postprocess/runPostprocessing.py \
  --config Postprocess/configs/sim_cali_29_5_postprocess.yml --list
python3 Postprocess/runPostprocessing.py \
  --config Postprocess/configs/sim_cali_29_5_postprocess.yml --job ttbar_pt_split --dry-run
```

Split jobs read merged ROOT files from `all/` and write split templates to
`splitByPt/`. The current per-flavour plotting jobs read merged `all/` files
and write under `plots/...` where the C++ plotting code supports configured
output paths. The old `runPipeline.py` entry point has been removed; direct
wrapper commands still work.

## Layout

```text
Postprocess/
  runPostprocessing.py
  runPostprocessingZll.py
  postprocess_jobs.py
  PostprocessingCpp/
    Postprocessing.cpp              # ACLiC umbrella
    PostprocessingSplit.cpp
    PostprocessingPlots.cpp
    PostprocessingFlavourFractions.cpp
  PostprocessingPython/
    mergeFiles.py
    mergeFilesZll.py
    checkOuputs.py
    plotting_utils.py
    plot_alt_nom.py
    plot_flavour_fractions.py
    plot_flavour_yields_by_pt_and_variable.py
    Plotter/
    PlotterZll/
```

`plot_alt_nom.py` is the canonical alternative-vs-nominal histogram comparison
script.

`plot_flavour_yields_by_pt_and_variable.py` is the canonical Zll flavour-yield
plotter for leading-jet pT, optionally sliced by another variable.

## Known Remaining Cleanup

These are intentionally left for later passes:

- Some plotting and TRExFitter jobs depend on external tools and complete fit
  configuration, so wrapper dry-runs are the safest first check.
