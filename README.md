# Simultaneous b/c/light calibration

This repository contains the maintained FastFrames, Postprocess, and Fit code
for the HyPER simultaneous calibration.  FastFrames defines the selected event
and writes compact multidimensional parents; Postprocess deterministically
projects those parents into exact Fit inputs; Fit resolves the physical INI
settings into a TRExFitter model.  Diagnostics read these products sideways and
do not define the fit.

## Building FastFrames

Build the custom frame in a separate build/install directory using the coherent
ATLAS/ROOT/FastFrames environment for the campaign:

```bash
cmake -S . -B /path/to/build \
  -DCMAKE_PREFIX_PATH=/path/to/FastFrames/install \
  -DCMAKE_INSTALL_PREFIX=/path/to/install
cmake --build /path/to/build -j
cmake --install /path/to/build
```

Select `FastFramesConfig/TtbarSingleLeptonCalibration.yml` or
`FastFramesConfig/ZllCalibration.yml` in the FastFrames batch configuration.
The checked-in YAML owns physics regions, compact parents, and weights; batch
input/output paths and native file sharding belong to the campaign config.

## Postprocess production

Set the intended output root in the operator Postprocess configuration and run
the one maintained interface from the repository root:

```bash
python3 Postprocess/runPostprocessing.py merge ttbar
python3 Postprocess/runPostprocessing.py make-inputs ttbar

python3 Postprocess/runPostprocessing.py merge zll
python3 Postprocess/runPostprocessing.py make-inputs zll
```

`all/` contains merged compact parents and `splitByPt/` contains the exact
one-dimensional Fit histograms plus W efficiency inputs. Each ordinary
source file carries all the fitted subdivisions for that source, including
the tight bLep raw-D_b children where configured. Projection and mapping
accept compatible Run-2 and Run-3 inputs. The Fit settings use the Run-3 release
`sim_cali_run3_2026_11_28_zyieldMG` (the `sim_cali_master_v2` compatibility release plus the corrected-trigger
Herwig and Sherpa-mix ttbar products and the Sherpa-template x MadGraph-yield Z product). See
`Postprocess/README.md` for the production options and diagnostics interface.

## FastFrames diagnostics and validation

Optional established diagnostics use `Postprocess/runDiagnostics.py`:

```bash
python3 Postprocess/runDiagnostics.py --list-jobs
```

The explicit small-real-subset validation suite uses
`Postprocess/runPhysicsValidation.py`; pass exact ROOT paths and select one or
more families with `--family` (or use `--all`).  It never changes production
configuration.

## Fitting

The calibration fit matrix lives in `Fit/settings/<data|mc-mc>/<topology>/<scenario>/<model>.ini` (seven model
families; see `Fit/settings/README.md`). The nominal collision-data calibration uses Powheg+Pythia8 ttbar and
MadGraph+Pythia8 Z+jets parent yields and tagging efficiencies, with Powheg+Pythia8 and Sherpa conditional templates
(`data/combined/tt-PP8__Z-ShxMG`); the template variations keep those yields. From `Fit/`:

```bash
source setup.sh
runfit --settings settings/data/combined/tt-PP8__Z-ShxMG/combined.ini   # ordinary TRExFitter h, w, f
plotsf --settings settings/data/combined/tt-PP8__Z-ShxMG/combined.ini   # SFs with the CDI reference
runfit --settings settings/mc-mc/combined/tt-ShMix_to_PP8__Z-Sh_to_MG/combined.ini   # Asimov MC-to-MC closure
plotsf --settings settings/mc-mc/combined/tt-ShMix_to_PP8__Z-Sh_to_MG/combined.ini   # SFs with the generator truth
```

`genconfig`, `runfit` and the plotting commands share the settings file and the `--postprocess-root` and
`--output-root` overrides. See [Fit/README.md](Fit/README.md) for the TREx commands behind `runfit` and the plotting
commands. Without `--output-root`, a fit is written below `Fit/trex-output/fits/` (not tracked). The executed
calibration matrix, with its fit outputs, figures and comparisons, is kept outside the repository with the same
`settings/` and `trex-output/fits/` layout.

Run periods: the configuration, projection, mapping and CDI selection are period-generic (`[fit] run_period`,
`<source>_<period>.root`), but only the Run-3 inputs and fits have been validated numerically.

## Existing regression checks

The source-only regression runner compiles the sources, runs `tests/test_*.py` and checks every maintained example
settings file with `genconfig --dry-run`. Fifteen of the 25 legacy unit tests fail because they exercise replaced
interfaces: eight modules import replaced configuration modules, four use the earlier Postprocess configuration keys
and options, two build synthetic parents for an earlier FastFrames booking, and one asserts a historical settings
name. Use the maintained Fit and Postprocess commands above to check the current end-to-end workflow.

```bash
./tests/run_nominal_regression.sh
```
