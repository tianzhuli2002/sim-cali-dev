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
accept compatible Run-2 and Run-3 inputs. The example Fit settings use the Run-3 release
`sim_cali_run3_2026_11_27`: the verified compatibility release `sim_cali_master_v2` plus the
corrected-trigger Herwig ordinary file and the Herwig-shape/Pythia-yield ttbar mapping (its
`README.md` lists the ownership and provenance of every product). See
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

The seven model families have examples in both `Fit/settings/data/` and
`Fit/settings/mc-mc/` (see `Fit/settings/README.md`). From `Fit/`, initialise the
environment and read `Fit/settings/README.md` for every setting:

```bash
source setup.sh
genconfig --settings settings/data/combined.ini
```

### Fit modes

Use the native route for the developed combination and the conventional TREx
route for a simple Flip reference:

```bash
python -m native_fit.run --settings settings/data/combined.ini
genconfig --settings settings/mc-mc/zll_flip_CDI.ini --fit-plot
```

`genconfig` and the fit and diagnostic commands share the settings file and
the `--postprocess-root` and `--output-root` overrides. See
[Fit/README.md](Fit/README.md) for the fit stages and plotting commands.

## Existing regression checks

The source-only regression runner compiles the sources, runs `tests/test_*.py` and checks every
maintained example settings file with `genconfig --dry-run`. Fifteen of the 25 legacy unit tests fail
because they exercise replaced interfaces: eight modules import replaced configuration modules, four use
the earlier Postprocess configuration keys and options, two build synthetic parents for an earlier
FastFrames booking, and one asserts a historical settings name.
Use the maintained Fit and Postprocess commands above to check the current end-to-end workflow.

```bash
./tests/run_nominal_regression.sh
```
