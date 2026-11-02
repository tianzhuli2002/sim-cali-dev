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
python3 Postprocess/runPostprocessing.py check ttbar --stage inputs

python3 Postprocess/runPostprocessing.py merge zll
python3 Postprocess/runPostprocessing.py make-inputs zll
python3 Postprocess/runPostprocessing.py check zll --stage inputs
```

`all/` contains merged compact parents and `splitByPt/` contains the exact
one-dimensional Fit histograms plus W efficiency inputs.  See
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

The maintained settings and strict public grammar are listed in
[`Fit/SETTINGS.md`](Fit/SETTINGS.md). Historical settings use an explicit legacy
loader; the production parser does not translate their syntax. From `Fit/`, initialise the environment and read that guide
for the complete model and alternative-MC/data workflows:

```bash
source setup.sh
genconfig --settings settings_ttbar_sl.ini
genconfig --settings settings_combined.ini --fit-plot
# Protected alternative-MC closure uses the same command:
genconfig --settings settings/ttbar_sherpa_validation.ini --fit-plot
```

### Fit modes

The fit target is selected explicitly in each maintained settings file (`data`,
an alternative-MC closure, or an Asimov target).

The generated configuration is run with the shared ATLAS/ROOT environment via
the repository wrapper:

```bash
./trex-fit.sh <generated.config> h  # histogram/readiness preflight
./trex-fit.sh <generated.config> w  # workspace
./trex-fit.sh <generated.config> f  # fit
```

Paths, CDI sources, scale-factor policies, physical normalisation models,
region splits and plotting choices are explicit in each INI. Normal operation
does not require `SIM_CALI_POSTPROCESS_ROOT`; a temporary `--postprocess-root`
CLI override is available for validation. Alternative-MC and data workflows
are represented by their corresponding maintained INI, so the generated
model, inputs and constraints remain visible in one file.

## Cheap nominal regression

The source-only regression runner checks Python syntax, maintained contract
tests, the active FastFrames/Postprocess configuration alignment, selection
approval and TREx presentation policy without submitting jobs or running a
fit:

```bash
./tests/run_nominal_regression.sh
```

For a practical map from physics questions to the owning files and functions,
see [`docs/REPO_MAP.md`](docs/REPO_MAP.md).
