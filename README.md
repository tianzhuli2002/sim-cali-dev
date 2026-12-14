# Simultaneous flavour-tagging calibration

This repository implements the simultaneous calibration of bottom, charm and
light jets for GN2v01 pseudo-continuous b-tagging (PCBT) in Run-3 data.
Three regions are combined in one TRExFitter likelihood:

| Region | Probe | Main sensitivity |
|---|---|---|
| b-enhanced | Leptonic-top b jet in single-electron ttbar events | b |
| l/c-enhanced | Ordered hadronic-W jet pair in single-muon ttbar events | c, light |
| Light-enhanced | Leading jet in Z(→ll)+jets events | light |

The ttbar reconstruction uses HyPER without flavour-tagging information.
In the b-enhanced region both hadronic-W jets must fail the 90% WP.
The fit uses secondary-vertex mass and auxiliary discriminants within the
PCBT intervals. It shares 60 tagged SFs (three flavours, five tagged
intervals and four pT bins, with edges at 20, 40, 60, 140 and 400 GeV).
The untagged (100–90) SFs follow from probability conservation, using
population-specific efficiencies. Normalisation factors describe the
flavour composition.

The nominal data fit uses Powheg+Pythia8 ttbar and Sherpa Z+jets conditional
shapes with MadGraph+Pythia8 parent yields.

## Repository structure and setup

```
FastFramesConfig/, Root/   FastFrames configurations and custom frame: event selection, multidimensional "parents"
Postprocess/               merging, projection into fit inputs, generator-template mapping, input diagnostics
Fit/                       settings INIs -> TRExFitter configuration -> fit -> SFs, NFs, figures
```

Three configurations divide the work:

| File | Describes | Used by |
|---|---|---|
| `Postprocess/configs/postprocess.yml` | the input production: FastFrames outputs, merged samples, projections; its `output_root` is the input collection | `runPostprocessing.py` |
| `Postprocess/configs/diagnostics.yml` | which input-level figures to make: samples, generator comparisons, categories, plot requests | `runDiagnostics.py` |
| `Fit/settings/<target>/<topology>/.../*.ini` | one statistical model: samples, regions, SF/NF policies, fit directory | `genconfig`, `runfit`, `plotfit`, `plotsf`, ... |

The input diagnostics and the fits both read the input collection; neither needs the other.

FastFrames (C++), ROOT with PyROOT, TRExFitter and Python 3 with NumPy, SciPy, Matplotlib and PyYAML. With
`/cvmfs/atlas.cern.ch`, `Fit/setup.sh` sets up StatAnalysis 0.8.0 and a virtual environment for the Fit package.

After cloning, initialise the CDI submodule:

```bash
git submodule update --init Fit/comb_CDI
```

## Running the calibration

Set the production paths in the FastFrames YAML files and in
`Postprocess/configs/postprocess.yml`. Each step can be run separately.
Plotting does not rerun the fit.

```bash
FASTFRAMES=/path/to/FastFrames/install          # FastFrames installation
METADATA=/path/to/metadata                      # FastFrames metadata, one directory per topology (ttbar/, zll/)
HISTOS=/path/to/fastframes                      # histogram output = samples.<topology>.source_dir of the Postprocess YAML

# FastFrames: build the custom frame, then fill the histograms of both topologies
cmake -S . -B build -DCMAKE_PREFIX_PATH=$FASTFRAMES -DCMAKE_INSTALL_PREFIX=install
cmake --build build -j && cmake --install build
python3 FastFrames.py --config FastFramesConfig/TtbarSingleLeptonCalibration.yml --step h \
    -i $METADATA/ttbar --output_path_histograms $HISTOS/ttbar
python3 FastFrames.py --config FastFramesConfig/ZllCalibration.yml --step h \
    -i $METADATA/zll --output_path_histograms $HISTOS/zll

# Postprocess (from the repository root): merge the shards, project the fit inputs, map generator templates
source Postprocess/setup.sh
for topology in ttbar zll; do
  python3 Postprocess/runPostprocessing.py merge $topology --local
  python3 Postprocess/runPostprocessing.py make-inputs $topology
done
python3 Postprocess/runPostprocessing.py map-templates zll --yields Zll_Z_jets_MadGraph --templates Zll_Z_jets_Sherpa --period run3
python3 Postprocess/runPostprocessing.py map-templates zll --yields Zll_Z_jets_Powheg_Pythia --templates Zll_Z_jets_MadGraph --period run3
python3 Postprocess/runPostprocessing.py map-templates ttbar --yields ttbar_nonallhad --templates ttbar_nonallhad_Herwig \
    --period run3 --fallback yields

# Input diagnostics (Postprocess/configs/diagnostics.yml), in the Fit environment (ROOT and the plotting package)
source Fit/setup.sh
python3 Postprocess/runDiagnostics.py

# Fit (from Fit/); the inputs are the output_root of Postprocess/configs/postprocess.yml unless the INI sets them
cd Fit
export ROOT_SETUP=/path/to/thisroot.sh TREX_BIN=/path/to/trex-fitter TREX_RUNTIME=/path/to/TRExFitter
S=settings/data/combined/tt-PP8__Z-ShxMG/combined.ini     # nominal calibration
runfit    --settings "$S"                                   # native fit
plotfit   --settings "$S"                                   # SFs, NFs, correlations, fitted distributions
```

`runfit` generates the configuration and runs the fit.
`plotfit` makes the standard figures from the fit result.
Alternatively, `genconfig --settings "$S" --fit-plot` runs both.

[Postprocess/README.md](Postprocess/README.md) covers the input production and input diagnostics,
[Fit/README.md](Fit/README.md) the fit and figure commands, and [Fit/settings/README.md](Fit/settings/README.md)
the calibration settings and models.

## Limitations

No experimental or modelling systematic uncertainties yet. The MC-to-MC closure of the loose charm SFs (90–85, 85–77,
77–70) at 140–400 GeV is about +7.5 % (C1) to +10 % (C2), and some tight light SFs are weakly constrained.

`tests/run_nominal_regression.sh` compiles the Python sources, runs the tests in `tests/` and resolves every
maintained settings file with `genconfig --dry-run` (set `POSTPROCESS_ROOT`).

## Further documentation

- [Physics and histogram conventions](docs/physics_contract.md)
- [Troubleshooting](docs/troubleshooting.md)
