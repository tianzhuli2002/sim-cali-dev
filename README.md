# Simultaneous flavour-tagging calibration

This repository implements the simultaneous calibration of b-, c- and light-jet scale factors (SFs) for GN2v01
pseudo-continuous b-tagging (PCBT). Three populations enter one TRExFitter likelihood:

| Population | Name in the code | Probe | Main sensitivity |
|---|---|---|---|
| b-enhanced | `blep` | leptonic-top b jet in single-electron ttbar events | b |
| l/c-enhanced | `wprobe` | ordered hadronic-W jet pair in single-muon ttbar events (W1 = harder jet) | c, light |
| Light-enhanced | `zll` | leading jet in Z(→ll)+jets events | light |
| Dilepton (optional, `[regions.dilepton]`) | `dilepton` | either of the two jets of a dilepton ttbar event, the other passing the 77% WP | b |

The ttbar events are reconstructed with HyPER without flavour-tagging information. In the b-enhanced population both
hadronic-W jets fail the 90% WP (WAnti90). Within each PCBT interval the fit uses the secondary-vertex mass and, in
selected intervals, further conditional observables (raw D_b, CvsLight, m_lb). The 60 tagged SFs (three flavours, five
tagged intervals, four pT bins with edges 20, 40, 60, 140, 400 GeV) are shared by the populations; the 100–90 SFs
follow from probability conservation with the efficiencies of each population, and normalisation factors (NFs) absorb
the flavour composition. The uncertainties are statistical: data, MC statistics and the configured NF and response
constraints.

The nominal collision-data fit uses Powheg+Pythia8 ttbar and, for Z+jets, MadGraph+Pythia8 parent yields with Sherpa
conditional shapes. The maintained settings are for Run 3.

A further population, W+c (a soft muon inside the probe jet, FastFrames `WcSoftMuonCalibration.yml`, Postprocess
topology `wc`, Run 3 only), has fit inputs but is not part of any fit yet. Run-2 samples and merged products are configured in
FastFrames and Postprocess, but no Run-2 calibration is set up.

The work extends the existing simultaneous calibration of this repository (Simon Della Santa).

## Repository layout

```text
FastFramesConfig/, Root/, Calibrator/   FastFrames configurations and the custom frames (selections, variables)
Postprocess/                            merging, fit-input projection, generator-template mapping, input diagnostics
Fit/                                    settings INIs -> TRExFitter configuration -> fit -> SFs, NFs and figures
sample_naming.py, selection_catalogue.py, template_mapping.py   sample, selection and mapping definitions
```

| Configuration | Describes | Used by |
|---|---|---|
| `FastFramesConfig/*.yml` | event selections, histograms and samples | FastFrames |
| `Postprocess/configs/postprocess.yml` | merged samples, projections and the input collection (`output_root`) | `runPostprocessing.py` |
| `Postprocess/configs/diagnostics.yml` | input-level figures: samples, generator comparisons, plot requests, studies | `runDiagnostics.py` |
| `Fit/settings/<data,mc-mc>/<topology>/<scenario>/<model>.ini` | one fit: samples, regions, SF/NF policies, fit directory, standard figures | `genconfig`, `runfit`, `plotfit`, ... |

## Setup

The commands below assume `/cvmfs/atlas.cern.ch`. After cloning, initialise the CDI submodule:

```bash
git submodule update --init Fit/comb_CDI
```

FastFrames needs its own installation (see the FastFrames documentation). Build the custom frame once and make its
library visible to FastFrames:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/FastFrames/install -DCMAKE_INSTALL_PREFIX=$PWD/install
cmake --build build -j4 && cmake --install build
export LD_LIBRARY_PATH=$PWD/install/lib:$LD_LIBRARY_PATH     # libCalibrator, loaded by FastFrames
```

`Postprocess/setup.sh` provides PyROOT for the production commands. `Fit/setup.sh` sets up StatAnalysis 0.8.0 (ROOT,
TRExFitter) and the Fit package in `Fit/.venv`; it is also the environment of the input diagnostics.

## Workflow

Set the site paths (`/path/to/...`) in the FastFrames YAMLs and in `Postprocess/configs/postprocess.yml`, or pass them
on the command line. Each step can be rerun on its own.

```bash
# 1. FastFrames histograms (FastFrames.py of the FastFrames python/ directory; one metadata directory per topology)
python3 FastFrames.py -c FastFramesConfig/TtbarSingleLeptonCalibration.yml --step h \
    -i /path/to/metadata/ttbar --output_path_histograms /path/to/fastframes/ttbar
python3 FastFrames.py -c FastFramesConfig/ZllCalibration.yml --step h \
    -i /path/to/metadata/zll --output_path_histograms /path/to/fastframes/zll
# only for fits with [regions.dilepton], from dilepton ntuples
python3 FastFrames.py -c FastFramesConfig/TtbarDileptonCalibration.yml --step h \
    -i /path/to/metadata/dilepton --output_path_histograms /path/to/fastframes/dilepton

# W+c inputs, from WcSoftMuon ntuples (not used by any fit yet)
python3 FastFrames.py -c FastFramesConfig/WcSoftMuonCalibration.yml --step h \
    -i /path/to/metadata/wc --output_path_histograms /path/to/fastframes/wc

# 2. Postprocess (repository root): merge, project the fit inputs, map generator templates
source Postprocess/setup.sh
for topology in ttbar zll; do
  python3 Postprocess/runPostprocessing.py merge $topology --period run3 --local
  python3 Postprocess/runPostprocessing.py make-inputs $topology --period run3
done
python3 Postprocess/runPostprocessing.py map-templates zll --yields Zll_Z_jets_MadGraph --templates Zll_Z_jets_Sherpa
python3 Postprocess/runPostprocessing.py map-templates zll --yields Zll_Z_jets_Powheg_Pythia --templates Zll_Z_jets_MadGraph
python3 Postprocess/runPostprocessing.py map-templates ttbar --yields ttbar_nonallhad --templates ttbar_nonallhad_Herwig \
    --fallback yields

# 3. Input checks, fit and figures (from Fit/)
cd Fit && source setup.sh
export ROOT_SETUP=/path/to/thisroot.sh TREX_BIN=/path/to/trex-fitter TREX_RUNTIME=/path/to/TRExFitter
S=settings/data/combined/tt-PP8__Z-ShxMG/combined.ini      # nominal calibration
python3 ../Postprocess/runDiagnostics.py --settings "$S"     # input diagnostics of this fit; no fit needed
genconfig --settings "$S" --explain                          # the resolved model in words
runfit    --settings "$S"                                    # configuration and fit
plotfit   --settings "$S"                                    # standard figures, as selected in [plotting]
```

`runfit` writes the TRExFitter configuration itself, and `genconfig --settings "$S" --fit-plot` runs `runfit` followed
by `plotfit`. Plotting never refits. Without `[paths] postprocess_root` in the INI the fit reads the `output_root` of
`Postprocess/configs/postprocess.yml`.

[Postprocess/README.md](Postprocess/README.md) describes the input production and diagnostics,
[Fit/README.md](Fit/README.md) the fit and figure commands, and [Fit/settings/README.md](Fit/settings/README.md) the
settings and calibration models. [docs/physics_contract.md](docs/physics_contract.md) collects the histogram and
naming conventions, and [docs/troubleshooting.md](docs/troubleshooting.md) common problems.
