# ATLAS FTAG simultaneous calibration

This repository builds the ttbar single-lepton and Zll inputs for the GN2/GN2Flip
simultaneous calibration, generates TRExFitter configurations, and plots fitted scale
factors. Production pT intervals are strict `[low, high)` intervals. pT underflow and
overflow are excluded.

## Minimal route

Build the custom frame against FastFrames, source `setup.sh`, and let FastFrames write to
the two `raw_inputs` directories in `Postprocess/configs/postprocess.yml`. Merge and split
the configured campaign into `paths.results_dir`:

```bash
python3 Postprocess/runPostprocessing.py --list-jobs
python3 Postprocess/runPostprocessing.py 1 ttbar
python3 Postprocess/runPostprocessing.py 1 zll
python3 Postprocess/runPostprocessing.py 3 ttbar --dry-run
python3 Postprocess/runPostprocessing.py 3 ttbar
python3 Postprocess/runPostprocessing.py 3 zll
```

Install the Fit commands and validate the selected settings:

```bash
cd Fit
source setup.sh
simcali-settings validate --settings settings_combined.ini
genconfig --settings settings_combined.ini --dry-run
genconfig --settings settings_combined.ini
./trex-fit.sh "$(python3 -c 'from config_tools.fit_paths import resolve_generated_config; print(resolve_generated_config("settings_combined.ini"))')" hwf
plotsf --settings settings_combined.ini
plotsfcompare --settings settings_combined.ini,settings_combined_alt.ini --labels data,altMC
plotcorr --settings settings_combined.ini
```

`genconfig` constructs exact `pTSplits` histogram names from `[jet_pt]`. Missing ROOT
files, histograms, fitted parameters, or explicitly fixed parameters are fatal. Fit paths
are constructed from the explicit settings name and are never found by directory scans.

## Documentation

- [Postprocessing](Postprocess/README.md)
- [Fit tools](Fit/README.md)
- [Physics and histogram contract](docs/physics_contract.md)
- [Troubleshooting](docs/troubleshooting.md)

FastFrames and TRExFitter require the normal ATLAS/ROOT environments. Pure-Python
`--help`, settings validation, postprocessing planning, and dry runs do not import ROOT.
