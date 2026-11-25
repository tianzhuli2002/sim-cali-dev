# Fit configuration and TRExFitter workflow

FastFrames defines the events and the histogram parents; Postprocess projects them into the one-dimensional fit
inputs; Fit turns one settings INI into one TRExFitter configuration and fits it. The generated TREx text is a
product, not a second settings file.

## Example settings

The maintained fits are the seven files in `settings/data/` (collision data) and the same seven names in
`settings/mc-mc/` (alternative-MC pseudo-data). [settings/README.md](settings/README.md) describes their models and
sources and lists every setting. Superseded settings are kept unchanged in `settings/legacy/` and
`settings/fullstat_run3/`; the parser does not read them.

## Environment and commands

```bash
cd Fit && source setup.sh
genconfig --settings settings/data/combined.ini --explain     # resolved model, no ROOT input read
genconfig --settings settings/data/combined.ini --dry-run     # settings, file presence and mapped provenance
genconfig --settings settings/data/combined.ini               # checks every input histogram, writes the config
python -m native_fit.run --settings settings/data/combined.ini
genconfig --settings settings/mc-mc/zll_flip_CDI.ini --fit-plot
plotsf --settings settings/data/combined.ini
plotcorr --settings settings/data/combined.ini
plotnftruth --settings settings/data/combined.ini
plotdiagnostics --settings settings/data/combined.ini         # all three diagnostics
```

`setup.sh` loads the pinned StatAnalysis release and installs the Fit package. All commands take
`--postprocess-root DIR` (another input release with the same sources) and `--output-root DIR` (another fit
directory, e.g. for development). A fit directory holds `configs/` and the TREx job `trex-output/<job>/`;
`genconfig` refuses to regenerate a fit that already has a workspace or a fit result.

`python -m native_fit.run` runs genconfig, TREx `h`, the Asimov pseudo-data of an `alt_mc` fit, TREx `w`, an exact
likelihood clone fit, a RooFit refit with profiled covariance and the acceptance step; each stage resumes from
`<output_root>/logs/`. It is the route for the developed fits, where TREx minimisation stalls. `genconfig
--fit-plot` runs the conventional TREx `h`, `w`, `f` (with rounded pseudo-data for `alt_mc`) and `plotsf`.

TREx itself runs through the repository wrapper:

```bash
./trex-fit.sh <generated-config> h      # or w, f, hwf
```

Mapped input products must already exist when fitting. Select a mapped nominal with `yields`
and `templates`, and a mapped MC observation with the exact mapped `alternative` stem.
The [settings reference](settings/README.md#samples) gives both forms and their truth definitions.

The wrapper checks that its configured `trex-fitter` links to the matching ROOT libraries. Set
`TREX_BIN`, `ROOT_SETUP` and `TREX_RUNTIME` to use a different coherent build. It prints the program
and ROOT version for each run.

## Code

`src/config_tools/`:

| Module | Content |
|---|---|
| `settings.py` | INI parser: one frozen `Settings` object, all checks of the settings |
| `model.py` | The fitted regions and samples; every MC sample carries the identity of its probe jets |
| `parameters.py` | SF, AntiSF, NF and conditional-response NormFactors, attached by probe identity |
| `efficiency.py` | Template integrals, AntiSF coefficients, truth SFs, input and provenance checks |
| `trex_config.py` | Job/Fit blocks, rendering and reading of TREx configs |
| `generate_config.py`, `explain.py`, `fit_paths.py` | `genconfig`, `--explain`, fit paths |

`plot_tools/` holds the plotting commands, `native_fit/` the native fit and `root_tools/trex_pseudodata.py` the
pseudo-data of `alt_mc` fits.
