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

## Selected distributions

Run from `Fit/` after sourcing `setup.sh`. Select one or more exact region names
from the generated config. For example, after a combined data fit:

```bash
plotdistributions fit \
  --settings settings/data/combined.ini --output /path/to/figures \
  --region B_ENHANCED_PASSPCBT90_20_40 \
  --region CL_ENHANCED_PCBT65_PCBT100_GN2lt6_40_60_20_40 \
  --region Zll_HIER3_RAW_LOW_C_LOW_20_40
```

The command writes paired prefit and postfit figures with a data-to-prediction
ratio. It uses the generated config, workspace and result resolved from the
settings. `--output-root` selects a different fit. A trustworthy fit covariance
is required. The prefit band propagates the Gaussian NF and MC-statistical
constraints. The postfit band propagates the saved covariance through the bin
yield derivatives. Stack components are fitted template classes built from
the probe flavours.

To compare two Zll source templates on the same fitted histogram routes:

```bash
release=/data/leet/FF/sim_cali_inputs/sim_cali_run3_2026_11_27/splitByPt
genconfig --settings settings/data/zll.ini
plotdistributions templates \
  --settings settings/data/zll.ini --output /path/to/comparison \
  --region Zll_HIER3_RAW_LOW_C_LOW_20_40 \
  --nominal "$release/Zll_Z_jets_SherpaShape_MadGraphYield_run3.root" \
  --alternative "$release/Zll_Z_jets_MadGraph_run3.root" \
  --nominal-label "Sherpa shape, MadGraph yields" \
  --alternative-label "MadGraph"
```

This writes the template yields and unit-area shape comparisons with weighted
MC uncertainties. Both modes follow the fitted observable edges. The W-pair
three-bin axis identifies no secondary vertex, secondary vertices in both W
jets, and a secondary vertex in exactly one W jet. The stored one-vertex
categories use distinct 10 and 20 GeV offsets and are merged in the fit.

Use `--family blep`, `--family wprobe` or `--family zll` for representative regions in a pT cell.
Repeat `--region` to select exact fitted regions. Mapped files must carry valid ownership provenance.
