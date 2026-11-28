# Fit configuration and TRExFitter workflow

FastFrames defines the events and the histogram parents; Postprocess projects them into the one-dimensional fit
inputs; Fit turns one settings INI into one TRExFitter configuration and fits it. The generated TREx text is a
product, not a second settings file.

## Example settings

The maintained fits are the calibration matrix `settings/<data|mc-mc>/<topology>/<scenario>/<model>.ini`: seven
models (`ttbar_CDI`, `ttbar`, `zll_CDI`, `zll`, `zll_flip_CDI`, `combined_CDI`, `combined`), collision-data fits with
Powheg+Pythia8 tagging efficiencies and Sherpa, MadGraph or Herwig templates, and MC-to-MC closures (Sherpa-mix ->
Powheg+Pythia8 ttbar, Sherpa -> MadGraph or MadGraph x Powheg+Pythia8-yield Z). Each writes its fit to
`trex-output/fits/<same path>/`. [settings/README.md](settings/README.md) describes the models and sources and lists
every setting. Superseded settings are kept unchanged in `settings/legacy/` and
`settings/fullstat_run3/`; the parser does not read them.

## Environment and commands

```bash
cd Fit && source setup.sh
S=settings/data/combined/tt-PP8__Z-ShxMG/combined.ini
genconfig --settings $S --explain     # resolved model, no ROOT input read
genconfig --settings $S --dry-run     # settings, file presence and mapped provenance
runfit --settings $S                  # TREx h, (mc-mc) pseudo-data, w, f, polish and the acceptance check
plotsf --settings $S                  # data: CDI reference; mc-mc: generator truth
plotcorr --settings $S
plotnftruth --settings $S
plotdiagnostics --settings $S         # plotsf, plotcorr and plotnftruth
```

`setup.sh` loads the pinned StatAnalysis release and installs the Fit package. All commands take
`--postprocess-root DIR` (another input release with the same sources) and `--output-root DIR` (another fit
directory, e.g. for development). A fit directory holds `configs/` and the TREx job `trex-output/<job>/`;
`genconfig` refuses to regenerate a fit that already has a workspace or a fit result.

`runfit` only sequences ordinary commands, each resumable from `<output_root>/logs/`. By hand, from
`<output_root>/trex-output/`:

```bash
trex-fit.sh ../configs/config_<job>.config h
trexpseudodata --histograms-dir <job>/Histograms --config ../configs/config_<job>.config --mode asimov   # mc-mc only
trex-fit.sh ../configs/config_<job>.config w
trex-fit.sh ../configs/config_<job>.config f
# if TREx found no minimum (no Fits/<job>.root; TREx still exits 0): seed with the MC-stat gammas frozen
trex-fit.sh ../configs/config_<job>.config f StatOnly=TRUE
mv <job>/Fits/<job>.root <job>/Fits/<job>_seed.root; mv <job>/Fits/<job>.txt <job>/Fits/<job>_seed.txt
trex-fit.sh ../configs/config_<job>.config f FitResultsRootFile=$PWD/<job>/Fits/<job>_seed.root
# if the accepted result has EDM > 1e-5: refit once from it, so that HESSE runs at the minimum
mv <job>/Fits/<job>.root <job>/Fits/<job>_start.root; mv <job>/Fits/<job>.txt <job>/Fits/<job>_start.txt
trex-fit.sh ../configs/config_<job>.config f FitResultsRootFile=$PWD/<job>/Fits/<job>_start.root
```

From the default start Minuit stalls above the TREx EDM rule (1e-4) in most of these likelihoods; from the seed it
converges. The seed fit only freezes the MC-stat gammas (`StatOnly` adds no other change here: the model has no
systematics); the refit from it floats every parameter again. A fit is accepted only if Minuit status is 0/1,
EDM <= 1e-4, covQual 3, all values and errors are finite, no SF/NF/response factor sits at a bound and exactly the free
NormFactors of the config float (`configs/ACCEPTANCE.json`); a zero exit status of TREx is not acceptance.

`runfit --fitter native` keeps the research route (exact likelihood clone and native RooFit refit, accepted with the
clone's profile covariance) as a cross-check. On identical workspaces the ordinary TREx minima agree with it within
0.003 sigma. TREx HESSE can misestimate single SF errors of the large combined likelihoods (by up to 17 % in one
template variation, confirmed by profile-likelihood scans). `runfit --profile-covariance` adds the exact-clone profile
covariance of the SFs, NFs and responses at the TREx minimum as a companion of the result; `[plotting] covariance`
selects it for the SF, AntiSF, NF and correlation outputs (see [settings/README.md](settings/README.md)).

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

`plot_tools/` holds the plotting commands, `workflow_tools/run_fit.py` the `runfit` stage sequence, `native_fit/` the
native research cross-check and `root_tools/trex_pseudodata.py` the pseudo-data of `alt_mc` fits.

## Selected distributions

Run from `Fit/` after sourcing `setup.sh`. Select one or more exact region names
from the generated config. For example, after a combined data fit:

```bash
plotdistributions fit \
  --settings settings/data/combined/tt-PP8__Z-ShxMG/combined.ini --output /path/to/figures \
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
release=/data/leet/FF/sim_cali_inputs/sim_cali_run3_2026_11_28_zyieldMG/splitByPt
genconfig --settings settings/data/zll/Z-ShxMG/zll.ini
plotdistributions templates \
  --settings settings/data/zll/Z-ShxMG/zll.ini --output /path/to/comparison \
  --region Zll_HIER3_RAW_LOW_C_LOW_20_40 \
  --nominal "$release/Zll_Z_jets_SherpaShape_MadGraphYield_run3.root" \
  --alternative "$release/Zll_Z_jets_MadGraph_run3.root" \
  --nominal-label "Sherpa templates, MadGraph yields" \
  --alternative-label "MadGraph"
```

This writes the template yields and unit-area shape comparisons with weighted
MC uncertainties. Both modes follow the fitted observable edges. The W-pair
three-bin axis identifies no secondary vertex, secondary vertices in both W
jets, and a secondary vertex in exactly one W jet. The stored one-vertex
categories use distinct 10 and 20 GeV offsets and are merged in the fit.

`plotdistributions composition --settings S --output DIR` writes the input-level flavour composition of every fitted
region from the nominal MC templates (no fit): fractions and yields per PCBT interval and child, ordered W flavour pairs
and the W-pair SV state, with `composition.csv`.

Use `--family blep`, `--family wprobe` or `--family zll` for representative regions in a pT cell.
Repeat `--region` to select exact fitted regions. Mapped files must carry valid ownership provenance.
