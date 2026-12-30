# Calibration fits

Each settings INI defines a fit. See the [settings reference](settings/README.md)
for the available models and their parameters.

| Command | Purpose |
|---|---|
| `genconfig` | Generate or inspect a TRExFitter configuration |
| `runfit` | Generate the configuration and run the fit |
| `plotfit` | Make the standard figures of a completed fit (selected in `[plotting]`) |
| `plotsf` | Plot the scale factors of one fit |
| `plotsfcompare` | Compare fits and references |
| `exportsf` | Export the fitted SFs in the CDI text format with the generator-modelling systematic of `[systematics]` |

The plotting commands read existing fit results; they do not rerun the fit.

## Setup and paths

```bash
cd Fit && source setup.sh        # StatAnalysis 0.8.0 (ROOT, PyROOT) and the Fit package in Fit/.venv
export ROOT_SETUP=/path/to/root/bin/thisroot.sh   # the ROOT build trex-fitter is linked against
export TREX_BIN=/path/to/trex-fitter TREX_RUNTIME=/path/to/TRExFitter   # executable; source tree (jobSchema.config)
git submodule update --init comb_CDI              # CDI files, for CDI-fixed fits and CDI comparisons
```

`trex-fit.sh` runs `TREX_BIN` with the ROOT of `ROOT_SETUP` and refuses to run without the three variables. Every
command takes `--settings INI`; the INI gives the fit directory and its inputs:

- fit directory: `[paths] output_root` (relative to the INI; the maintained INIs write below `Fit/trex-output/fits/`,
  untracked);
- input collection (the fit reads `<root>/splitByPt/`, conditional projections also `<root>/all/`): `[paths]
  postprocess_root` if set; else, for an existing fit, the collection recorded in its generated config; else the
  `output_root` of `Postprocess/configs/postprocess.yml`.

`--output-root DIR` and `--postprocess-root DIR` override them for one command (relative to the working directory).
A custom input collection (another Postprocess YAML or `--output-root` of `runPostprocessing.py`) therefore needs
`[paths] postprocess_root` or `--postprocess-root`.
An existing fit is always plotted with the inputs it was made from: a different `--postprocess-root` or `[paths]
postprocess_root` for it is an error, as is a missing input file; nothing falls back to another collection. A site
copy of an INI with absolute `[paths]` (and `[cdi] base_dir`) makes every command configuration-only. A fit
directory holds:

```text
<output_root>/configs/      generated config, settings.ini copy, ACCEPTED_RESULT, ACCEPTANCE.json
<output_root>/logs/         <stage>.log and <stage>.ok of runfit, REVISION
<output_root>/trex-output/<job>/   TREx job: Histograms/, RooStats/ (workspace), Fits/, SFsPlots/,
                                   CorrelationPlots/, NormFactorTruth/
<output_root>/plots/distributions/<family>/   standard fitted distributions and fit quality
```

## Configuration and fit

```bash
S=settings/data/combined/tt-PP8__Z-ShxMG/combined.ini
genconfig --settings "$S" --explain      # the resolved model in words
genconfig --settings "$S"                # write the configuration only
runfit    --settings "$S"                # one fit
plotfit   --settings "$S"                # its standard figures
genconfig --settings "$S" --fit-plot     # runfit, then plotfit
```

## Fit execution and acceptance

`genconfig` checks every input histogram and mapped-product record and refuses to overwrite a fit that already has a
workspace or result. `runfit` runs these stages, each resumable from `logs/<stage>.ok`: `genconfig`;
`trex-fit.sh CONFIG h`; for `target = alt_mc`, `trexpseudodata --mode asimov`; `trex-fit.sh CONFIG w`;
`trex-fit.sh CONFIG f`; a polish refit; the acceptance check. MC-to-MC pseudo-data replace the TREx data histograms
by the Asimov sum of the alternative signal and the nominal backgrounds in exactly the fitted regions and bins (no
fluctuation), and are validated in the workspace; the nominal prediction keeps the nominal templates.

From the default start Minuit often stops above the TREx EDM rule in these large likelihoods (TREx then writes no
result); `runfit` then fits once with the MC-stat gammas frozen (`StatOnly=TRUE`) and refits everything from that
point. A result with EDM > 1e-5 is refitted once from itself, so that HESSE is evaluated at the minimum. The fit is
accepted (`configs/ACCEPTANCE.json`) only with Minuit status 0/1, EDM <= 1e-4, a full covariance (covQual 3), finite
values and errors, no SF, NF or response factor at a bound, and exactly the free NormFactors of the config floating.
A rejected fit stops `runfit` (and `--fit-plot`) with the reason; its logs stay in `logs/`.

`logs/<stage>.log` keeps the complete output of every stage (written line by line, so it is complete after an
interrupted session). On a terminal `runfit` also shows that output live; redirected (`runfit ... > run.log`, `nohup`)
it prints only the stage summaries. Every stage reports its start, completion and elapsed time, or `skipped` when its
marker exists, or `FAILED` with its log (and, when redirected, the end of the log). An accepted fit ends with the
target, settings, output directory, fit status, covariance quality, EDM, elapsed time and acceptance.

SF, AntiSF, NF and correlation outputs and all postfit bands use the covariance of this result (HESSE at the minimum:
symmetric, local errors). The uncertainties are statistical: data, the MC statistics (one gamma per bin with
`mcstat_threshold = 0`) and the configured NF and response constraints; there are no experimental or modelling
systematics. The likelihood includes TREx's Gaussian NormFactor constraints (`Tau`), built at fit time; a likelihood
rebuilt from the workspace must add them. In the large collision-data likelihood, equivalent minima reached along
different Minuit paths (same NLL, values within 1e-3 sigma) can give HESSE errors differing by a few per cent.

## Plotting and comparisons

All figure commands read the accepted fit (never refit) and write the `[plotting] formats` (PDF and PNG; `--formats`
overrides); all except `plotsf` also write the drawn numbers (CSV, or `numbers/` companions). For a table of fitted SFs
and references use `plotsfcompare` (`tables/`). Input-level figures (selection controls, composition, efficiencies,
generator template comparisons) need no fit and are made by `Postprocess/runDiagnostics.py`
([../Postprocess/README.md](../Postprocess/README.md)).

`plotfit` (also run by `genconfig --fit-plot`) makes the standard figures selected in `[plotting]`: `plotsf`
(`scale_factors`), `plotcorr` (`correlations`), `plotnftruth` (`normalisation_factors`) and, per population,
`plotdistributions fit --figures <distribution_figures>` (`distributions`; default `integrated, quality`). Each tool
runs once. `--skip-sf`, `--skip-corr`, `--skip-nftruth` and `--skip-distributions` turn a tool off for one run;
`--formats`, `--corr-profile` and `--distribution-figures` override the INI; `--dry-run` prints the resolved commands.
`plotdistributions` and `plotnftruth` have no dilepton population yet: for a fit with `[regions.dilepton]` use
`plotfit --skip-distributions`; `plotnftruth` leaves the `Norm_Dilepton_*` NFs out. The same holds for `[regions.wc]`
(`Norm_Wc_*`, `T_Wc_*`, `TC_Wc_*`).
A tool switched off in `[plotting]` can still be run on its own (`plotsf --settings "$S"`). The `[plotting]` keys only
affect figures: they are not part of the TREx configuration, so changing them never makes `runfit` refit.

### Exporting scale factors with a generator-modelling systematic

`exportsf --settings S.ini` reads the accepted fit and the CSV of `[systematics] generator_modelling` (columns
`sf,component,shift`; `shift` is the signed relative shift, 0.05 = +5 %; every tagged SF of the fit needs a row for
every component, a missing row is an error). It writes, under `<trex output>/exportsf/`: `<flavour>_<fit name>.txt`
(CDI text format: `central_value(SF, stat%)` and one `sys(<component>, <shift>%)` per component, exclusive intervals
and the derived 100-90 AntiSF, whose component shifts re-evaluate the AntiSF with every tagged SF of that flavour and
pT scaled by (1 + shift)); `<fit name>_uncertainties.csv`; and `<fit name>_covariance.csv` (tagged SFs,
C_stat + sum_c v_c v_c^T with v_c = SF * shift, each component fully correlated across SFs, components independent).
The fit is not changed.

### Scale factors

`plotsf` draws the SFs of one fit vs pT per PCBT interval (exclusive, derived 100-90, cumulative)
and vs PCBT per pT bin, at the bin centres, fixed SFs open, with the fit's reference (`[plotting] reference`, `auto`):
MC-to-MC fits with the generator truth (alternative / nominal efficiency), direct-tag data fits with the external CDI of
`[cdi]` on its own native pT intervals (also for 100-90; not for the cumulative working points, and on the PCBT axis
only where the CDI interval is the fit bin), GN2Flip fits alone. A missing CDI interval is left out with a warning.
Fitted SFs are filled circles in the flavour colour; the reference is a grey open diamond at the physical pT
interval it represents, without horizontal offsets.
`plotsfcompare --settings A,B,.. --labels .. --output-dir DIR [--output-roots ..]` puts several fits on common axes
with one reference (default: the first fit's; `--comparison cdi|truth|none`, `--reference-settings`), with residuals,
pulls, uncertainty ratios and tables; a single fit keeps the flavour colours, several fits take one colour and marker
each (`--style-slots`); fits and the grey reference are offset inside the fit bin, and a CDI interval that differs
from the fit bin (positional correspondence, see the settings README) is named beside its marker, e.g. `CDI 140–250`.
`--summary` adds the compact flavour x PCBT layout,
`summary/<quantity>_<scale>/{all,first_three,last_three}`: `--summary-quantity sf|ratio|percent`, `--summary-scale
common|panel|matched|separate-untagged`, `--summary-propagate-reference`, `--summary-clip-references`. Points are
marked fitted, fixed, tied (light 65-0 tied to 70-65) or derived (100-90).

### Normalisation factors and correlations

`plotnftruth` draws the NFs and conditional responses with their generator reference (MC-to-MC) or
nominal value; `plotnftruth --compare A,B --labels .. --output-dir DIR` compares several fits (`nf_comparison.csv`,
shifts in units of the first fit's error). `plotcorr [--profile compact|standard|full]` and `plotcorrcompare
--settings A,B` draw the SF and NF correlations.

### Fitted distributions

`plotdistributions fit --settings S --output DIR (--family F | --region R ..)` evaluates the
TREx workspace (checked against RooFit) at the prefit point and the result. Native bins are the likelihood bins
(`prefit/`, `postfit/`, `prefit_postfit/`, `grids/`); exact aggregates sum native bins over PCBT, children or pT
(`aggregates/`, `--figures integrated`) with V = A G C Gᵀ Aᵀ. States: `prefit` (band from NF priors and MC-stat
constraints), `postfit` (fit covariance), `sf_only` (physical SFs fitted, every other parameter nominal; SF block of
the covariance) and `compare` (postfit of `--compare SETTINGS`, e.g. the same fit with `b = c = l = cdi`).
`--stack`, `--overlay` and `--ratio data|stack` choose the drawing in `overlay/`. `--figures quality` writes the
native-bin Poisson deviance and signed residuals per region, family and state (`quality/`; a W-pair bin counts once,
no p-value), `composition` the component fractions of every aggregate including the W1/W2 flavour marginals (no
uncertainties on fractions), `export` the native prediction with its gradients (`native_predictions.npz`).
`plotdistributions numbers DIR.. --output DIR [--formats ..] [--log auto|yes|no]` redraws saved `numbers/`
companions without ROOT (also the comparison companions of the input diagnostics).

### Conditional projections

`plotdistributions conditional --settings S --output DIR [--family F] [--observable O]
[--view V]` spreads every fitted entry over a finer observable with the within-cell shape of the merged parents
(`all/`): K = H(cell, j) / D(cell), V = (K G) C (K G)ᵀ. Observables: bLep pT, SV mass, m_lb; W-jet pT, W-pair SV state,
two-SV mean and single-SV mass; Z pT, SV mass, CvsLight and D_b. These are projections with nominal within-cell
shapes, not fits of the finer observable. Unavailable (no exactly conditioned parent): |η|, Z-boson pT, jet multiplicity, W m_jj,
continuous bLep D_b, per-jet SV masses of two-SV W pairs.

## Common failures

- `trex-fit.sh`: `ROOT_SETUP`/`TREX_BIN`/`TREX_RUNTIME` not set, or a ROOT build that does not match `trex-fitter`.
- `genconfig`: missing input file (the message names it and, for a mapped product, the `map-templates` command);
  `refusing to regenerate the config of an existing fit` (use a new `--output-root`).
- any command: `the fit in DIR was made from the inputs A, not B` (an existing fit keeps its input collection: drop
  `--postprocess-root`, or use a new `--output-root`).
- `runfit`: `another run of this fit holds logs/.lock`; `existing config differs` (settings or inputs changed: new
  output root); `TREx fit not accepted (...)` (see `logs/check.log`).
- Plotting: `does not exist: run genconfig ...` means the fit directory given by `--output-root` is not the one fitted.

## Implementation reference

| Module | Content |
|---|---|
| `config_tools/` | settings parser, fitted model, efficiencies and AntiSF coefficients, NormFactors, config rendering, `genconfig`, CDI |
| `workflow_tools/run_fit.py`, `plot_fit.py` | `runfit`, `plotfit` |
| `workflow_tools/export_sf.py` | `exportsf` |
| `root_tools/trex_pseudodata.py`, `workspace_model.py` | MC-to-MC Asimov pseudo-data; workspace yields and gradients (NormFactors, formula factors, MC-stat gammas; other structures are refused) |
| `plot_tools/distributions.py`, `distribution_render.py`, `fit_projection.py`, `conditional.py` | `plotdistributions` |
| `plot_tools/selection_controls.py`, `input_composition.py`, `input_templates.py` | input diagnostics (`Postprocess/runDiagnostics.py`): controls, composition, efficiencies, generator template comparisons |
| `plot_tools/sf_*.py`, `all_in_one_scale_factor.py` | `plotsf`, `plotsfcompare` |
| `plot_tools/normfactor_truth.py`, `correlation*.py`, `scientific_style.py` | `plotnftruth`, `plotcorr`, shared style |
