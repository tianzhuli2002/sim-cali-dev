# Pass 2: ttbar optimal data-fit failure

## Scope and evidence

This is a read-only diagnosis of the three presentation ttbar data models.  The
authoritative settings are:

- baseline: Fit/20-9-Presentation/settings/data/ttbar_base.ini
- score-enabled optimal: Fit/20-9-Presentation/settings/data/ttbar_optimal.ini
- score-disabled optimal: Fit/20-9-Presentation/settings/data/ttbar_optimal_nod.ini

The generated configurations are in:

- Fit/20-9-Presentation/fits/data/ttbar/base/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_base_data.config
- Fit/20-9-Presentation/fits/data/ttbar/optimal/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data.config
- Fit/20-9-Presentation/fits/data/ttbar/optimal/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data_nod.config

The score-enabled data job has a partial output tree at

Fit/20-9-Presentation/fits/data/ttbar/optimal/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data/

It contains 952 Histograms files, 478 RooStats files, a combined RooWorkspace
model, Pulls and NormFactors PNGs, but it does not contain the authoritative
Fits/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data.root,
Fits/*.txt or Fits/CorrelationMatrix.yaml.  No RooFitResult was found in the
available score-enabled data output.  The diagnostic log is

Fit/20-9-Presentation/logs/ttbar_data_optimal_failure_diagnostic.txt

That file records the output inventory and settings, but not a complete
launcher/TREx stdout and stderr stream with a terminal Minuit or HESSE error.

## Confirmed failure stage

The score-enabled job reached configuration consumption, histogram/workspace
construction and production of partial RooStats/Pulls/NormFactors artefacts.
The available files do not establish that the final minimisation, HESSE,
uncertainty decomposition or final plotting workflow completed.  In
particular, there is no final RooFitResult from which a status, covariance
quality or EDM can be read.

The zero-filled error-decomposition files in the partial tree are not accepted
as a failure-stage diagnostic: they do not contain a valid final fit result and
cannot distinguish an error-decomposition failure from an earlier fit failure.
The exact terminal failure stage is therefore **UNRESOLVED**.  It is not
supported by the existing evidence to label it specifically as a minimiser
failure, a covariance failure or a later plotting failure.

## What is confirmed about the replacement fit

The score-disabled result is authoritative at

Fit/20-9-Presentation/fits/data/ttbar/optimal/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data_nod/Fits/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data_nod.root

Its RooFitResult has:

- minimiser status 0;
- covariance quality 3;
- EDM 3.1610009065e-08;
- invalid-NLL count 0;
- finite values and uncertainties for all inspected floating parameters;
- status history MINIMIZE, HESSE, MINIMIZE, HESSE.

Two inspected MC-stat gamma parameters are at the lower bound zero within
the parameterisation.  No physical SF or NF parameter was found at a bound.
Thus optimal_nod is numerically valid as a fitted result, with the usual
qualification that the two low-statistics MC-stat nuisance boundaries should
not be interpreted as physical calibration constraints.

## Score-child input evidence

The generated score model has three ordered physical parents:
100x90, 90x100 and 100x100.  Each of the ten W1/W2 pT combinations is
replaced by low, high and invalid children at exact1c-vs-ll threshold 0.625.
The selected ROOT inputs are under

/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt

and use data_run3.root, ttbar_nonallhad_run3.root, W_jets_Sherpa_run3.root,
Z_jets_Sherpa_run3.root, single_top_run3.root and diboson_run3.root.

For all 30 parent/pT cells checked, low + high + invalid closes to the
parent in both Sumw and Sumw2.  The largest relative Sumw2 residual was
approximately 1e-14, consistent with floating-point summation.  All 30
invalid children were exactly empty in the checked data and nominal sources,
including the checked flow bins.  This is a real property of the current
input, not an assumed absence of invalid events.  Some combined weighted-MC
histograms contain one negative regular bin from background-weight
cancellation; no selected bin was non-finite.

The score children are not uniformly compatible with the collision data.
Representative nominal data/MC ratios are:

- 100x90, 60-140/60-140: low 0.958 +/- 0.037, high 0.830 +/- 0.022;
- 90x100, 60-140/60-140: low 1.040 +/- 0.042, high 0.780 +/- 0.021;
- 100x100, 60-140/60-140: low 0.797 +/- 0.004, high 0.741 +/- 0.010.

The first two examples show a child-dependent response; the 100x100 example
has a similarly low response in both children and therefore mainly exposes a
parent normalisation discrepancy.  The 140-400 cells have finite but much
smaller effective entries, approximately 120-372 per combined MC child.

These findings make score-child data/model response a supported hypothesis for
the convergence change, but not a confirmed technical failure.  The exact
parent/child projection is exhaustive, and the same score-enabled model
converges for alternative-MC pseudo-data, so the existing evidence does not
demonstrate a universal score implementation defect.

## Identifiability evidence

The score-enabled and score-disabled optimal configurations declare the same
187 NormFactor names.  Disabling the score removes child observations and
restores their physical parents; it does not remove a separately declared
physical SF/NF coordinate.  In the valid optimal_nod fit, for example,
SFc_pcbt90_20_40 has correlation -0.754 with Ratio_W_1c_c20_40, while
SFc_pcbt65_20_40 has correlations -0.235 and -0.326 with the one-charm and
W-lb directions respectively.  This demonstrates remaining composition/SF
coupling, but not a singular covariance.

Because the score-enabled collision-data fit has no final RooFitResult, its
parameter values, boundary behaviour and correlation matrix cannot be
compared as final estimates.  It is therefore not possible to prove from
existing results that the added score creates a numerical degeneracy.  The
additional child templates, 30 empty invalid observations and child-level
data/MC differences are plausible conditioning and modelling stressors, but
the minimiser/HESSE stage that would establish this is missing.

## Diagnosis

1. **Did the original optimal fit fail during minimisation?**  
   Unresolved.  The partial workspace and diagnostics prove substantial
   pre-final processing, but no final status or terminal error identifies the
   failing stage.

2. **Is optimal_nod genuinely converged?**  
   Confirmed: status 0, covariance quality 3, small finite EDM and zero
   invalid-NLL count, with a complete RooFitResult.

3. **Was disabling wprobe_charm the only meaningful model change?**  
   Confirmed at settings and generated-config level.  The detailed comparison
   is in optimal_vs_nod.md.  No unrelated selection, pT grid, SF policy, NF
   declaration or input source changed.

4. **Are score-child populations problematic?**  
   Confirmed: invalid children are empty and several low/high pairs have
   materially different data/MC ratios.  This is a modelling/statistical
   warning, not by itself proof of the fit failure.

5. **Is there a demonstrated numerical degeneracy or boundary problem?**  
   No.  It cannot be checked for the missing original result.  optimal_nod
   has no inspected physical SF/NF boundary and has a valid covariance.

6. **How do SFb, SFc and W normalisations change when the score is disabled?**  
   A final original-versus-nod change cannot be measured.  The matched
   nod-versus-optimal-alternative comparison is given in
   optimal_vs_nod.md; it shows sizeable fitted data/alternative differences
   in SFc and one-charm/W composition factors, with correlations that remain
   physical and finite.

7. **What is implicated?**  
   The evidence supports a collision-data sensitivity to the score-child
   templates and their added statistical/model constraints.  It does not
   distinguish that from a technical failure in the missing final workflow.
   A score implementation error is not established by the ROOT partition
   checks.

8. **Smallest discriminating next test:**  
   Recover the original launcher/TREx stdout and stderr, or run only the
   unchanged score-enabled data configuration once in an isolated output
   location with complete terminal logging.  The diagnostic must capture the
   first failure after workspace construction and save any RooFitResult or
   minimiser trace.  No threshold, prior, region or physical policy should be
   changed for that test.

