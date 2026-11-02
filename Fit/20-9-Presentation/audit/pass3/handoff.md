# Pass 3 handoff

## CONFIRMED

1. Direct Zll uses physical GN2v01 PCBT regions; Flip uses physical GN2Flip
   PCBT regions.  Flip's nominal-GN2 raw-b score is an auxiliary subdivision
   of its physical 65–0 parent only.
2. Direct alt-MC fixes b/c to the maintained truth policy and floats light;
   direct data fixes b/c to CDI with `first_overlap` and floats light.  Flip
   floats b/light and fixes c to unity in both targets.  Direct optimal WP65
   is fixed to one; it is not an independently measured point.
3. The Zll data overlay keeps `Zll_data_run3.root` as DATA and maps only the
   canonical Sherpa nominal link to
   `Zll_Z_jets_SherpaShape_MadGraphYield_run3.root`.  The mapped primary
   integrals equal MadGraph in the checked cells; mapped shapes and flavour
   composition are not original Sherpa.
4. The maintained Zll truth references are aggregate fitted-mixture
   references (primary Z+jets plus configured Zll backgrounds), with native
   presentation pT bins and independent direct/Flip physical populations.
5. The 100–90 AntiSF relation closes from unrounded weighted yields; the CSV
   exposes only `~1e-5` residuals where the maintained efficiency interface has
   rounded to six decimals.

## Numerical evidence

* [zll_model_and_inputs.md](zll_model_and_inputs.md) records settings,
  generated-config and source-routing checks.
* [mapped_nominal_validation.csv](mapped_nominal_validation.csv) contains 72
  representative primary physical/score histograms at pT 20–50 GeV for
  Sherpa, MadGraph and mapped inputs.
* [zll_truth_references.csv](zll_truth_references.csv) contains 144 native
  truth-reference points and AntiSF consistency fields.

## SUPPORTED INTERPRETATION

The mapped Sherpa-shape/MadGraph-yield file is consistent with the intended
primary-yield mapping in the checked cells, but it defines a changed nominal
shape/composition rather than a Sherpa-equivalent file.

## Restrictions for Pass 4

* Use the native-grid truth table for presentation Zll closure.  Do not reuse
  a direct-GN2 truth reference for Flip.
* Exclude direct optimal WP65 fixed-to-one and all other fixed/tied entries
  from independently floated closure summaries, while retaining their policy
  in model tables.
* Treat data SF/CDI comparisons as conditional data-model comparisons, not
  truth closure.
* Do not treat the mapped Sumw2 child residuals as a yield failure, but retain
  them as a statistical-input caveat.
* The extra `zll_flip_optimal_cvslight4bin.ini` has no separate generated
  result; use the inventoried `zll_flip_optimal` result only.

## UNRESOLVED

The selected mapped ROOT inputs establish yields and representative partition
behaviour but do not by themselves establish whether the mapped Sumw2
bookkeeping is propagated consistently through every fitted region.  Pass 4
should avoid claiming a fully independent MC-statistical closure significance
where that covariance or source-level propagation is unavailable.
