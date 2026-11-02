# ttbar data configuration comparison

This is a read-only comparison of the live campaign files under
`/home/leet/FF/sim_cali_test/Fit/20-9-Presentation`.  The authoritative
generated configurations are:

- baseline: `fits/data/ttbar/base/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_base_data.config`
- original optimal: `fits/data/ttbar/optimal/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data.config`
- optimal without the W-charm score: `fits/data/ttbar/optimal/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data_nod.config`

The corresponding settings are `settings/data/ttbar_base.ini`,
`settings/data/ttbar_optimal.ini`, and `settings/data/ttbar_optimal_nod.ini`.

## Settings-level differences

The baseline-to-optimal change is a bundle of model changes, not an isolated
W-charm-score test:

| Section/key | baseline | original optimal |
|---|---|---|
| `[fit] name` | `p20_ttbar_base_data` | `p20_ttbar_optimal_data` |
| `[paths] output_root` | `fits/data/ttbar/base` | `fits/data/ttbar/optimal` |
| `[regions] blep_selection` | `base` | `WAnti90` |
| `[normalisation.blep] bottom_pt_bins` | `[20,40,60,140,400]` | `[20,140,400]` |
| `[normalisation.wprobe] model` | `shared_ll_lc_cl` | `factorised_one_charm` |
| `[normalisation.wprobe] charm_pt_bins` | absent | `[20,40,140,400]` |
| `[region_split.wprobe_raw_gn2]` | disabled | enabled; parents `65x100, 100x65`; threshold `6` |
| `[region_split.wprobe_charm]` | absent/disabled | `exact1c_vs_ll`; parents `100x90, 90x100, 100x100`; binary edge `[0.625]`; invalid separate |
| `[region_split.wprobe_d1c]` | explicitly disabled | absent/disabled |

The other baseline-to-optimal settings, including the ttbar samples,
background list, physical GN2v01 tagger, common pT bins, SF policy and CDI
mapping, remain the same in the parsed settings.  The optimal model retains
the mLB split and uses four-bin charm/light bLep normalisations; its bottom
normalisation is the merged `[20,140,400]` model.

The exact config counts are:

| generated model | regions | samples | NormFactors |
|---|---:|---:|---:|
| baseline | 396 | 3744 | 186 |
| original optimal | 476 | 4544 | 187 |
| optimal_nod | 416 | 3944 | 187 |

## Optimal versus optimal_nod

The parsed semantic difference between `ttbar_optimal.ini` and
`ttbar_optimal_nod.ini` is only the `[region_split.wprobe_charm]` block,
apart from the fit name.  In `optimal_nod` it is disabled.  The omitted
score keys are not active settings; comments in the file do not create a
second model difference.

The generated configs show the expected replacement, rather than an
attachment-only change:

- 90 exact1c child `Region:` blocks present in original optimal are absent
  from `optimal_nod`.
- 30 corresponding unsplit ordered-parent `Region:` blocks are present in
  `optimal_nod`.
- The net region count changes from 476 to 416, and the sample count from
  4544 to 3944.
- The 187 NormFactor names/coordinates are unchanged.  Thirty-six
  NormFactor blocks have different `Samples:` attachment lists, because
  unsplit parent samples replace the exact1c child samples.  No new
  physical SF/NF coordinate is introduced or removed.
- Common non-target sample blocks are unchanged.  Both configs use the
  same `HistoPath`, ttbar/data/background sample families and generated
  source routing.  The removed blocks use the exact1c score-child
  histogram names; the replacement blocks use the corresponding unsplit
  ordered-parent histograms.

Thus the new fit is a valid diagnostic of removing the W-charm score regions
from the optimal model, subject to the shared output-root caveat below.  It
is not evidence that the score implementation is wrong: the generated
configuration itself has the expected parent/child replacement structure.
This Pass 1 did not perform the requested histogram-level W-score physics
investigation.

## Output-root and result identity

Both optimal settings declare the same output root:

`/home/leet/FF/sim_cali_test/Fit/20-9-Presentation/fits/data/ttbar/optimal`

The fit name remains the identity.  Their job directories and authoritative
result paths are distinct:

- original optimal: `fits/data/ttbar/optimal/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data/`
- optimal_nod: `fits/data/ttbar/optimal/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data_nod/`

The first directory has no final `Fits/<job>.root`, `<job>.txt`, or
`CorrelationMatrix.yaml`; the second has all three.  A file found under the
shared parent output root must therefore be attributed by the exact job name,
not by the variant directory alone.

## Baseline matching limitation

The baseline is not an isolated no-W-charm-score version of optimal.  It also
has the base bLep selection, unmerged bottom NF pT bins, the shared W
normalisation model, and no raw-GN2 split.  Consequently, any later physics
comparison must use the intermediate ladder or a specifically matched
candidate; baseline versus `optimal_nod` alone cannot attribute an effect to
the W-charm score.
