# Pass 3 — Zll model and input audit

## Scope and evidence

This is a read-only audit of the presentation Zll settings, their generated
TREx configurations, the mapped nominal overlay, the maintained truth-reference
implementation, and selected real ROOT histograms.  The authoritative settings
and generated configurations are under
`Fit/20-9-Presentation/settings/{alt_mc,data}` and
`Fit/20-9-Presentation/fits/{alt_mc,data}/zll_*`.  The compact numerical
evidence is in [mapped_nominal_validation.csv](mapped_nominal_validation.csv)
and [zll_truth_references.csv](zll_truth_references.csv).

## Confirmed model definitions

The four direct-GN2v01 alternative-MC configurations are `base`,
`cvslight_only`, `fixed1_only` and `optimal`.  The direct data configurations
are `base` and `optimal`.  The four GN2Flip alternative-MC configurations are
`base`, `cvslight_only`, `raw65_only` and `optimal`; the data configurations
are `base` and `optimal`.

All presentation Zll settings use the native pT grid
`[20,50,100,150,300]` GeV, independent b/c/light normalisations, and the
canonical six physical intervals represented in the generated regions as
physical `100–90` (`FAILWP90`), `90–85`, `85–77`, `77–70`, `70–65` and
`65–0`.  The generated configurations replace a subdivided physical parent
with its score children; they do not retain the parent as an additional
observation.

The direct and Flip physical parents are distinct in the generated histogram
names:

* direct: `Zll_basic_final_GN2v01_passPCBTWP...`;
* Flip: `Zll_basic_final_GN2Flip_passPCBTWP...`.

This is confirmed in representative generated sample blocks, including the
direct CvsLight children and the Flip raw-GN2 children.  The nominal GN2v01
raw score appears only as the explicitly configured Flip auxiliary split of
the physical Flip `65–0` parent; it does not replace the Flip physical
coordinate.

The relevant score models are:

* direct CvsLight: threshold `0.90`, parents `100–90`, `90–85`, `85–77`,
  `77–70`, invalid separate;
* Flip CvsLight: threshold `0.90`, parents `100–90`, `90–85`, `85–77`,
  invalid separate;
* Flip raw-GN2: nominal GN2v01 raw-b score, threshold `3.5`, physical
  parent `65–0`, invalid separate.

Representative generated configs contain the expected low/high/invalid sample
histograms.  The stored `invalid` histograms in the inspected Zll source are
empty for the selected representative cells.  Earlier validated parent/child
partitions cover the full repaired source contract; the selected native-pT
ROOT checks here confirm the current presentation files use the same physical
parent names and child replacement convention.

## Scale-factor policies

The generated NormFactor declarations agree with the settings:

| model | b SF | c SF | light SF | WP65 policy | CDI map |
|---|---|---|---|---|---|
| direct alt-MC | MC truth fixed | MC truth fixed | floating | base tied to WP70; optimal fixed to 1 | `first_overlap` |
| direct data | CDI fixed | CDI fixed | floating | base tied to WP70; optimal fixed to 1 | `first_overlap` |
| Flip alt-MC | floating | fixed to 1 | floating | no direct WP65 tie/fix | `ordered` |
| Flip data | floating | fixed to 1 | floating | no direct WP65 tie/fix | `ordered` |

The Flip charm value is therefore an imposed unity coordinate, not a fitted
or CDI-fixed charm calibration.  Likewise, direct optimal light WP65 is a
fixed model value and is not an independently measured closure point.

The `first_overlap` implementation is in
`Fit/src/plot_tools/readCDI.py`; it selects the first CDI interval overlapping
the requested direct analysis bin.  A representative coverage check over all
direct native b/c WP and pT combinations returned finite values.  Examples
are b WP100: `1.32, 1.18, 1.12, 1.04` for the four native pT bins and c
WP90: `0.8786, 0.986, 0.9801, 1.0192`.  This is different from the explicit
index-based `ordered` mapping used by Flip.

## Data and nominal input resolution

The direct and Flip data settings both point to
`Fit/20-9-Presentation/inputs/zll_mapped_nominal`.  The overlay resolves as:

* `splitByPt/Zll_Z_jets_Sherpa_run3.root` →
  `/data/leet/FFTutorial/sim_cali_postprocess_16_9/splitByPt/`
  `Zll_Z_jets_SherpaShape_MadGraphYield_run3.root`;
* `splitByPt/Zll_data_run3.root` → the original collision-data ROOT file;
* other background links → the original 16-9 postprocess files.

The generated data configs retain `Zll_data_run3` as the DATA HistoFile and
use `Zll_Z_jets_Sherpa_run3` as the canonical nominal sample name.  The
resolved nominal file is the mapped Sherpa-shape/MadGraph-yield product, not
collision data.  No pseudo-data substitution was found.

The alternative-MC configs instead use original Sherpa nominal and MadGraph
alternative Z+jets files, with the listed Zll backgrounds.  The maintained
truth source policy (`samples_utils.zll_truth_source_samples`) includes the
primary Z+jets source plus the configured nominal background mixture for the
Zll truth tables; it is not a Z+jets-only ratio.

The extra settings file
`settings/alt_mc/zll_flip_optimal_cvslight4bin.ini` declares the same fit name
and output root as `zll_flip_optimal` but has no separate generated config or
authoritative result in the Pass 1 inventory.  It is treated as an unresolved
settings identity/overwrite hazard, not as a separate fit result.

## Mapped nominal validation

The selected input comparisons use the original Sherpa, original MadGraph and
mapped ROOT files at native pT `20–50` GeV.  All inspected histograms are
one-dimensional 25-bin SV-mass histograms with finite contents and errors.
The mapped primary Z+jets integrals equal the MadGraph integrals to at most
`1.4e-9` in the extracted cells, while mapped/Sherpa ratios vary by flavour,
tagger and physical interval.  Thus the observed mapping is not a simple
shape copy: it preserves the MadGraph target yield while retaining a mapped
shape.  The complete selected values are in the CSV rather than inferred from
filenames.

For the inspected CvsLight and Flip raw-GN2 partitions, Sumw closure is at the
`<5e-6` level in the mapped file (and at machine precision for the physical
raw-GN2 parent after excluding the parent row from the child sum).  Mapped
Sumw2 does not close exactly: the largest relative residual is about `2.1e-3`
for the inspected CvsLight parent and `1.5e-2` for the low-statistics raw65
cells.  This is a statistical-error bookkeeping caveat of the mapped source,
not a yield-partition failure.  It must be retained when interpreting truth
uncertainties or MC-statistical constraints.  The exact values and histogram
paths are in `mapped_nominal_validation.csv`.

## Truth-reference contract

`zll_truth_references.csv` contains 144 native-grid points: two physical
taggers × three truth flavours × six exclusive physical PCBT intervals × four
pT bins.  They were evaluated through
`Fit/src/config_tools/truth_reference.py` and
`effmc_utils.get_mc_eff_pt_sim(..., canonical_truth=True)` for the selected
Zll source population.  For each point the denominator is the same selected
flavour canonical six-interval population; the numerator is the selected
exclusive physical interval.  The reference is the alternative/nominal
efficiency ratio, not an absolute yield ratio and not a pass/fail odds ratio.

The direct and Flip references are calculated independently from their own
physical parent histograms.  They must not be substituted for one another.
Truth statistical uncertainties are the maintained marginal weighted-
efficiency propagation.  No fit/reference covariance is fabricated.

The 100–90 derived AntiSF consistency is included in every CSV row.  Using the
maintained six-decimal efficiency interface, the largest direct-minus-derived
residual is `1.11e-5`; the remaining residuals are below that.  The residual is
consistent with the deliberate six-decimal efficiency return in
`effmc_utils.py`; direct recomputation from the unrounded weighted yields gives
machine-level closure.  Rows therefore carry `pass_unrounded` or
`pass_6dp_rounding`, not a fabricated unity value.

## Pass 3 assessment

**CONFIRMED:** the direct and Flip generated models use distinct physical
coordinates; data observations remain collision data; direct and Flip policies
and CDI mapping strategies are as intended; mapped primary Z+jets yields are
MadGraph-normalised; and direct/Flip truth references are independently
defined.

**SUPPORTED INTERPRETATION:** the mapped input changes the nominal shape and
flavour/interval composition relative to original Sherpa while enforcing the
MadGraph yield contract.  That is an intentional input-definition choice, but
it makes data SFs conditional on the mapped nominal model.

**UNRESOLVED:** the mapped file's non-closing Sumw2 child bookkeeping needs a
fit-level assessment before treating the mapped MC statistical uncertainty as
fully partition-consistent.  No Pass 3 evidence establishes that this changes
the fitted central values.
