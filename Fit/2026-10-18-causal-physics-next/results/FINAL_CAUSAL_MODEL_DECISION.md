# Causal likelihood decision

Campaign: `Fit/2026-10-18-causal-physics-next/`
Branch: `refactor/p2-full-architecture`
Scope: fit-side causal physics, ttbar event-stage truth readiness, and Zll
generator consistency. q/g status: Deferred because required inputs are not presently available.
The final combined shared-SFl ttbar+Zll fit was not run.

## Decisions

| Question | Decision | Accepted standalone choice |
|---|---|---|
| Zll Powheg anomaly | **Z2 — the controlled staged-input contrast is stable and reproducible.** CvsLight child migration remains the leading source oracle, but the raw-endpoint C+V candidate fails V injection recovery and C-only slightly worsens both generator closures. A portable nuisance is not established. | Keep GN2v01, normal-WP CvsLight children, HIER3 `65–0`; add no new Zll nuisance. |
| b side | **B5 — blocked pending truth-linked single-lepton inputs.** Existing reconstructed-pT stages do not identify the earliest physical transition. | Sherpa corrected-C2 BNF3; Herwig full-process BNF2. |
| W one-charm | **Direct hard-W composition is now measured.** The true 1c fraction within exact-2W is 48.22% Pythia, 48.35% Herwig, and 50.46% Sherpa; selected charm-daughter truth labels are about 99.5% in supported cells. No exact SFc response was tested. | Fixed/shared `lcl`; no free-1c, inclusive R1c, or ordering nuisance. |
| W matching and conditional mSV | **MC23E M/V/S source diagnostics are available.** Herwig has 9.79 pp fewer exact-2W pairs than Pythia; at fixed 2W the median V shifts are small, and continuous both-valid S is integrated into one fit bin. Fit-bin leverage was not measured. | No M, C, V, or continuous-S nuisance promoted; retain the validated conditional-mSV mode as a diagnostic. |
| A90/X90 | AX1 overcorrects the event-linked transfer. | AX0. |

No common physical parameter basis `{R,A,M,C,V,S}` passed the causal, portability,
data-handle, and likelihood-identifiability gates in this campaign. The current
generator-specific empirical BNF definitions remain operational references;
they have not been replaced by an asserted physical interpretation.

## Zll symmetric closure

### Execution and configuration

The former local ROOT/TREx runtime stalled while reading its custom runtime
from `/data`. The campaign therefore used the installed CVMFS StatAnalysis
0.8.0 runtime (TRExFitter 1.9.0 with ROOT 6.40). Inputs, logs, temporary fit
outputs, and archives were isolated under this campaign and `/tmp`. The runner
executes the same `h → rounded pseudo-data →
w → workspace validation → f` sequence and checks the source config changes
are limited to `HistoPath` and `OutputDir`.

All six fits completed for MadGraph and Powheg at starts `0.75`, `1.0`, and
`1.5`. Each returned status 0 and covQual 3; EDM is below `5.3e-5`. The
unoffset final objective from the TREx logs is stable within `1.25e-5` for
MadGraph and `3.5e-6` for Powheg. The largest SFl-coordinate movement from
start 1.0 is `0.00132` of its start-1.0 error for MadGraph and `0.00245` for
Powheg. Do not compare the offset `RooFitResult.minNll()` values across starts;
the reported stability uses the same final NLL from the fit logs.

The normalized generated-config comparison has zero unexplained differences
for all three paired starts: 52 regions, 208 sample blocks, and 2,724
normalized lines per pair. The only retained distinctions are the intended
alternative sample, job/output identity, and generator-derived truth values.
All 40 fixed b/c values per generator agree with the independently extracted
truth values within `5.1e-6`, the expected five-decimal config rounding. The
exclusive-PCBT light truth policy and HIER3 `65–0` interval-union policy were
also checked. See `ZLL_CONFIG_EQUIVALENCE.md`,
`../2026-10-18-causal-likelihood-design/results/ZLL_GENERATOR_SYMMETRY_AUDIT.csv`,
and the current `ZLL_SYMMETRIC_START_CLOSURE.csv`.

### Fit result and source → leverage → SF movement

**Observation:** at start 1.0, normal-WP SFl closure over the 16 fitted
coordinates is:

| Alternative | Pull RMS, fit error only | Pull RMS with truth statistics |
|---|---:|---:|
| MadGraph+Pythia8 | 0.9161 | 0.6859 |
| Powheg+Pythia8 | 2.8785 | 2.3232 |

The contrast is stable over all three starts. Powheg’s largest normal-WP pull
is `+5.94σ` at `SFl_pcbt90_60_140`; `SFl_pcbt85_60_140` is `+4.59σ`. The
HIER3 WP65 light-union result is reported separately from the normal-WP RMS.

**Fit leverage:** the source-level diagonal-Sumw2 influence screen predicts
unmodelled Powheg shifts of `+0.0283` in SFl90 and `+0.0435` in SFl85 at
60–140 GeV, respectively `5.65` and `4.36` conditional source standard
deviations after profiling the other SFl coordinates and per-flavour/pT
normalisations. The corresponding MadGraph shifts are `+0.00165` and
`−0.00018`, each below `0.3σ`. These are linearized influence estimates, not
an exact TREx Fisher calculation.

**Source-level Z0/Z1/Z2 oracles:** after the controlled fit contrast survived,
the staged ROOT inputs were used for a diagonal-Sumw2 counterfactual study.
Each oracle changes only the alternative primary Z+jets histograms; common
backgrounds and nominal Sherpa templates stay fixed. The 12 configured
`Norm_Zll` rates are profiled at the direct-truth SF point. `SFl_leverage_chi2`
is the residual reduction from projecting onto all existing SFl derivative
directions after the rate directions. These are source-level oracles, not
exact fits. Z1 standardizes normal-WP CvsLight low/high fractions within each
flavour, pT and exclusive PCBT state. In HIER3 it standardizes only C_high
versus C_low inside RAW_LOW; the RAW_HIGH/RAW_LOW tag-state population is held
fixed.

| Oracle | MadGraph raw chi2 reduction | MadGraph SFl-leverage reduction | Powheg raw chi2 reduction | Powheg SFl-leverage reduction | Powheg predicted ΔSFl90/85 at 60–140 GeV |
|---|---:|---:|---:|---:|---:|
| Z0 parent b/c/light fractions | −0.26% | −1.40% | +1.88% | −2.64% | `+0.0304 / +0.0478` |
| Z1 CvsLight child fractions | +0.63% | −33.59% | +5.11% | +79.75% | `+0.00418 / +0.00770` |
| Z2 conditional mSV shape | +98.27% | +66.59% | +87.89% | +25.65% | `+0.0239 / +0.0355` |
| Z1 + Z2 | +99.73% | +91.49% | +99.08% | +96.50% | `−0.00040 / −0.00064` |

The parent-fraction oracle does not remove the SF-driving discrepancy. The
CvsLight child oracle reduces Powheg SFl-leverage chi2 by `79.75%` while
reducing global source chi2 by only `5.11%`; its predicted WP90/85 shifts move
from `+0.0283/+0.0435` to `+0.00418/+0.00770`. For MadGraph, the same oracle
increases SFl-leverage chi2 by `33.59%`. This rules out promoting the current
generator-difference oracle as a common nuisance. Conditional mSV shape alone
reduces Powheg global chi2 by `87.89%` but only `25.65%` of the SFl-leverage
chi2, so global residual size overstates its calibration effect. Z1+Z2
substantially reduces both source chi2 and predicted SFl bias in this
linearized screen, but its source-defined morph has not passed functional
portability, environment, data-handle, or exact-fit gates.

The Z2 probability oracle uses common mSV support and leaves unsupported or
signed groups unchanged. For Powheg this affected two groups and two bins;
the unsupported nominal SumW was `1.89×10⁻⁷` of the total. Two additional
groups have a small signed Sherpa high-mSV cell and were left unchanged. The
MadGraph oracle had one unsupported bin and two signed groups, with an
unsupported nominal fraction of `9.09×10⁻⁸`. These limitations do not touch
the leading Powheg WP90/85, 60–140 GeV cells: the alternative-only light
template `N_eff` values in their low, middle and high mSV bins are about
`51,070 / 20,653 / 344` at WP90 and `14,527 / 10,822 / 271` at WP85. The
minimum across all flavours in these two low-CvsLight categories is `49` and
`114`, respectively. Event-level positive/negative weight counts are not
retained by the fit-facing ROOTs, so negative-weight fractions cannot be
reconstructed. A file jackknife was not run because the highest-influence
cells have substantial effective support and the uncovered shape weight is
negligible.

### pT(Z)/Njets environment standardisation

The full-sign 9D campaign shards retain `pT(Z)`, selected-jet multiplicity,
weight sign, fit flavour, PCBT rank, and CvsLight child. MadGraph and Powheg
were reweighted to Sherpa separately inside each campaign, probe-pT bin,
working point, flavour, child, and positive/negative weight sign. The first
step matches `pT(Z)`; the second matches `Njets` conditional on `pT(Z)`. Each
step preserves the source SumW separately for positive and negative weights.
Only common support is standardized; unsupported groups are left at their
source weights and recorded in the support output. Zero-weight events are
counted but not reweighted. The intervention changes only normal working
points; HIER3 `65–0` and common backgrounds stay at their staged templates.

The exact baseline closure passed for all 9,720 normal-WP mSV bins across
Sherpa, MadGraph, and Powheg: every SumW and Sumw2 bin closes within the
configured tolerance. The largest absolute differences are `2.33e-9` in SumW
and `1.12e-8` in Sumw2. Per-shard checks and bin-level closure are recorded in
[`ZLL_ENVIRONMENT_SHARD_VALIDATION.csv`](ZLL_ENVIRONMENT_SHARD_VALIDATION.csv)
and [`ZLL_ENVIRONMENT_BASELINE_CLOSURE.csv`](ZLL_ENVIRONMENT_BASELINE_CLOSURE.csv).
The environment metrics, support, and factors are in
[`ZLL_ENVIRONMENT_STANDARDIZATION.csv`](ZLL_ENVIRONMENT_STANDARDIZATION.csv),
[`ZLL_ENVIRONMENT_STANDARDIZATION_SUPPORT.csv`](ZLL_ENVIRONMENT_STANDARDIZATION_SUPPORT.csv),
[`ZLL_ENVIRONMENT_STANDARDIZATION_FACTORS.csv`](ZLL_ENVIRONMENT_STANDARDIZATION_FACTORS.csv),
and the sign-separated event support is in
[`ZLL_NEGATIVE_WEIGHT_SUPPORT.csv`](ZLL_NEGATIVE_WEIGHT_SUPPORT.csv).
The results are a source-level diagonal-Sumw2 oracle, not exact TREx fits.

| Alternative | Environment stage | Source chi2 reduction | SFl-leverage chi2 reduction | ΔSFl90 at 60–140 GeV | ΔSFl85 at 60–140 GeV |
|---|---|---:|---:|---:|---:|
| MadGraph | `pT(Z)` | +1.15% | +0.11% | +0.00158 | −0.00029 |
| MadGraph | `pT(Z)+Njets` | +3.78% | −0.82% | +0.00131 | −0.00070 |
| Powheg | `pT(Z)` | −12.32% | +4.64% | +0.02817 | +0.04323 |
| Powheg | `pT(Z)+Njets` | +6.83% | +11.67% | +0.02831 | +0.04224 |

Positive reductions improve the corresponding chi2. Matching both environment
variables lowers Powheg's SFl-leverage chi2 from `117.01` to `103.36`, but its
WP90 bias is unchanged (`+0.02830` to `+0.02831`) and its WP85 bias changes
only from `+0.04353` to `+0.04224`. MadGraph's SFl-leverage chi2 increases
slightly. Adding the environment intervention to the Z2 conditional-mSV
oracle reduces Powheg leverage by `14.47%` relative to Z2 alone, while it
increases MadGraph leverage by `3.31%`. The environment therefore does not
remove the leading Powheg calibration bias and does not provide a portable
shared nuisance.

Support remains uneven in the most sensitive WP85/90, 60–140 GeV cells.
Across those support rows, the largest pT(Z) and conditional-Njets factors
are `1,360` and `425` for Powheg, and `70.8` and `19.8` for MadGraph. Two
Powheg and seven MadGraph weighted groups have no source weight and are marked
as such rather than filled. This limits the intervention to a diagnostic.

**Interpretation:** CvsLight child migration remains the dominant source-level
explanation for the Powheg SFl bias in the staged fit inputs. Environment
standardisation explains only a modest part of its SFl leverage and does not
materially move the leading WP90/85 bias. This does not establish whether the
remaining child migration is intrinsic response modelling or another source
effect. The new direct shard-to-template closure resolves the relevant
normal-WP source projection for this oracle; it does not validate HIER3 or
turn the source-level oracle into an exact likelihood result. No Zll nuisance
is promoted.

### Input lineage and effective statistics

Powheg lineage is now reproducible: all 200 existing shards are hashed and
their direct/joint SumW and Sumw2 checks close. A fresh deterministic merge
and Postprocess run produced `inputs/fresh_powheg_postprocess/`; all 720
histograms in its split ROOT agree exactly in class, dimensions, axes,
flow-inclusive contents, and errors with the staged historical Powheg split.
The nine-input `inputs/powheg_relineaged/` composite changes only the Powheg
split file; all eight shared ROOTs are byte-identical to the staged inputs.
The merged Powheg source and shard manifest are recorded in
`ZLL_INPUT_LINEAGE_FINAL.csv` and `ZLL_POWHEG_SHARD_MANIFEST.csv`.

The environment run processed the explicit campaign file list and sumweights
into 375 shards: 240 Sherpa, 45 MadGraph, and 90 Powheg. The original 375-job
cluster had one failed job, recovered by cluster `3662229`. Nineteen other
Powheg shards had exited zero despite XRootD open errors; their prior files
were preserved and replaced by cluster `3666546`. All 19 recovery jobs exited
zero with empty stderr, and the final inventory has exactly 375 expected
files. Per-shard axes, classes, finite contents, weighted child closure, and
count entries/flows passed validation. Their summed normal-WP templates close
to the staged fit inputs in every checked content and error bin. This resolves
the Sherpa/MadGraph lineage gap for the normal-WP source projection used here.
It does not reconstruct the historical full Postprocess ROOT lineage for
Sherpa/MadGraph. The earlier historical shard stores were not reread, and no
claim is made about unprojected histograms or HIER3.

The prior fit-facing TH1 audit recorded `SumW`, `Sumw2`, and
`N_eff=(SumW)^2/Sumw2`, but could not recover raw counts or sign-separated
weights. The full-sign 9D shard audit now provides positive, negative, and
zero-weight counts plus sign-separated SumW/Sumw2 for every normal-WP mSV root
bin, including flow bins. Summing those rows into the existing three mSV
summary ranges reproduces all 1,080 normal-WP fit-facing SumW/Sumw2 cells; the
largest absolute differences are `1.86e-9` and `9.31e-9`, respectively.

The highest-ranked Powheg SFl90/85 source contributions are the light,
`C_low_t0p90`, 60–140 GeV cells in the low and middle mSV ranges. Their support
is healthy and their negative-weight cancellation is small. The cell ranking
and grouped SumW/Sumw2 values are in
[`ZLL_SF_INFLUENCE_BY_CELL.csv`](ZLL_SF_INFLUENCE_BY_CELL.csv) and
[`ZLL_EFFECTIVE_STATISTICS.csv`](ZLL_EFFECTIVE_STATISTICS.csv):

| Generator | WP90 `N_eff` low / middle / high mSV | WP85 `N_eff` low / middle / high mSV | Negative-event fraction in low/middle mSV |
|---|---:|---:|---:|
| Sherpa | 141,319 / 59,952 / 1,383 | 42,718 / 27,480 / 996 | 14.3–14.6% |
| MadGraph | 28,349 / 13,703 / 573 | 7,313 / 6,403 / 713 | <0.013% |
| Powheg | 51,070 / 20,653 / 344 | 14,527 / 10,822 / 271 | 0.19–0.21% |

For the Powheg low/middle cells, `|SumW|/SumW_abs` is above `0.995`; the
largest SFl-influence cells are therefore not dominated by NLO cancellation
or finite-template support. Some finer high-mSV bins have lower support, but
they do not carry the leading SFl influence in the ranked screen. The
available evidence does not justify a file jackknife or bootstrap.

**Conclusion:** no Zll model change is justified yet. The observed contrast
survives the symmetric fit and start-stability test. The source oracles
localize most Powheg SFl leverage to CvsLight child fractions. The tested
`pT(Z)`/`Njets` intervention removes only a modest part of that leverage and
does not move the main WP90/85 bias; neither it nor its combination with Z2 is
portable across MadGraph and Powheg. The normal-WP shard lineage is now closed
to the staged templates, but the environment result remains a source-level
oracle and has not passed exact-fit or data-handle gates.

### Exact raw-endpoint candidate and injection follow-up

The fixed C+V source oracle was also carried through exact fits as a diagnostic
counterfactual. It reduced the normal-WP SFl pull RMS to `0.082` for MadGraph
and `0.045` for Powheg, with maximum normal-WP error ratios at or below `1.025`.
This applies a fixed source correction; it does not demonstrate that a
profiled nuisance can recover the correction or pass injection tests. The
summary and per-fit status are recorded in
[`ZLL_EXACT_ORACLE_SUMMARY.csv`](../continuation/zll/results/ZLL_EXACT_ORACLE_SUMMARY.csv)
and [`ZLL_EXACT_ORACLE_FIT_STATUS.csv`](../continuation/zll/results/ZLL_EXACT_ORACLE_FIT_STATUS.csv).

The profiled candidate used two explicit source modes in all 52 score/HIER3
regions: C migrates CvsLight child fractions relative to Sherpa while
preserving each flavour/pT parent yield; V changes the no-usable-SV fraction
while preserving each child total and the valid-SV conditional mass shape.
Powheg and MadGraph were retained as the raw Up and Down endpoints. The
`TWOSIDED` symmetrisation option was removed after the TREx `h` output showed
that it altered these endpoint anchors. The final V-only preflight confirms
that the Up/Down histograms equal their original endpoint histograms.
The final injection pseudo-data also uses fixed b/c scale factors of one,
matching the injected Sherpa point. Earlier symmetrised fits and injections with
inconsistent fixed heavy-flavour values are exploratory artifacts and are not
used as candidate results.

The final two-mode generator closures all converged with status 0 and covQual
3. Normal-WP SFl pull RMS fell from `0.916` to `0.450` for MadGraph and from
`2.878` to `0.810` for Powheg. The fitted C coefficients were
`−1.081 ± 0.120` and `+1.179 ± 0.108`, respectively. The V coefficients were
`+1.073 ± 0.030` and `−0.814 ± 0.024`, opposite the assigned raw-endpoint
signs for both generator closures. The good closure therefore did not by
itself validate the endpoint model.

The exact rounded-pseudo-data injections resolve that concern:

| Injection | C injected → recovered | V injected → recovered | Result |
|---|---:|---:|---|
| C only | `+1 → +0.993 ± 0.101` | `0 → −0.0007 ± 0.140` | Pass; recovery pulls `−0.07σ` and `−0.005σ`. |
| V only | `0 → +0.182 ± 0.135` | `+1 → −0.828 ± 0.024` | Fail; V recovery is `−76.9σ`. |
| C and V | `+1 → +1.093 ± 0.103` | `+1 → −0.827 ± 0.023` | Fail; V recovery is `−78.6σ`. |

All three injection fits converged with status 0 and covQual 3. The C response
is recoverable, but V is not; the joint model is therefore not a validated
candidate. Removing V and fitting C alone also fails the generator no-harm
check: MadGraph normal-WP pull RMS changes `0.916 → 0.925` (maximum error
ratio `1.023`), while Powheg changes `2.878 → 2.956` (maximum error ratio
`1.015`). No Zll nuisance is promoted. Retain the existing exclusive
CvsLight children and HIER3 `65–0` baseline.

The final machine-readable products are
[`ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_SUMMARY.csv`](../continuation/zll/results/ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_SUMMARY.csv),
[`ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_CLOSURE.csv`](../continuation/zll/results/ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_CLOSURE.csv),
[`ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_INJECTIONS.csv`](../continuation/zll/results/ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_INJECTIONS.csv),
[`ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_FIT_STATUS.csv`](../continuation/zll/results/ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_FIT_STATUS.csv),
and [`ZLL_C_MIGRATION_ONLY_ENDPOINT_SUMMARY.csv`](../continuation/zll/results/ZLL_C_MIGRATION_ONLY_ENDPOINT_SUMMARY.csv).
The associated endpoint and input provenance is in
[`ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_PROVENANCE.json`](../continuation/zll/results/ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_PROVENANCE.json)
and [`ZLL_C_MIGRATION_ONLY_ENDPOINT_PROVENANCE.json`](../continuation/zll/results/ZLL_C_MIGRATION_ONLY_ENDPOINT_PROVENANCE.json).
Generated exact-fit configs, ROOT outputs, and logs are under
`../continuation/zll/exact_fits/cv_stage_nuisance_retry1/` and
`../continuation/zll/logs/cv_stage_nuisance_retry1/`. The isolated runner is
[`run_zll_cv_stage_nuisance_candidate.py`](../tools/run_zll_cv_stage_nuisance_candidate.py);
no maintained fit configuration was changed.

## ttbar b side

The reusable bLep stage parents are in
`/data/leet/FFTutorial/ttbar_blep_stage_2026_10_17/`. They use reconstructed
probe pT, not truth b pT. In 60–140 GeV, Sherpa/Pythia transitions are:

| Transition | Transfer |
|---|---:|
| Unique-match population per parent | 1.0422 |
| Pretag selection conditional on unique match | 1.0301 |
| Correct assignment conditional on pretag | 0.9323 |
| Final tag conditional on pretag | 0.9957 |
| Total selected-probe yield per parent | 1.069 |
| Correct-origin selected-probe yield per parent | 0.997 |

Herwig/Pythia shows a different sequence in the same reconstructed-pT bin:
unique-match population `0.9141`, pretag conditional `0.9732`, correct
assignment conditional `0.9905`, and final tag conditional `0.9612`. The
first observed Herwig difference is already in the reconstructed-pT
unique-match population; Sherpa’s strongest post-match contribution is the
correct/wrong assignment mixture.

This is an observation about reconstructed-pT-selected parents. It does not
show whether the origin is hard truth pT/eta, local environment, acceptance,
reconstruction, or assignment. Consequently, there is no justified
`source difference → b-side likelihood leverage → SFb bias` chain for a new
R or A nuisance. The truth-enabled single-lepton ntuple directory
`/data/leet/FFTutorial/ttbar_blep_stage_ntuples_2026_10_17/` is absent; nearby
dilepton inputs are not a valid substitute. No new candidate derivative,
profile, or exact fit was produced.

**Decision:** B5. Retain corrected-Sherpa C2 BNF3 and full-process Herwig
BNF2. The old B1/B2 rate/tilt/curvature models remain rejected for closure or
fit stability. Do not promote R, A, or R+A without truth-pT stage closure,
environment standardisation, a data handle, and an SFb-identifiable
likelihood direction.

### Bounded truth-enabled input audit

The raw single-lepton Pythia, Herwig, and Sherpa files do contain the needed
truth b kinematics, W-daughter PDGs, role indices, tag decisions, SV mass,
and reconstructed controls. A 100-entry-per-generator schema pilot found
finite truth b pT/eta and valid role mappings in all 300 entries. This does
not supply the missing event-linked stage product: the configured
`ttbar_blep_stage_ntuples_2026_10_17/` output directory is absent, and the
existing ROOT stage parents are binned in reconstructed matched-jet pT.

A bounded Pythia FastFrames pilot produced a non-empty 2,000-fill 3D truth-b
pT × truth-b eta × matched-reco-pT sparse. Its first 2,000 events contain no
electron pretag or selected event, so this validates execution and coordinate
mapping only. A 50-row event ntuple contains valid finite truth b coordinates,
but lacks the role, tag, SV, assignment, and control branches required to
construct the causal stage chain. Extending that ntuple pilot fails at entry
64 (event 445924679): one direct leptonic-b match candidate is reported with
index `−1`. Resolve this count/index contract and extend the ntuple branch
list before running the matched Pythia-SL, Herwig-SL, and Sherpa-SL stage
comparison. Full findings and row-level audits are in
[`TTBAR_BLEP_CAUSAL_AUDIT.md`](../continuation/ttbar_b/TTBAR_BLEP_CAUSAL_AUDIT.md).

## ttbar W population and conditional response

Historical exact fits show that four free 1c factors worsen Sherpa combined
b/c RMS from `1.103` to `1.230`, while improving Herwig from `1.430` to
`0.970`. The Herwig improvement has `|corr(NF1c,SFc)|≈0.85`, up to `1.8×`
SF-error inflation, and substantial SFc movement. The source composition
oracle removes only `0.46%` of Sherpa residual but `38.2%` for Herwig.

The historical full-process matching proxy gave `P(2W)=59.36%` for Pythia and
`50.04%` for Herwig (`50.51%` after pT standardisation). Most of that proxy
difference was 2W versus an unknown match state. Within its 2W subset the
`lc+cl` fit-flavour proxy was `47.59%` for Pythia and `47.17%` for Herwig.
These reconstructed categories were not hard-process W-daughter truth.

The conditional mSV candidate has successful prior exact fits and separate
and joint Asimov injections: Sherpa `alpha=+0.986±0.050`, Herwig
`+0.778±0.062`. Its marginal response vectors have covariance-weighted cosine
`0.305` (unweighted `0.281`), so one common marginal template mode is not
established. Omitting the candidate direction in the source-level profile
screen predicts potential SFc shifts of `+2.285σ` for Sherpa and `+4.583σ`
for Herwig in the most affected coordinates; this makes the direction
important to diagnose but does not establish its physical origin.

The exact fit observable contract is in
`TTBAR_W_MSV_OBSERVABLE_CONTRACT.md`: the fit’s event-level value is
`average_SV_mass_Wjets_HyPER`, encoded as the mean of two positive W-leg SV
masses or tagged by a 10/20 GeV offset when only W1/W2 has a valid SV. It is
not a bLep candidate SV mass or an individual W-jet mass. This encoding can
carry W reconstruction/SV-availability mixture. A fixed `2W × true 0c/1c ×
tag-state` likelihood projection was unavailable in that compact parent. The
fullsim event-linked source analysis below now provides hard-W topology and
the fit-visible SV state, but it has not been projected through the failing
SFc coordinates.

**Current decision:** The direct true 1c composition and selected charm-label
checks do not support promoting free-1c as a hard-W charm nuisance. Keep
fixed/shared `lcl`. The conditional-mSV exact-fit improvement remains a useful
diagnostic, but no M/V/C fit-bin counterfactual or independent control fit has
established its physical origin.

### Historical compact-parent W-mSV source audit

The selected-support source audit separates a known matching count from the
`−1` unavailable/inconsistent state returned by
`wDaughterMatchCountAllowMissing` in `Root/Variables.cc`. Among known matches,
`P(2W | match known)` is `96.36%` for Pythia and `96.25%` for Herwig. The
all-state `P(2W)` values (`62.40%` and `52.79%`) differ mainly because the
known-match fractions differ; they cannot be interpreted as physical 2W
versus `<2W` composition. A total-preserving reweight of the known-match
states reduces the source diagonal chi2 by only `0.39%` overall and `0.016%`
on c-labelled SFc coordinates. Reclassifying `−1` as `<2W` produces a false
`68.2%` apparent reduction.

At fixed exact-2W support for a c-labelled jet leg, Herwig-minus-Pythia
changes the any-valid-SV fraction by `−0.009` percentage points on average
(RMS `1.43` pp). Among events with any valid SV, the both-valid fraction
changes by `+0.188` pp on average (RMS `0.268` pp). Within the both-valid
subset, three mass bands have median diagonal chi2 `0.48` for two degrees of
freedom. The fit-visible conditional response is therefore principally the
none/both/one W-SV state, not a resolved continuous mass shape. The source
parent stores reconstructed `ll/lc/cl` fit flavour and match count, but not
hard-W daughter PDGs or identities; it cannot establish a true W 0c/1c
efficiency difference. The improved conditional-mSV exact closure remains
numerically useful evidence, not a causal attribution. See
[`FINDINGS.md`](../continuation/ttbar_w/FINDINGS.md) for input, calculation,
and fit-coordinate provenance. This audit used the earlier compact parent;
the fullsim event-linked extension below supersedes its missing-hard-W-identity
limitation, not its warning about treating an unavailable match as `<2W`.

### Fullsim event-linked MC23E W truth results

The new analysis reads the complete validated Pythia, Herwig, and Sherpa
single-lepton MC23E fullsim ntuples and applies the selected muon parent,
including bLep WP85 and bHad WP77. It chooses the hadronic W from the after-FSR
W-daughter PDGs and requires both distinct selected HyPER W jets to be the
unique matched jets of those daughters for state `2W`. Known `0W`, `1W`, and
`2W` are separate from `unknown` role matching.

| Selected W-pair state | Pythia | Herwig | Sherpa |
|---|---:|---:|---:|
| `2W` | 66.80% | 57.02% | 65.78% |
| `1W` | 26.85% | 30.46% | 28.66% |
| `0W` | 4.49% | 10.46% | 5.23% |
| `unknown` | 1.86% | 2.06% | 0.33% |

The Herwig selected-pair state differs from Pythia by −9.79 pp in `2W`,
+3.62 pp in `1W`, +5.98 pp in `0W`, and +0.20 pp in `unknown`. Sherpa differs
by −1.03, +1.82, +0.74, and −1.53 pp respectively. This makes a direct M
source intervention worthwhile to evaluate, but the current results do not
measure its likelihood-bin or SFc influence. The historical `wprobe` scalar
uses a hadronic side inferred from match counts and disagrees with the direct
PDG-plus-six-role count in 135,872 Pythia, 52,614 Herwig, and 45,160 Sherpa
selected-parent events; the direct analysis does not use that scalar to
classify M.

Among exact-`2W` selected parents, the hard-W one-charm fraction is 48.22%
Pythia, 48.35% Herwig, and 50.46% Sherpa. At fixed `2W`, true `1c+1light`,
selected charm-leg pT/exclusive-PCBT cells with a rank-1 partner, the median
selected charm-daughter truth-label efficiency is about 99.5%; the median
Herwig-minus-Pythia and Sherpa-minus-Pythia differences are −0.02 pp and
+0.15 pp. This is a truth-label check for the selected charm daughter, not an
SFc tag-efficiency or likelihood-response measurement. The sparse
140–400 GeV loose-WP cells have low effective counts.

At fixed exact-`2W` and true `1c+1light`, the median Herwig-minus-Pythia
changes are +0.03 pp for pair any-SV and +0.34 pp for both-SV given any-SV.
The Sherpa medians are +0.88 pp and +0.23 pp. Cell tails are larger and include
low-effective-statistics bins; for 20–40 GeV / WP90, the any-SV changes are
+0.26 pp (Herwig) and −0.07 pp (Sherpa), and both-SV-given-any changes are
+0.19 pp and +0.71 pp. These are V source diagnostics, not fitted transfer
parameters.

The both-valid pair mass was compared in 0–2, 2–6, and 6–10 GeV bands. The
maintained fit merges these bands into one both-valid bin, so continuous
within-state S has no independent likelihood degree of freedom. At 20–40 GeV
/ WP90, both-valid effective counts are about 262, 101, and 11 for Pythia,
Herwig, and Sherpa. Sherpa has substantial signed-weight cancellation; all
weighted fractions retain `Sumw2`/effective-count context, and sparse tail
fractions are not promoted.

Validation found no non-finite weights or weight-square inconsistencies, no
role-vector length mismatch, no fit-SV-state / encoded-mass disagreement, and
no selected event beyond the fit's 26 GeV mSV edge. One Pythia event carried
the three-slot schema-3 all-unmatched sentinel; it remains `unknown`, not
physical `0W`. Full source tables, provenance, and plots are in
[`FINDINGS.md`](../continuation/ttbar_w/FINDINGS.md).

**Current W decision:** Keep fixed/shared `lcl`; do not promote M, C, V, or S.
The direct M difference is a concrete next fit-bin projection, while C is
compositionally near across generators and S has no continuous fit bin. No
standalone exact-fit counterfactual was run in this continuation.

## Final standalone likelihood and evidence status

- **Sherpa ttbar b-side:** corrected-C2 BNF3.
- **Herwig ttbar b-side:** full-process BNF2.
- **b reconstruction R / assignment A:** neither promoted; truth-stage
  attribution and data-constrainable likelihood directions are unavailable.
- **W reconstruction M / hard-W C:** keep fixed/shared `lcl`; M differs in
  selected MC source state but has no fit-bin/SFc projection yet, while true
  exact-2W hard-W charm composition is similar for Pythia and Herwig.
- **W conditional response S:** diagnostic only; no common conditional mode
  has been shown at fixed reconstruction, true flavour, and tag state; the
  current fit integrates the both-valid mass shape into one bin.
- **A90/X90:** AX0.
- **Zll:** GN2v01, normal-WP CvsLight children, HIER3 `65–0`; the staged-input
  source oracle identifies CvsLight child migration as the leading SFl-driving
  stage, but no additional HF population, CvsLight migration, or PCBT
  migration nuisance is promoted without lineage closure, hard-environment
  standardisation, and an exact portable likelihood candidate.

No b-side or W-side candidate passed the full exact-fit and portability gates.
The later Zll C+V and C-only exact candidates and their injection results are
documented above and were not promoted. Existing W response injections remain
evidence of numerical recoverability only. The common generator-independent
physical basis has not yet replaced the empirical BNF references or
fixed/shared `lcl` model.

## Reproducibility and remaining dependency

The symmetric Zll outputs are under `runs/` and logs under
`logs/cvmfs_fit_v2/`. Main machine-readable products are:

- `ZLL_SYMMETRIC_START_CLOSURE.csv`
- `ZLL_SYMMETRIC_START_SUMMARY.csv`
- `ZLL_START_STABILITY.csv`
- `ZLL_INPUT_LINEAGE_FINAL.csv`
- `ZLL_EFFECTIVE_STATISTICS.csv` and `ZLL_EFFECTIVE_STATISTICS_FIT_COMPOSITE.csv`
- `ZLL_NEGATIVE_WEIGHT_AUDIT.csv`
- `ZLL_SF_INFLUENCE_BY_CELL.csv` and `ZLL_SF_INFLUENCE_COORDINATES.csv`
- `ZLL_CAUSAL_ORACLE_DECOMPOSITION.csv` and `ZLL_CAUSAL_ORACLE_SF_BIAS.csv`
- Prior source-level diagnostics in
  `../2026-10-18-causal-likelihood-design/results/`, including the truth
  cross-check, heavy-flavour counterfactual, exclusive/cumulative PCBT audit,
  bLep reconstructed-pT stage table, W direction projections, and injection
  results.

Validation completed: six symmetric-start, five raw-endpoint, two C-only, and
three Zll injection fits, all with status 0/covQual 3; direct-truth
SFb/SFc cross-check; config equivalence; Powheg shard SumW/Sumw2 audit; exact
720-object fresh-versus-old Powheg split comparison; final result-table row,
provenance JSON, config, and ROOT-output checks; Python compilation for the
candidate runner; and `git diff --check`. The broad repository worktree was
already dirty before this campaign and remains user-owned; no unrelated
changes were staged, reset, or reverted.

The normal-WP Zll source projection used for the causal oracles is closed to
the 375 validated campaign shards and the staged fit inputs. The historical
full Sherpa/MadGraph Postprocess ROOT lineage remains unresolved outside that
projection; rebuild those files only if a future result depends on the
unprojected histograms or HIER3.

The next shared b/W prerequisite is a valid event-linked single-lepton ttbar
product: resolve the truth-match count/index inconsistency, then retain truth
b pT/eta, W-daughter identity/flavour, selected bLep and W indices, assignment
state, GN2/PCBT, SV state/mass, and the `m_lb`, `m_jj`, and classification
controls on the same event. Validate that product on the three audited
generator inputs before any full stage comparison or new causal likelihood
candidate. No duplicate production is warranted while this contract remains
unresolved.
