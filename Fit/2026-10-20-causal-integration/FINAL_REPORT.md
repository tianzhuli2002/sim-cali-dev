# Simultaneous calibration model decision — 20 October 2026

## 1. Recovered live state

I inspected the October campaign outputs before fitting. The completed exact
standalone Z response and the combined RooFit product-NLL products were reused.
The corrected C1/C4 combined points have now completed with healthy
status/Hesse/covQual 0/0/3. The two W-B TREx builds remain CPU-active in
systematics pruning and have not produced a usable RooFitResult.

The combined fits are exact RooFit product-NLL fits made from serialized TREx
workspaces, not a combined TREx configuration fit. Direct-truth errors are
combined independently in quadrature; paired fit/truth covariance is not
available.

## 2. Exact versus projected evidence inventory

| Candidate/test | Evidence class | Result |
|---|---|---|
| Herwig BNF3 baseline | EXACT | SFb 0.934, SFc 1.749, combined 1.402; status 0/covQual 3 |
| Free1c and R1c diagnostics | EXACT, BNF2 | SFc RMS 0.786 / 0.953; free1c max error ratio 1.82 and max |ρ| 0.85; R1c amplitude 1.075±0.010 |
| Corrected W-B all-file endpoints | SOURCE-LEVEL | 1,140 samples, five HistoFiles, zero missing endpoints, Down=Nominal, max discrepancy 3.8×10⁻¹⁶ |
| Corrected W-B likelihood projections | LINEARISED | Free α: SFc 0.580, combined 0.845, α=0.869±0.075; fixed α=1 and N(0,1) variants are also projections |
| Corrected W-B TREx candidate | EXACT pending | Active pruning jobs; no valid fit result yet |
| One-mode Z charm C×V candidate | EXACT | Powheg and MadGraph status 0/covQual 3; parent-preserving workspace validation passed |
| Combined stress matrix | EXACT | 25 canonical product-NLL points; corrected C1/C4 routes included; failed covariance points retained and labeled |
| AZS/AZC/AZSE nominal alternatives | EXACT, covariance failed | C0 split-model fits fail full Hesse/covQual; conditional profiles show curvature in the leading local-SFl mode at C0/AZS, C0/AZSE and C2/AZS, and in one local-SFc mode at C0/AZC |
| Z-only local-SFc control | EXACT topology-only diagnostic | C0/AZC status/Hesse/covQual 0/0/2 with finite local-SFc errors; not combined closure evidence |

The exact coordinate table is `combined/COMBINED_STRESS_MATRIX.csv`; grouped
fit-only and independent-error metrics are in
`combined/COMBINED_STRESS_SUMMARY.csv` and
`combined/COMBINED_STRESS_SUMMARY_EXACT.csv`.

## 3. Superseded and invalid results

The historical `tt_hw_sv` closure (SFc 1.743→0.565; combined 1.430→0.877) is
**INVALID/SUPERSEDED**. Its varied endpoints covered only the ttbar HistoFile
although each W-probe sample sums five HistoFiles; about 28% of the apparent
low-pT SFc shift was an endpoint-composition artifact. The history and failure
reason remain in `Fit/reference/current/`.

The first-pass C1/C4 product fits are also invalid. They fitted Pythia target
`obsData` with the Sherpa PDF while labeling the result Herwig. The corrected
C1/C4 fits use the Herwig nominal PDF and its matched Pythia-target `obsData`;
all six A0/AZ/AZS points pass status/Hesse/covQual 0/0/3. Old rows remain in
`combined/COMBINED_STRESS_MATRIX_INVALIDATED_DATA_ROUTE.csv` and are excluded
from the current matrix.

## 4. b-side model

**Decision:** Keep the established BNF3 + existing m_lb structure + bLep c/l
controls + AX0 model fixed. No standalone b-model scan was reopened.

**Observation:** The corrected combined C1/AZ fit has TT SFb independent-error
RMS 0.70, while its nominal Z block reaches 2.92. C4/AZ has Herwig TT SFb RMS
0.93 and Powheg Z SFb RMS 2.65. These show that shared SFb is not certified
under the combined generator stresses, but they do not identify a new b-side
template defect. Preserve the b response model and leave POI sharing open.

## 5. W/charm exact result

**Observation:** The corrected W-B construction passes the all-HistoFile
endpoint audit. Its strong Herwig closure is only `LINEARISED`: the free
projection gives SFc RMS 0.580, combined RMS 0.845 and α=0.869±0.075; fixed
α=1 gives SFc 0.563 and combined 0.852; the N(0,1)-constrained projection
gives α=0.864±0.075. These values are not exact TREx closure evidence.

The corrected exact W-B config is still in TREx systematics pruning with no
RooFitResult. Original and no-prune candidate jobs remain preserved and active.
The exact Herwig-only result is not needed to decide universality because the
source portability test already fails.

## 6. W composition–auxiliary portability

**Observation:** Herwig−Pythia one-charm selected-pair fractions shift by
−1.22, −0.89 and −0.88 percentage points in the three common-support groups;
Sherpa−Pythia shifts by +0.61, +1.28 and +1.51 points. The auxiliary response
ratio changes substantially, and its Herwig/Sherpa direction cosine is
−0.778 in one group. Profiling the Herwig composition direction on Sherpa gives
α=−1.753±0.216 and worsens SFc RMS 1.105→1.833.

**Interpretation:** A response/association/acceptance difference of the
*genuine W→c leg* is compatible with the changed selected one-charm W-pair
composition. The available tables do not uniquely separate reconstruction
acceptance, matching failure, label migration, jet replacement or fragmentation.

**Decision:** Free1c/R1c are diagnostics. Do not use one rigid Herwig-derived
composition-plus-SV/CvsLight nuisance across Herwig and Sherpa. No universal W
nuisance is selected, and W/Z coefficients are not correlated. The selected
W model is therefore “none” pending a source direction that passes portability;
the exact W-B job is preserved but does not block this decision.

## 7. W nuisance semantics

The source amplitude and the Herwig likelihood are compatible in the
linearised free projection (α=0.869±0.075 versus unit source displacement),
and the projection is identifiable at that level. The fixed-source and
Gaussian-constrained projections also close Herwig. None is an exact fit, and
none cures the generator portability failure. Do not promote W-B to a final
nuisance based on the projector alone.

## 8. Z charm-response exact result

The selected standalone mode is one Powheg-derived
`Zll_CharmCV_PowhegLogit`, Gaussian constrained at mean 0 and width 1. It
redistributes C-child×SV probabilities within each truth-charm×pT×PCBT parent.

| Stress | α ± error | SFl RMS, baseline→candidate | Independent fit+truth RMS | Worst fit-only pull | Max error ratio | max |ρ(α,SFl)| | Fit/covQual |
|---|---:|---:|---:|---:|---:|---:|---|
| Powheg | 1.0097±0.0862 | 2.878→0.462 | 0.389 | −0.937 | 1.148 | 0.477 | 0/3 |
| MadGraph | 0.3230±0.0810 | 0.916→0.991 | 0.802 | −1.753 | 1.143 | 0.479 | 0/3 |

Seven HistoFiles are covered with zero missing systematic histograms. The
serialized workspace parent audit covers 20 parents at five α values (200
checks); the maximum relative parent-sum deviation is 5.55×10⁻¹⁶. The MG
change is not significant in the independent-error metric.

## 9. Z response dimensionality

**Observation:** Linearised projections show charm normalisation alone leaves
Powheg SFl RMS about 2.16 versus 2.88 baseline; charm C-marginal and
conditional-SV alone are insufficient. One exact parent-preserving C×V mode
closes Powheg and preserves MG closure. A second common+difference mode has no
exact evidence of incremental value.

**Decision:** Keep one Z charm C×V mode. Do not add a second mode or substitute
an overall charm-rate shift.

## 10. Existing-systematic overlap and q/g composition

The exact Z candidate configs contain exactly the selected C×V `Systematic:`
block and no broader Z generator-response systematic. Classify the mode as
`ADDITIONAL` relative to those configs. No broad generator systematic is
active in the reference product-workspace tests. A later production config
that adds a broad Z generator variation requires an overlap/decomposition
audit before combining it with this mode.

The source-level common-composition counterfactual finds q/g matching removes
about 35–40% of the clean same-generator topology discrepancy, but only 8–15%
for the actual calibration pairing. **Interpretation:** q/g composition is a
contributor, not the dominant cause of the calibration mismatch. Do not split
SFq/SFg or reopen a broad q/g scan without a specific residual in the final
closure.

## 11. Combined stress matrix

Corrected C1/C4 are exact and healthy. The table gives independent fit+truth
error pull RMS by topology/flavour; it supplements the historical fit-error-only
RMS in the CSV.

| Stress/model | TT SFc | TT SFl | Z SFc | Z SFl | Status/covQual |
|---|---:|---:|---:|---:|---|
| C1/A0, Herwig + nominal Z | 1.22 | — | 1.50 | 0.57 | 0/3 |
| C1/AZ | 1.23 | — | 1.50 | 0.46 | 0/3 |
| C1/AZS | 1.20 | — | 1.29 | 0.50 | 0/3 |
| C3/A0, nominal TT + Powheg Z | 4.56 | 5.94 | 1.96 | 1.75 | 0/3 |
| C3/AZ | 3.93 | 6.86 | 1.29 | 0.94 | 0/3 |
| C3/AZS | 3.97 | 1.25 | 1.36 | 0.99 | 0/3 |
| C3/AZE, C×V+cEff | 1.74 | 6.71 | 1.73 | 0.97 | 0/3 |
| C4/A0, Herwig + Powheg Z | 3.95 | — | 2.15 | 2.26 | 0/3 |
| C4/AZ | 3.66 | — | 1.67 | 1.11 | 0/3 |
| C4/AZS | 3.53 | — | 1.65 | 1.08 | 0/3 |
| C5/AZ, nominal TT + MadGraph Z | 3.47 | 6.42 | 1.54 | 1.06 | 0/3 |
| C5/AZS | 3.52 | 1.07 | 1.66 | 1.11 | 0/3 |

A dash indicates that the direct-truth table has no coordinate for that
flavour/topology in this stress. Complete per-coordinate results and fit-only
pulls are in `combined/COMBINED_STRESS_MATRIX.csv`.

## 12. Cross-flavour bias and correlations

**Observation:** In C3/AZ, αZ=0.848±0.103; max |ρ(αZ,SFc)|=0.280 and
max |ρ(αZ,SFl)|=0.416. In C4/AZ, αZ=0.945±0.093 with corresponding
correlation maxima 0.218 and 0.388. Shared SFc–SFl correlation reaches 0.49 in
C3/AZ and 0.53 in C4/AZ. The Z nuisance is independently measurable, but
residual SF bias is transferred between topologies rather than removed.

The source-derived c-efficiency transfer (AZE) plus C×V has
αcEff=0.905±0.156 in C3 and reduces TT SFc RMS to 1.74, but leaves TT SFl RMS
6.71. The L1 light-transfer alternative is nearly degenerate with SFl
(|ρ|=0.962). The split-c/l AZCS fit reaches local |ρ(SFc,SFl)|=0.996 and
covQual 2.

The exact shared-factor Z C×V nuisance does not create excessive SF errors:
median ratios to A0 are near 1 and the C3 maximum is 1.12. In contrast, AZS
splitting creates worst TT error ratios of 20.7 in C3 and 37.2 in C5. No exact
W/Z cross-correlation exists because no W nuisance is selected or fit.

## 13. SFc universality

**Decision:** Do not claim shared SFc. Shared SFc has independent-error pull RMS
3.93 for TT in C3/AZ and 3.66 in C4/AZ. AZE improves the C3 TT charm pull but
causes a large shared-SFl residual. A topology-local Z SFc (`AZC`) fails full
nominal C0 covariance at strategy 1 and strategy 2. Its Z-only C0 control has
status/Hesse/covQual 0/0/2 and finite SFc errors, but this is not combined
closure evidence. The leading shared-SFc mode from C3/AZ (99.89%
`SFc_pcbt65_140_400`, σ=0.154) was profiled as local Z SFc in C0/AZC; at
±1σ, reoptimizing the other 985 parameters gives ΔNLL=0.579/0.566 and Migrad
status 0 with the 500k-call limit. The two profile points show curvature along
that mode but do not recover the full AZC covariance. Splitting both Z SFc/SFl
(AZCS) has covQual 2 and leaves Z SFc RMS 3.06 (Powheg) and 2.19 (MG). No
SFc architecture passes closure and full-covariance identification together.

## 14. SFl universality

**Decision:** Neither sharing nor splitting is approved. L0 shared SFl fails
C3/AZ (TT RMS 6.86). L1 is rejected because its transfer coefficient has
|ρ|=0.962 with SFl. L2 AZS closes the stressed Powheg/MG SFl blocks, but C0 and
C2 AZS fail Hesse/covariance; C0 also fails at strategy 2. Both earlier
alternate-start checks are invalid because `z_local_sfs` are RooCustomizer
variables outside `workspace.allVars()` and the Asimov reset missed them.
`set_reference`/`make_asimov` now reset and restore those local variables; an
AZS-local audit gives identical weights in all 156 Z Asimov bins at local SF
starts 1.00 and 1.15. The valid corrected C0/AZS alternate-start fit still
fails Hesse/covariance (0/300/0). A conditional profile of the largest-variance
local-SFl direction from the healthy C3/AZS covariance (99.997%
`Zll_SFl_pcbt65_20_40`, σ=0.380) fixes that coordinate at ±1σ in nominal C0
while profiling the other 985 parameters. Both Migrad fits converge and give
ΔNLL=0.559 and 0.534. The same mode gives ΔNLL=0.564/0.530 in C0/AZSE and
0.566/0.532 in good-Sherpa C2/AZS, also with Migrad status 0. These profiles
show curvature along the leading mode in those fits but do not validate the
full 20-coordinate local-SFl covariance. Worst TT SF error inflation reaches
20.7–37.2. AZSE (C×V+cEff plus local Z SFl) also fails nominal covariance at
strategies 1 and 2. Do not infer intrinsic topology non-universality from the
raw generator stress, and do not force sharing.

## 15. Final minimal architecture

**No complete simultaneous architecture is validated.** The retained pieces
are:

- b-side response model frozen at BNF3 + existing m_lb + bLep c/l controls + AX0;
- one parent-preserving Z charm C×V mode as a validated standalone component;
- no universal W nuisance;
- no approved shared/split SFb, SFc or SFl POI arrangement.

Do not run a real-data simultaneous calibration or claim SF universality from
these products.

## 16. Rejected alternatives

- Historical `tt_hw_sv`: invalid all-HistoFile endpoint coverage.
- Free1c/R1c: diagnostic fit freedom, not portable source nuisances.
- Rigid W composition+auxiliary tie: source-level sign/ratio portability fails.
- Charm normalization, C-only or conditional-SV-only Z changes: insufficient.
- Second Z C×V mode: no demonstrated need.
- AZE alone: improves SFc but leaves TT SFl RMS 6.71.
- AZS/AZSE/AZC: nominal covariance failure; AZS also has large worst-bin
  uncertainty inflation.
- AZCS: poor Z SFc closure, covQual 2 and near-unit local c–l correlation.
- AZL light transfer: nearly duplicate SFl (|ρ|=0.962).
- Independent SFq/SFg: not justified by the actual calibration pairing.

## 17. Remaining blocker

The exact candidate set shows no shared or topology-local SF architecture that
passes the joint generator stresses, nominal covariance and uncertainty gates.
The leading local-SFl and local-SFc directions both have regular conditional
profiles under nominal C0: their ±1σ ΔNLL values are 0.559/0.534 and
0.579/0.566, respectively, with Migrad status 0. The Z-only AZC fit has finite
local-SFc errors but only covQual 2. These results rule out a flat likelihood
along the two tested directions, but do not recover the full combined AZS/AZC
covariance; C0/AZSE and good-Sherpa C2 full covariance also remain unvalidated.
Additional conditional profiles show the leading local-SFl mode is curved in
C0/AZSE (ΔNLL=0.564/0.530) and good-Sherpa C2/AZS (0.566/0.532), both Migrad 0.
They reinforce that the leading direction is constrained but do not replace
the full 20-coordinate local-POI covariance. The minimum decisive next
calculation is the profiled local-POI covariance block, including cross terms,
for local-SF AZS/AZC/AZSE at C0 and good Sherpa C2, then repeat from a second
sensible start. This separates numerical conditioning from a genuinely
unidentifiable topology transfer using existing workspaces. Separately, shared
SFb shows stress transfer and no topology-local SFb fit has been run; if c/l
sharing is resolved, the minimal next b test is a Z-local-SFb split at
C0/C1/C4. No new samples are required.

The corrected W-B exact TREx builds remain active in pruning but do not block
this POI decision: their source direction already fails the cross-generator
portability gate.

## 18. Exact outputs and reproduction

- W candidate and endpoint audit: `w/HERWIG_W_CANDIDATE_SCOREBOARD.csv`,
  `w/results/WB_NEGATIVE_ENDPOINT_BIN_AUDIT.csv`,
  `w/W_COMPOSITION_SHAPE_PORTABILITY.csv`.
- Z exact validation and configs:
  `z/ZLL_EXACT_ONE_MODE_VALIDATION.csv`, `z/results/ZLL_EXACT_CHARM_CV_VALIDATION.csv`.
- Combined exact coordinates, summary, errors and correlations:
  `combined/COMBINED_STRESS_MATRIX.csv`,
  `combined/COMBINED_STRESS_SUMMARY.csv`,
  `combined/COMBINED_UNCERTAINTY_RATIOS_EXACT.csv`,
  `combined/COMBINED_CORRELATIONS.csv`,
  `combined/COMBINED_NUISANCES_EXACT.csv`.
- Invalid first-pass data route: `combined/INVALIDATED_DATA_ROUTE_RESULTS.md`.
- Corrected Asimov alternate-start and exact local-SFl profile:
  `combined/roo_joint_azs_nominal_altstart_reference_data_v2/`,
  `combined/AZS_LOCAL_ASIMOV_START_AUDIT.log` and
  `combined/NOMINAL_LOCAL_SF_PROFILE/` (including the retained 200k-call
  failure and the converged 500k-call SFc profile). The Z-only SFc control is
  `combined/roo_joint_z_only_local_sf_controls/`.
- Added conditional profiles: C0/AZSE and C2/AZS outputs are in
  `combined/NOMINAL_LOCAL_SF_PROFILE/C0_AZSE_PROFILE/` and
  `combined/NOMINAL_LOCAL_SF_PROFILE/C2_AZS_PROFILE/`.
- Decision plots: `plots/combined_sharedSF_A0_vs_AZ_heatmap.png`,
  `plots/zll_exact_charmCV_closure.png`,
  `plots/w_composition_aux_portability.png`.

From `Fit/` after `source setup.sh`, the corrected C1/C4 product fits were run
with:

```bash
python 2026-10-20-causal-integration/combined/roo_joint_exact_stress.py \
  --scenarios C1,C4 --architectures A0,AZ,AZS \
  --output-dir 2026-10-20-causal-integration/combined/roo_joint_tt_model_routing_corrected
python 2026-10-20-causal-integration/combined/summarize_exact_product_results.py
python 2026-10-20-causal-integration/combined/profile_nominal_local_sf_mode.py
python 2026-10-20-causal-integration/combined/profile_nominal_local_sf_mode.py \
  --architecture AZC --max-function-calls 500000 \
  --output-dir 2026-10-20-causal-integration/combined/NOMINAL_LOCAL_SF_PROFILE/C0_AZC_PROFILE_500K
python 2026-10-20-causal-integration/combined/profile_nominal_local_sf_mode.py \
  --architecture AZSE --scenario C0 --max-function-calls 500000 \
  --output-dir 2026-10-20-causal-integration/combined/NOMINAL_LOCAL_SF_PROFILE/C0_AZSE_PROFILE
python 2026-10-20-causal-integration/combined/profile_nominal_local_sf_mode.py \
  --architecture AZS --scenario C2 --max-function-calls 500000 \
  --output-dir 2026-10-20-causal-integration/combined/NOMINAL_LOCAL_SF_PROFILE/C2_AZS_PROFILE
python 2026-10-20-causal-integration/combined/roo_joint_exact_stress.py \
  --scenarios C0 --architectures AZC --fit-topology zll \
  --output-dir 2026-10-20-causal-integration/combined/roo_joint_z_only_local_sf_controls
```

The exact one-mode Z configs and outputs are in
`z/results/ZLL_EXACT_ONE_MODE_VALIDATION.csv`. Their historical fit commands,
run from `Fit/` after `source setup.sh`, were:

```bash
./trex-fit.sh /data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit/exact_powheg_rate_linear_root637_copy2/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_powheg_cvslall_hier3_sf65_start_1p0.config f
./trex-fit.sh /data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit/exact_madgraph_rate_linear_root637_copy2/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0.config f
```

Those configs point at existing campaign outputs; do not rerun them in place.
Create copied configs with new output roots for a reproduction. The W-B fit
configs and active logs are listed in `w/HERWIG_W_CANDIDATE_SCOREBOARD.csv`;
both jobs remain in TREx pruning and were not relaunched. The product-fit
script writes ROOT results with `RECREATE`, so use a new `--output-dir` for any
reproduction instead of a preserved campaign output directory. No real-data
production fit was run.
