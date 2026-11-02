# Final simultaneous calibration validation

**Decision: blocked at input Gate A; not ready for data fitting.** The available Z split inputs demonstrate exact conditional closure and statistically small signed-weight fluctuations, but the strict MG-yield/Sherpa-shape mapper refuses a negative source bin, the existing mapped file is stale, and the configured raw HIER3 source bundle is missing. I did not clip bins, publish a modified ROOT file, or launch an exact combined fit on these inputs.

This report separates evidence from interpretation. The final nominal combined likelihood, its information decomposition, and its forward generator variations have not been validated. Earlier standalone and projector results remain useful mechanism evidence only.

## 1. Live repository and input state

**Observation.** The audit used branch `refactor/p2-full-architecture` at `fcfc009defc73df2b805d4967b76243665acec38`. The worktree already contained extensive modifications and untracked campaign products; they were preserved. This is an audited source state, not a clean frozen commit.

The current 16_10 split files are present:

```text
/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt/Zll_Z_jets_Sherpa_run3.root
/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt/Zll_Z_jets_MadGraph_run3.root
```

There is also a configured-path mismatch: `postprocess_16_10.yml` declares `/home/leet/FF/sim_cali_postprocess_16_10`, where the Sherpa split exists but the MG split does not. The Sherpa file is byte-identical to the `/data` copy (SHA256 `554d9fde663c70334b48655b6a89e0890ed850827e10e47a24baed9422526328`). Validation used the explicit `/data` pair above; the configuration was not silently redirected.

The Sherpa and MG fit-object sets each contain 1,520 histograms with matching 384-parent identities. The Sherpa file contains the configured HIER3 split children. However, `Postprocess/configs/postprocess_16_10.yml` points those children to:

```text
Fit/2026-10-07-fit-convergence/zll/joint65/templates/source_projected/
```

That directory is absent. All eight exact configured source names are absent from the searched `/home/leet/FF` and `/data/leet/FFTutorial` trees. The HIER3 children present in the split ROOT close internally to the WP65 parent in content and SumW2, but their raw compact-source provenance cannot be checked.

The missing names are `Zll_Z_jets_Sherpa_JOINT65.root`, `Zll_Z_jets_MadGraph_JOINT65.root`, `Zll_VBS_JOINT65.root`, `Zll_W_jets_Sherpa_JOINT65.root`, `Zll_ttbar_JOINT65.root`, `Zll_ZZ_JOINT65.root`, `Zll_WZ_JOINT65.root`, and `Zll_single_top_JOINT65.root`.

The `/data` 16_10 mapped path is a symlink to the 1_10 product:

```text
/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt/Zll_Z_jets_SherpaShape_MadGraphYield_run3.root
  -> /data/leet/FFTutorial/sim_cali_postprocess_1_10/splitByPt/Zll_Z_jets_SherpaShape_MadGraphYield_run3.root
```

It has 1,856 fitted objects, versus 1,520 in each 16_10 source: 240 expected paths are missing, 576 are extra, and HIER3 paths are absent. Its parent/object sets do not establish validity for the current input. A fresh mapping attempt created no output.

## 2. Reused prior physics results

The ttbar central candidate remains the previously tested BNF3 structure with the existing `m_lb` split, A90/X90 complement and AX0, bLep controls, and per-W-pT `Norm_W_lcl`. The earlier simultaneous-response investigation found no portable universal W-response nuisance; Herwig and corrected Sherpa remain modelling alternatives. The standalone approximate BNF3 closure scores were Herwig RMSb/RMSc = 0.915/1.745 and corrected Sherpa = 1.106/1.105. See [`2026-10-22-ttbar-final-factorised-response/FINAL_REPORT.md`](../2026-10-22-ttbar-final-factorised-response/FINAL_REPORT.md).

The prior exact AZBG and standalone Z studies are reused as mechanism evidence. They do not test this requested final all-SF-floating likelihood with MG+Pythia parent yields and Sherpa conditional shapes. The earlier Z nuisance studies used different source ownership and/or fixed SFb/SFc. In particular, prior evidence for C×V and BottomCV65 does not establish their final simultaneous identifiability or overlap with generator alternatives. See [`2026-10-22-final-mcmc-closure/FINAL_REPORT.md`](../2026-10-22-final-mcmc-closure/FINAL_REPORT.md).

## 3. Negative Z-template diagnosis

**Observation.** The current Sherpa split contains 338 negative-bin occurrences in the fitted Z signal histograms: 337 standard score/raw/inclusive children and one HIER3 child. Of these, 290 have SV lower edges at or above 3,000 MeV. There are no negative flow bins. Every negative source bin is below 2σ in magnitude; the largest source |N/σ| is 1.967. The rows, including file, sample, truth flavour, pT, PCBT, score/HIER3 state, histogram, bin bounds, content, SumW2-derived error, parent integral, and parent fraction, are in [`input_validation/NEGATIVE_Z_TEMPLATE_BINS.csv`](input_validation/NEGATIVE_Z_TEMPLATE_BINS.csv).

For five representative standard histograms, direct projection from the raw compact Sherpa source agrees with the saved 16_10 split in every bin's SumW and SumW2. This establishes that the sampled standard negatives are already present before Postprocess projection. The single HIER3 negative cannot be traced because its configured raw source file is missing. The mapping formula uses a positive parent scale, so it preserves the sign; this is not a mapping-created negative.

The exact strict-mapper error is:

```text
/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt/Zll_Z_jets_Sherpa_run3.root:
pTSplits/Zll_basic_final_GN2Flip_passPCBTWP65_c/
jet1_SV_mass_pt20to40_Zll_basic_final_GN2Flip_passPCBTWP65_c:
invalid/negative bin 16, value=-0.38775755013365126, error=0.38775755013365126
```

The mapper-derived error scaling predicts four negative bins above 2σ and two above 2.5σ, with none above 3σ. The largest predicted mapped significance is 2.574σ in a PCBT70 charm score child at pT 100–150 GeV, in the 4,250–4,500 MeV bin. These are calculated expected values only; no mapped file was written.

**Interpretation.** The observed standard-template issue is compatible with finite signed-weight MC fluctuations, concentrated in the high-SV tail, rather than a negative physical conditional probability. However, the mapped error prescription makes some sparse bins more significant, and one common parent binning would have to satisfy every conditional child.

**Decision.** No `max(N,0)` clipping or production rebin was applied. The diagnostic [`input_validation/Z_TAIL_MERGE_SCAN.csv`](input_validation/Z_TAIL_MERGE_SCAN.csv), generated by [`input_validation/scan_z_tail_merge.py`](input_validation/scan_z_tail_merge.py), searches for the finest contiguous partition that makes every signal child non-negative while sharing edges within each parent/axis group. It finds that 112 of 384 standard parent groups need merging and one of 16 HIER3 groups needs merging. The hardest standard case is GN2Flip PCBT65 light, pT 20–40: it retains only 8 of 25 bins, including merges `[250,3000)` and `[3250,5250)` MeV. The HIER3 GN2v01 PCBT65 light, pT 40–60 case requires `[0,6000)` MeV to merge. Those are not tail-only changes. This signal-only scan also does not establish matching rebinning of data, backgrounds, or every systematic endpoint. A production bin map is therefore not approved.

The input inventory separately records 43 negative-total histogram occurrences among other non-data Run-3 Z samples, primarily sparse W+jets templates. They were not modified or hidden and require inclusion in a full channel-level binning and prediction check.

## 4. Z source-ownership contract

**Observation.** The canonical settings parser requires `zll_yields` and `zll_templates` together, requires `zll_nominal` to equal the template source, and creates the explicit mapped-template source stem. Z truth/yield helpers resolve through the yield owner. This is implemented in `Fit/src/config_tools/arguments_utils.py` and `Fit/src/config_tools/samples_utils.py` and documented in [`SETTINGS.md`](../SETTINGS.md).

**Intended model.** For each flavour × pT × PCBT parent,

```text
N_mapped(x) = N_MG+Pythia(parent) × P_Sherpa(x | parent)
epsilon_central = epsilon_MG+Pythia
```

Thus Sherpa changes only conditional auxiliary shapes and cannot silently redefine the PCBT efficiency denominator. The code-level ownership contract is present. The mapped-file assertion cannot be declared passed because the strict mapper rejected a source bin before atomic output, and the older mapped ROOT is stale.

## 5. Input and regression gates

[`input_validation/Z_CONDITIONAL_CHILD_VALIDATION.csv`](input_validation/Z_CONDITIONAL_CHILD_VALIDATION.csv) passes 400/400 conditional-parent checks in SumW and 400/400 in SumW2 at floating-point tolerance. [`input_validation/HIER3_PARENT_VALIDATION.csv`](input_validation/HIER3_PARENT_VALIDATION.csv) passes 12/12 internal labelled parent closures but records missing raw-source provenance. [`input_validation/Z_MAPPING_PARENT_VALIDATION.csv`](input_validation/Z_MAPPING_PARENT_VALIDATION.csv) compares against the stale mapped product and therefore fails current mapped-parent closure for all 384 parents. The fit-object-set mismatch is in [`input_validation/Z_MAPPING_OBJECT_SET_VALIDATION.csv`](input_validation/Z_MAPPING_OBJECT_SET_VALIDATION.csv).

The broad refactor regression record contains 301 tests, 14 errors and no assertion failures. [`validation/config_refactor/REGRESSION_CLASSIFICATION.csv`](../validation/config_refactor/REGRESSION_CLASSIFICATION.csv) classifies two errors as external dataset-inventory mismatches and 12 as stale historical/synthetic fixtures. No active production-code regression is established by those 14 test errors. Separately, the maintained `postprocess.yml` input smoke against its older output ROOT fails because required score-child histograms are absent there; this confirms that output directory is stale for the maintained projection contract.

[`input_validation/SYSTEMATIC_ENDPOINT_VALIDATION.csv`](input_validation/SYSTEMATIC_ENDPOINT_VALIDATION.csv) records the checks that remain blocked: completeness across contributing HistoFiles, Up/Nom/Down endpoint coverage, and parent conservation after `MCstatThreshold=0.02` and `SystPruning=0.005`. These are not claimed to pass.

## 6. Canonical model state

The current [`settings_combined.ini`](../settings_combined.ini) is not the requested frozen candidate: it points to postprocess root `30_7`, uses Sherpa for both Z yields and templates, sets `light_65=inherit`, and does not encode the retained C×V/BottomCV65 responses. It does float b/c/l, but that alone does not make it the final model. No replacement combined setting or resolved-model artifact was frozen because Gate A failed.

The intended candidate, once its inputs pass, remains:

- ttbar Powheg+Pythia nominal with BNF3, `m_lb`, A90/X90 + AX0, the validated bLep controls, and `Norm_W_lcl`;
- Z MG+Pythia parent yields/efficiencies with Sherpa conditional shapes, the existing charm C×V and BottomCV65 responses, and `light_65=constrain`, `light_65_sigma=0.20`;
- simultaneously floated `SFb`, `SFc`, and `SFl` on the common 20–40, 40–60, 60–140, 140–400 GeV grid.

This is the task-defined candidate, not a validated or frozen likelihood. No additional W-response or AZT/topology-transfer freedom is introduced.

## 7. Nominal simultaneous fit and information analysis

**Status: not run.** The final nominal all-SF Asimov was not built or fitted. Consequently there are no final truth/fit/error/pull rows, SF pull RMS values, fit/Hesse/covQual results, parameter-bound checks, covariance eigenvalues, SF or nuisance correlation matrices, or weak eigenmodes. No statement that the combined model self-closes or is identifiable is supported by this campaign.

The topology Fisher decomposition was also not run. We cannot quantify which topology primarily measures each SF, how much Zll reduces a ttbar c/light degeneracy, whether any SFl coordinate is data-dominated, or the information fraction supplied by the prior. The 20% SFl65 choice is retained as the specified candidate only; its posterior/prior ratio is unknown in the final model.

## 8. Auxiliary nuisances and local charm coordinate

The all-SF final model has not revalidated C×V or BottomCV65. Their final postfit errors, pulls, correlations with SFb/SFc/SFl, eigenmode contribution, error inflation, and overlap with alternative generators are unavailable. The prior standalone Z results use a different test setup and cannot answer these questions.

`SFc_pcbt65_60_140` remains unresolved in the requested model. Previous standalone fits showed an anomaly and motivated BottomCV65, with a b-dominated conditional-SV component in the earlier source decomposition. No final all-SF decomposition by topology, sample, child, HIER3 state, PASS/FAIL, or MC-stat source was run, so that earlier interpretation is not promoted to a final-model causal conclusion.

## 9. Generator modelling and uncertainty prescription

No final forward fit was run for Pythia-central → Herwig or Pythia-central → corrected Sherpa. The corrected-Sherpa source must retain the validated SL Sherpa plus fixed Pythia DL routing. There are no forward ΔSF vectors, likelihood-metric cosines, nuisance-span projections, or generator covariance products from this campaign.

The Z yield and conditional-shape alternatives are conceptually distinct under the ownership contract, but neither was fit around a valid hybrid central ROOT. Their SF shifts and overlap with C×V/BottomCV65 are unknown. Once Gate A passes, preserve named correlated vectors for `ttbar_Herwig`, `ttbar_Sherpa`, `Z_yield_<alternative>`, and `Z_shape_<alternative>`. Do not convert coordinates into independent errors. Form each covariance contribution as `Delta_g Delta_g^T`; defer any eigen-compression until the complete set exists. No new topology-transfer nuisance is justified by the present blocked final model.

## 10. Toys and readiness

No toys were run because the central model and endpoint set are not frozen. The required final model is **not ready for data fitting**. No safe numerical workaround exists in this state: clipping would change the conditional distributions, the diagnostic merge scan includes broad non-tail merges and is not common across all HistoFiles/endpoints, and the raw HIER3 provenance needed to validate those categories is absent.

**Single active blocker.** There is no provenance-complete, production-valid MG-yield/Sherpa-shape Z input bundle. The smallest concrete unblock is to restore or regenerate the eight configured HIER3 `*_JOINT65.root` sources from the approved compact input with provenance, then produce an explicitly parent-preserving reprocessed Z bundle whose shared binning is validated across signal, data, backgrounds, and all systematic endpoints. The strict mapping, full parent table, endpoint coverage, and post-pruning conservation checks must then pass before the exact combined fit.

## 11. Reproduction and validation

The input validation was run in the configured Fit environment:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python3 2026-10-22-final-simultaneous-validation/input_validation/validate_z_mapping_inputs.py \
  --postprocess-root /data/leet/FFTutorial/sim_cali_postprocess_16_10 \
  --output-dir 2026-10-22-final-simultaneous-validation/input_validation
python3 2026-10-22-final-simultaneous-validation/input_validation/scan_z_tail_merge.py
```

The first command reports 1,520/1,520 template/yield histograms, matching parent identities, 5/5 representative source traces, 400/400 child SumW and SumW2 closures, 43 other-sample negative-total occurrences, and 12/12 internal HIER3 closures with unavailable provenance. The diagnostic merge scan finds 113 of 400 parent/axis groups need merges, including one HIER3 group; it changes no ROOT inputs.

Focused checks passed:

```text
tests/test_mapped_templates.py: 7 tests passed
tests/test_canonical_configuration.py: 16 tests passed
py_compile: passed for mapped_templates.py, its focused test, and all three campaign validation scripts
```

The strict mapping attempt is expected to fail at the exact negative-bin error quoted above; it left no output file. `git diff --check` is recorded in the continuation status after report creation.
