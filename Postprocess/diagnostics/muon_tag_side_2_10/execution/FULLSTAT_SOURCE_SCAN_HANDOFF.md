# Frozen full-stat tag-source scan handoff

TASK_ID=TAGSIDE_FULLSTAT_SOURCE_SCAN
HEAD=ee89e95379bfc23b41bc7a1834a1e46db77c6ddf
CODE=Postprocess/diagnostics/muon_tag_side_2_10/scan_tag_side.py
DIRTY_DEPENDENCIES=selection_catalogue.py,Postprocess/muon_tag_side.py,FastFramesConfig/TtbarSingleLeptonCalibration.yml; exact schemas/choices validated by CODE_STRUCTURE_AUDIT
INPUTS=three exact full-stat merged signal paths in SOURCE_SCAN_CONTRACT.md
OUTPUT=Postprocess/diagnostics/muon_tag_side_2_10
MODEL_ROUTE=current-model mechanical fallback; Luna/thread creation unavailable

Execute only after all 270 structural/prior-selected checks and the three merged 85/77 closure checks pass. No change to cuts, sample choices, ranks, pT, truth definitions or candidate freeze is authorised during execution. The source selections are T0–T5 plus exhaustive shells and the explicit valid-rank pre-tag reference.

```bash
PYTHONPATH=.:Postprocess:Fit/src:$PYTHONPATH PYTHONDONTWRITEBYTECODE=1 \
python3 Postprocess/diagnostics/muon_tag_side_2_10/scan_tag_side.py \
 --sherpa /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Sherpa_run3.root \
 --pp /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_run3.root \
 --ph /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Herwig_run3.root \
 --output Postprocess/diagnostics/muon_tag_side_2_10
```

Expected: TAG_SELECTION_SCAN, TRUTH_COMPOSITION, PROBE_POPULATION, TRANSFER, RECO_QUALITY, ASSIGNED_TAG_FLAVOUR, DIRECT_EFFICIENCY, CONDITIONAL_TRUTH_SF, INPUT_AUDIT, EXCLUDED_ACCOUNTING CSVs and an UNRESOLVED decision stub. The scan must retain signed contents and exact shell/content/SumW2/reconstruction marginal closure. Both-probe pooled uncertainties preserve same-event multiplicity/covariance. Conditional SF changes include nested-selection covariance, errors and source z; T0 identities are exactly zero-error, with undefined z when variance is zero. Acceptance transfers are ratios of selection efficiencies relative T0, separate from absolute generator yield transfers.

Supported rows must be finite/nontrivial. Missing/malformed inputs, unknown categorical values, negative propagated variance beyond roundoff, or failed exact closure stop the source branch. No retry with different thresholds or zero/unity substitutions. Report actual source support to the main task for scientific interpretation. Never select physics candidates automatically, and never launch backgrounds/data from this handoff.
