# Full-stat merged-parent validation checkpoint

## Exact command

From `/home/leet/FF/sim_cali_test`:

```bash
source Postprocess/hadd_setup.sh
PYTHONPATH=Postprocess:Fit/src:${PYTHONPATH:-} \
python3 Postprocess/diagnostics/muon_tag_side_2_10/validate_merged.py \
  --input-root /home/leet/FF/campaign_outputs/sim_cali_postprocess_tagSide_2_10/all \
  --prior-root /data/leet/FFTutorial/sim_cali_postprocess_1_10/all \
  --config /data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/config/TtbarSingleLeptonCalibration.yml \
  --output Postprocess/diagnostics/muon_tag_side_2_10/execution/MERGED_SIGNAL_VALIDATION.csv
```

The staged input directory contains the completed Sherpa, Powheg+Pythia and Powheg+Herwig Run-3 merged parents. No merge or FastFrames command is part of this validation. The reference inputs are the exact existing 1_10 merged files; the config is the frozen tag-side FastFrames schema.

## Expected result

The validator checks all eight pre-tag parents and all 24 current-selected sparse families, including contents, SumW2, entries and flows. It also checks the new pre-tag projection against its current 85/77 parent and the exact prior 1_10 selected parent.

## Pass criteria

All three merged ROOT files open without zombie/recovered state, every exact parent schema and axis passes, all sparse-cell content/error/flow comparisons close within the validator tolerance, and each current selection has nonzero support. Only after this pass may the exact `/data/.../all` PP and PH filenames be linked to the staged files and the full-stat tag-selection scan begin.

## Failure criteria

Any missing file/parent, schema mismatch, non-finite cell, unsupported rank, or closure mismatch stops the tag-side interpretation. Preserve all merged and shard files; inspect the exact sample/parent/cell context. Do not rerun FastFrames or blindly repeat `hadd`.
