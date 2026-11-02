# Tag-side full-stat merge and input checkpoint

## Physics scope

Derive T0 (`85/77`), T1 (`77/77`) and T2 (`85/70`) from the single validated
Run-3 pre-tag parent production. Do not rerun FastFrames or introduce any
other selection. The source analysis selected these two candidates and the
background/data shard production completed under Condor.

## Storage and exact inputs

The original `/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10` path
resolves to the existing shared home tree. A verified copy of that 14 GB tree
could not be placed on `/data`: the target hit `EDQUOT` after about 4.8 GB.
The original tree remains unchanged and the partial copy is preserved at
`/tmp/tagSide_postprocess_data_stage_partial_3246647`.

Use local scratch for the new merged and split ROOT outputs because `/tmp` has
ample space and `--local` keeps `hadd` on this host. Inputs remain at
`/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat/`
(the configured full-stat path, with the staged overlay). The output root is
`/tmp/tag_side_postprocess_fullstat_3246647/`.

## Exact configuration and commands

Create `postprocess_fullstat_local.yml` by copying
`postprocess_fullstat.yml` and changing only `output_root` to
`/tmp/tag_side_postprocess_fullstat_3246647`. Keep the exact configured merge
map, common pT edges, three selection definitions, and pre-tag parents.

After the shard validator reports all 450 background/data shards passing, run
from the repository root after `source Fit/setup.sh`:

```bash
python3 Postprocess/runPostprocessing.py merge ttbar \
  --config Postprocess/diagnostics/muon_tag_side_2_10/postprocess_fullstat_local.yml \
  --resume --local
python3 Postprocess/runPostprocessing.py make-inputs ttbar \
  --config Postprocess/diagnostics/muon_tag_side_2_10/postprocess_fullstat_local.yml \
  --resume --workers 4 --validation full
python3 Postprocess/runPostprocessing.py check ttbar --stage inputs \
  --config Postprocess/diagnostics/muon_tag_side_2_10/postprocess_fullstat_local.yml \
  --workers 4
```

## Acceptance and stop conditions

Require the full shard schema/content gate; all configured merged parents must
open as healthy ROOT files; full input closure must pass; the 85/77 projection
must reproduce the old selected population; and T0/T1/T2 must have finite,
nonzero fit support under the unchanged common support policy. Stop if any
input family is missing, any ROOT file is invalid, closure fails, or the local
scratch output cannot be read back. Do not omit samples or alter selection,
binning, or support to make the candidate fit.

These `/tmp` ROOT outputs are execution scratch for the matched fits. Keep the
fit settings, metrics, audits, and final decisions in the campaign files.
