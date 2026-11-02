# Tag-side Postprocess output storage migration checkpoint

## Purpose

The configured `/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10` path
currently resolves through a symlink to a roughly 15 GB Postprocess tree on
`/home`. Full-stat background/data merges and split templates will add large
ROOT outputs. Put the maintained output tree on `/data` before those writes,
while preserving the current tree for rollback.

## Exact source and destination

Source: `/home/leet/FF/campaign_outputs/sim_cali_postprocess_tagSide_2_10/`

Configured path: `/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10`

Copy destination before publication:
`/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10_data_stage_3246647/`

The copy dereferences existing in-tree signal symlinks so the published
`all/` directory is self-contained. Small symlinks outside the source tree are
not followed.

## Exact copy and verification

```bash
rsync -aL --info=progress2 \
  /home/leet/FF/campaign_outputs/sim_cali_postprocess_tagSide_2_10/ \
  /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10_data_stage_3246647/
rsync -acnL --delete --itemize-changes \
  /home/leet/FF/campaign_outputs/sim_cali_postprocess_tagSide_2_10/ \
  /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10_data_stage_3246647/
```

Require an empty checksum dry-run diff and identical dereferenced file
inventory before changing either configured path. If verification fails, keep
the original paths intact and stop.

## Publication and pass criteria

Preserve the current `/data` symlink and the original home directory, rename
the verified data staging directory to the configured `/data` path, then make
the home output path a symlink to that same data directory. Verify both paths
resolve to the data directory and compare the published ROOT files by
checksum. Postprocess settings stay unchanged; subsequent merge and
`make-inputs` commands write to `/data`.

Do not publish a partial copy or remove the preserved rollback tree. The
migration passes only when source and published inventories, sizes, and
checksums agree and both configured paths resolve to the published tree.

## Attempt result

The dereferenced copy hit the `/data` user quota after about 4.8 GB with
`EDQUOT`; no path was swapped. The home source and configured symlink remain
intact. The incomplete staging copy is being preserved under
`/tmp/tagSide_postprocess_data_stage_partial_3246647`. Do not retry the full
copy under this quota state; run remaining tag-side processing against the
existing configured path after validating available headroom.
