# Tag-side full-stat quota recovery status

## Recovery result

The original cluster `3246647` marked 450 jobs complete despite 218 invalid
ROOT files (209 zero-byte and nine recovered). Those 218 stale success markers
were preserved under `/tmp/tagSide_2_10_stale_markers_3246647`; the failed
payload archive remains at `/tmp/tagSide_2_10_prequota_data_3246647`.

The retry queue was frozen in `FULLSTAT_RETRY_SHARDS.csv`. A one-shard test
(`Z_jets_Sherpa_2022`, shard 0) passed all eight required parent checks before
the other 217 retries were submitted as Condor cluster `3248496`. The 12
temporarily held jobs were released. All 218 recovered files now pass the
ROOT and parent validator: 218 shards, 1,744 required parent objects, zero
failures. `FULLSTAT_BACKGROUND_DATA_SHARDS.csv` combines those results with
the 232 previously passing shards whose `/data` payloads passed checksum
comparison after staging. The combined gate contains all 450 expected shards
and 3,240 required parent rows, all `PASS`.

## Current logical input path and storage

The configured input remains:

```text
/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat/
```

It resolves through `/home/leet/FF/tagSide_2_10_background_data_jobs/fullstat_stage`
to `/tmp/tagSide_fullstat_stage_recovered_3246647`. That overlay contains 502
symlinks to checksum-verified files in `/data/.../fullstat_valid_3246647` and
218 validated retry ROOT files on local scratch. The original full-stat input
names and the `ROOT_DIR` seen by Postprocess are unchanged. Keep this local
scratch overlay until the configured full-stat merge has finished. A new
session must recreate it from the preserved data payloads and retry archive
before using the logical path.

The initial `/data` attempt to duplicate the 14 GB tag-side Postprocess tree
hit `EDQUOT` after about 4.8 GB. It was not published or linked into the
configured path. The incomplete copy is preserved at
`/tmp/tagSide_postprocess_data_stage_partial_3246647`; the configured
Postprocess path still resolves to the original verified home tree.

## Downstream Postprocess output

The full-stat pre-tag shard gate passes. Because `/data` and `/home` both
reached user quota during the copy attempts, derive the new merged and split
ROOT files on local scratch with `--local`, using
`postprocess_fullstat_local.yml`. Its only change from the maintained
`postprocess_fullstat.yml` is `output_root: /tmp/tag_side_postprocess_fullstat_3246647`.
The exact merge map, input families, pT scheme and T0/T1/T2 definitions remain
unchanged. The execution checkpoint is
`TAG_SIDE_LOCAL_POSTPROCESS_CHECKPOINT.md`.

Do not rerun FastFrames or use the old failed payloads. Do not alter sample
composition, physics selections, binning or fit support.
