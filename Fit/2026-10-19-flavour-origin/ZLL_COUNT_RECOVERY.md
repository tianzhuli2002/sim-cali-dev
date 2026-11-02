# Zll count-parent recovery

## Input audit

The three existing weighted Run-3 Zll parents are reused from
`/data/leet/FF/campaign_outputs/topology_qg_17_10/histograms/`. The expected
unweighted count parents were not present as merged ROOT files. The exact
count-shard inventory under the old campaign's `histograms_unweighted/` was:

| Generator | Existing count shards | Missing |
|---|---:|---:|
| Powheg+Pythia8 | 200/200 | none |
| Sherpa | 181/200 | 10, 17, 19, 43, 47, 87, 89, 98, 110, 130, 137, 155, 173, 174, 176, 178, 181, 194, 199 |
| MadGraph+Pythia8 | 200/200 | none |

The old campaign's weighted files and valid count shards were left untouched.
The 19 missing Sherpa unit-weight histogram shards were rerun with the same
`ZllQGTruthSummaryCounts.yml`, input filelist, sumweights metadata, cross
sections, 200-way job splitting, and exact job indices. Their outputs are
isolated under:

```text
/data/leet/FF/campaign_outputs/flavour_origin_19_10/zll_count_recovery/shards/
```

The submitted job set is Condor cluster `3806442`; submission metadata and
SHA-256 digests of the three input metadata files are recorded in
`ZLL_COUNT_RECOVERY_SUBMISSION.csv`. The generated submit directory is
`/home/leet/FF/fastframes/python/BatchSubmission_1792410937/`; only the 19
`RECOVERY_REQUIRED` entries from `ZLL_COUNT_RECOVERY_SHARDS.csv` were retained
in its `inputSamples.txt` before submission.

After those jobs completed, a per-index comparison against the 200 retained
weighted Sherpa shards found one additional count defect: Sherpa index 45 had
1,727,612 count entries versus 1,760,898 in its weighted counterpart, a
shortfall of 33,286. All other Sherpa shards and all Powheg/MadGraph shards
matched their weighted shard entries exactly. Index 45 was regenerated
into the same isolated recovery directory by Condor cluster `3806531`; its
one-job `inputSamples.txt` contains only `Zll_QG_Sherpa 200 45`. Both
submissions and the three input metadata digests are recorded in
`ZLL_COUNT_RECOVERY_SUBMISSION.csv`.
The repair exited with Condor status 4 / exit code 0, and the replacement
contains exactly 1,760,898 entries.

The recovery was prepared and submitted with:

```bash
python3 Fit/2026-10-19-flavour-origin/tools/prepare_zll_count_recovery.py
# Include the known Sherpa index-45 count/weighted entry mismatch.
python3 Fit/2026-10-19-flavour-origin/tools/prepare_zll_count_recovery.py --extra-sherpa-index 45
python3 /home/leet/FF/fastframes/python/batch_submit.py \
  --config /home/leet/FF/sim_cali_test/Fit/2026-10-19-flavour-origin/configs/batch_zll_qg_counts_sherpa_recovery.yml \
  --dry-run
# The batch helper asks for confirmation of its path assumptions. The study
# request authorizes the already reviewed count-only recovery.
```

After the dry run created `BatchSubmission_<timestamp>/inputSamples.txt`, it
was replaced with exactly one line per `RECOVERY_REQUIRED` index, in the
`FastFrames` format `Zll_QG_Sherpa 200 <job_index>`. Those lines are recorded
in `ZLL_COUNT_RECOVERY_SHARDS.csv`. The resulting submit command was:

```bash
cd /home/leet/FF/fastframes/python
condor_submit BatchSubmission_1792410937/condor_submit.sub
```

## Merge and validation

Both recovery clusters exited successfully, all 20 isolated recovery files
are nonempty, and the count parents were merged with:

```bash
python3 Fit/2026-10-19-flavour-origin/tools/merge_zll_count_parents.py
```

The script requires exactly indices 0–199 for each generator, compares every
count shard entry total to its matching weighted shard, then merges the 200
Sherpa indices, including the 19 missing shards and corrected index 45,
without touching the old campaign. It checks the merged unweighted histogram
entry, `SumW`, and `SumW2` totals against the shard sums and its entry total
against the weighted parent. Each merged parent replaces its isolated
destination only after these checks pass. The completed validation is recorded
in `logs/zll_count_merge_20261019.log`:

| Generator | Shards | Selected probes | Weighted parent entry check |
|---|---:|---:|---|
| Powheg+Pythia8 | 200 | 25,052,013 | pass |
| Sherpa | 200 | 341,680,109 | pass |
| MadGraph+Pythia8 | 200 | 106,732,567 | pass |

The
truth-table builder then checks the exact six-dimensional
histogram, integer count/SumW2 closure, weighted/count cell support, and full
entry closure before any large ttbar scan. The isolated count parents live in:

```text
/data/leet/FF/campaign_outputs/flavour_origin_19_10/histograms/zll_counts/
```

The new `ZLL_SOURCE_MANIFEST.csv` points at the reused weighted parents and
these isolated count parents. The builder processes Zll first, before reading
the 480 W-probe and 480 electron bLep ttbar ntuple shards, so an incompatible
Zll parent fails before the long ttbar pass starts.
