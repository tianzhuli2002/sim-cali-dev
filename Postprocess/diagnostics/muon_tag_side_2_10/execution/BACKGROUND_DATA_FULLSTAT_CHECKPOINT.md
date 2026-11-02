# Shared full-stat background/data pre-tag production

The first submission, cluster `3246644`, could not match any worker because
`should_transfer_files=NO` imposed the submit host's `FileSystemDomain`, while
all available slots advertise their own worker domain. A two-worker transfer
preflight (clusters `3246645` and `3246646`) confirmed the execute nodes can
read the FastFrames code, configuration, metadata and a representative input
ROOT file, and can write the shared production output directory. The same 450
analysis shards are resubmitted with the wrapper transferred to the worker and
one per-shard completion marker transferred back; physics inputs and ROOT
outputs remain on their shared paths.

## Physics decision

The validated full-stat signal scan freezes two fit candidates: T1
`bLep77+bHad77` and T2 `bLep85+bHad70`, against T0 `bLep85+bHad77`. All
three selections will be made from the same pre-tag parents in Postprocess.
No candidate-specific FastFrames jobs are allowed.

## Exact execution and result

The original no-transfer submission (cluster `3246644`) was idle-only.
Transfer preflights `3246645` and `3246646` verified worker access to shared
inputs and outputs. The corrected 450-job run was submitted as cluster
`3246647` with:

```bash
condor_submit /home/leet/FF/tagSide_2_10_background_data_jobs/submit.sub
```

Cluster `3246647` is complete: Condor has no remaining jobs, all 450 success
markers exist, and all 450 expected background/data ROOT shard names exist.
The 720 ROOT files in the shared directory also include the 270 previously
validated signal shards. `should_transfer_files=YES` and
`when_to_transfer_output=ON_EXIT` transfer only `$(sample)_$(shard).done`;
`run.sh` creates that marker only after a successful FastFrames return. The
ROOT shards are written on the previously verified shared `/data` path. A
success marker and file-count check are only a preflight; no merge starts until
the schema and content check below passes.

Each job runs the following command through the campaign `run.sh`:

```bash
python3 /home/leet/FF/fastframes/python/FastFrames.py \
  --config /data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/config/TtbarSingleLeptonCalibration.yml \
  --samples "^${SAMPLE}$" --step h --split_n_jobs 30 \
  --job_index "${SHARD}" --ncpus 2 --no_progress_bar
```

The wrapper sources GCC 14.3, StatAnalysis 0.8.0 and
`/home/leet/FF/build/setup.sh`, matching the completed signal production. It
uses the exact maintained FastFrames configuration and metadata:

```text
/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/config/TtbarSingleLeptonCalibration.yml
/home/leet/FF/metadata_sim_cali_10_6/filelist.txt
/home/leet/FF/metadata_sim_cali_10_6/sum_of_weights.txt
```

The sample list is exactly 15 Run-3 sources: `data_{2022,2023,2024}`;
`single_top_{2022,2023,2024}`; `W_jets_Sherpa_{2022,2023,2024}`;
`Z_jets_Sherpa_{2022,2023,2024}`; and `diboson_{2022,2023,2024}`. The
metadata contains 46,557 input files across these sources. Each source is split
into 30 execution shards, for 450 jobs. Signal datasets are excluded because
their 270 full-stat shards already passed validation.

Per-shard ROOT outputs go only to:

```text
/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat/
```

The separate Condor logs go only to:

```text
/home/leet/FF/tagSide_2_10_background_data_jobs/
```

## Pass criteria and next execution

The read-only shard gate is:

    cd /home/leet/FF/sim_cali_test/Fit
    source setup.sh
    python3 ../Postprocess/diagnostics/muon_tag_side_2_10/validate_fullstat_background_data_shards.py --workers 4

It requires the 450 exact filenames and success markers, opens every file with
ROOT, rejects zombie/recovered files, checks exact 4-data or 8-MC pre-tag
parent directories and dimensions from the maintained FastFrames
configuration, and checks finite contents and uncertainties in every parent
histogram bin. Each core sparse parent must have occupied cells, entries, and
positive SumW2. It writes
Postprocess/diagnostics/muon_tag_side_2_10/FULLSTAT_BACKGROUND_DATA_SHARDS.csv.

Only after this gate passes, run these exact stages:

    cd /home/leet/FF/sim_cali_test
    python3 Postprocess/runPostprocessing.py merge ttbar --config Postprocess/diagnostics/muon_tag_side_2_10/postprocess_fullstat.yml --resume
    python3 Postprocess/runPostprocessing.py make-inputs ttbar --config Postprocess/diagnostics/muon_tag_side_2_10/postprocess_fullstat.yml --resume --workers 4
    python3 Postprocess/runPostprocessing.py check ttbar --stage inputs --config Postprocess/diagnostics/muon_tag_side_2_10/postprocess_fullstat.yml --workers 4

Require current 85/77 reproduction, exact baseline+shell content and SumW2
closure, successful saved-template readback, and finite/nonzero support for
the T0/T1/T2 fit parents before any matched fits.

## Failure criteria

Any missing metadata family, unexpected pre-existing shard, failed or held
job, invalid ROOT status, missing parent, non-finite cell, or failed content /
`Sumw2` closure stops downstream merging and fitting. Do not repair by clipping,
dropping a sample, selecting a subset of shards, or changing the frozen T0/T1/T2
selection definitions.
