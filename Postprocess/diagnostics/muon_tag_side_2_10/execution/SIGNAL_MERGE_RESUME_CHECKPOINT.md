# Signal merge resume checkpoint — 2026-10-02

The prior local merge is no longer running. It published the Sherpa output,
then stopped during the Powheg+Pythia merge and left one incomplete hidden
temporary ROOT file. No current merge process owns that temporary file. The
270 exact shard gates and all 432 parent checks are `PASS`.

An exact `--resume --dry-run` against the frozen operator config reports:

* Sherpa: `SKIP`; current output exists and is newer than its 90 exact shards.
* Powheg+Pythia: `READY`; 90 exact shards, 10.292 GB total input.
* Powheg+Herwig: `READY`; 90 exact shards, 6.264 GB total input.

Run from the repository root with the native StatAnalysis ROOT environment:

```bash
source Postprocess/hadd_setup.sh
python3 Postprocess/runPostprocessing.py merge ttbar \
  --config /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/config/postprocess_signal.yml \
  --local --resume
```

The frozen config reads only the 2022/2023/2024 signal shards from
`/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat`
and writes only these three merged parents to
`/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/`:

* `ttbar_nonallhad_Sherpa_run3.root` — skipped by resume.
* `ttbar_nonallhad_run3.root` — Powheg+Pythia.
* `ttbar_nonallhad_Herwig_run3.root` — Powheg+Herwig.

Capture stdout/stderr in
`execution/signal_merge_resume.log`. Pass requires exit status zero and
atomically published PP and PH outputs. Then run the independent 24-family
sparse-cell comparison in `validate_merged.py`; it must confirm selected
contents, `SumW2`, entries, and current 85/77 projections against the exact
prior 1_10 products before any tag-selection source scan. On any subprocess or
validation failure, stop and inspect its exact sample/parent/bin context.
