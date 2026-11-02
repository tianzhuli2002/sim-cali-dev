# `make-inputs` progress record

Command:

```bash
python3 Postprocess/runPostprocessing.py make-inputs ttbar \
  --config Postprocess/configs/postprocess.yml \
  --resume --workers 2 --validation full
```

The required merged-input check completed successfully before this command;
merge was not rerun. The run began with the existing split cache. Full
validation rejected old cached outputs whose selection inventory lacked the
new B1 `WMax2` children and whose CvsB children used the old 0.80 threshold.
Those cache-validation failures are handled by `--resume` as stale outputs;
they are not failures of the regenerated source files.

Published after successful full validation and compact-parent closure:

- `data_run2.root`
- `ttbar_nonallhad_run2.root`
- `ttbar_nonallhad_Herwig_run2.root`
- `W_jets_Sherpa_run2.root`

Each reported 146 compact-parent closure checks. Run-2 outputs and
`data_run3.root` have also been published after full validation. The 1 October
Run-3 `ttbar_nonallhad_run3.root` and `ttbar_nonallhad_Herwig_run3.root` are
still active in their temporary workspaces. The Herwig generation worker
completed successfully in 2,353 seconds, writing 22,600 auxiliary histograms
and recording 720 Reconstruction/SVPair closure checks; its separate full
validation worker has just started. The PP generation worker remains active
and its current temporary output is about 27.8 MB. Neither file had been
atomically published at the latest status check. No error had been reported.

The original `tee` target was unavailable when the shell started, so full
stdout is in the interactive exec session rather than a local log file. The
command and key progress events are recorded here. An attempted read-only
`--resume --dry-run` validation was interrupted because it began an expensive
second full-cache validation alongside the active writer; it did not modify
the canonical outputs. The separate final `check --stage inputs` remains to
be run after the one active `make-inputs` command finishes. No candidate
thresholds or Fit closure results have been inspected at this stage.
