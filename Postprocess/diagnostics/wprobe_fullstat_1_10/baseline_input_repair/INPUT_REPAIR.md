# Current 1_10 baseline input repair

Status: PASS. All six logs show full validation (28,556 histograms per file),
146 source-parent closure checks and atomic publication. On 2026-10-02 the
independent saved-file audit passed 3,168 exact objects and 1,056 saved
partitions including content, SumW2, underflow and overflow. No rerun was needed.

The current checked-in configuration requests Base PCBT90 CvsB at 0.70 with
explicit invalid children, crossed with the exhaustive WMax90 partition.
The existing W00 campaign reports a missing published electron WMax90/CvsB
histogram. The exact six Run-3 inputs are rebuilt from existing `all/` files;
FastFrames, merging, Run 2 and unrelated split files are not part of this repair.

From `Fit/`, source `setup.sh`, then from the repository root run each exact
sample name below through:

```bash
python Postprocess/runPostprocessing.py make-inputs ttbar \
  --only ttbar_nonallhad_Sherpa_run3.root --force --validation full
```

The other five exact names are `ttbar_nonallhad_run3.root`,
`W_jets_Sherpa_run3.root`, `Z_jets_Sherpa_run3.root`, `single_top_run3.root`
and `diboson_run3.root`. Logs are retained in `logs/` here. Production validates
against source parents and uses atomic replacement only after validation.

After all six pass, inspect all required saved A90/X90 objects and test content
and SumW2 closure including SV underflow and overflow:

```bash
PYTHONPATH=.:Postprocess:Fit/src:$PYTHONPATH python \
  Postprocess/diagnostics/wprobe_fullstat_1_10/baseline_input_repair/audit_repaired_inputs.py
```

This writes `REQUIRED_OBJECTS.csv` and `CLOSURE_CHECK.csv` only after all checks
pass. It covers inclusive/b/c/light, every physical pT and PCBT interval,
untagged mLB children, and both A90 and X90 PCBT90 CvsB low/high/invalid
partitions. Signed contents are retained.
