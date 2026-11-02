# Full-stat muon W-probe source diagnosis

The authoritative inputs are the three signal-generator ROOT files in
`/data/leet/FFTutorial/sim_cali_postprocess_1_10/all`. This diagnostic reads the
merged parents directly. It does not run FastFrames, merge, Postprocess
production, W00 or candidate closure fits.

Start with [SOURCE_PHYSICS_DECISION.md](decision/SOURCE_PHYSICS_DECISION.md),
[PREFIT_CANDIDATE_SELECTION.md](decision/PREFIT_CANDIDATE_SELECTION.md) and
[NEXT_IMPLEMENTATION_PLAN.md](decision/NEXT_IMPLEMENTATION_PLAN.md).
`source_contract/RUN.json` identifies the inputs and source extraction timing;
`decision/STATUS.json` records the interpretation and deliberate fit stop.

From the repository root, regenerate the source tables and reports:

```bash
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:Postprocess:Fit/src \
MPLCONFIGDIR=/tmp/matplotlib /home/leet/miniforge3/bin/python \
Postprocess/diagnostics/wprobe_fullstat_1_10/scan_fullstat_wprobe.py
```

The complete extraction took 172.5 seconds with ROOT 6.37.01. It validates
all exact parent keys and retains signed contents and SumW2. To reuse the
extracted tables, pass `--summarise-only`; to regenerate only the interpretation
and compact comparison/gate tables, pass `--reports-only`.

Regenerate the 26 source diagnostic plots:

```bash
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:Postprocess:Fit/src \
MPLCONFIGDIR=/tmp/matplotlib /home/leet/miniforge3/bin/python \
Postprocess/diagnostics/wprobe_fullstat_1_10/render_source_diagnostics.py
```

Focused regression checks:

```bash
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:Postprocess:Fit/src:tests \
MPLCONFIGDIR=/tmp/matplotlib /home/leet/miniforge3/bin/python -m unittest \
test_wprobe_fullstat_source test_wprobe_auxiliary \
test_wprobe_physical_attachments -v
git diff --check
```

The common-support contrasts use nonnegative net template distributions only,
with the same pT/PCBT cells across representations. They are source effect
sizes, not predicted SF precision. The support table cannot recover original
positive/negative event sums from merged sparse-bin nets; it labels this
limitation explicitly. Empty components are allowed when the total likelihood
has support. Negative component/observable bins require an explicit maintained
support treatment before any future candidate fit.

Candidate definitions are frozen, but their fit implementation is support
gated. The current schema cannot provide joint individual-mass × charm-score
or reconstruction × probe observations. No candidate fit result was used.
