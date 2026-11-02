# Final-model entry point

> **Simultaneous-calibration status update (20 October 2026):** This directory
> preserves the earlier K1/Z3 standalone reference snapshot. Its statements
> below that the combined common-SF tests have not run are historical. The
> later product-likelihood stress matrix and current model decision are in
> [`../2026-10-20-causal-integration/FINAL_REPORT.md`](../2026-10-20-causal-integration/FINAL_REPORT.md)
> and [`../2026-10-20-causal-integration/FINAL_MODEL.md`](../2026-10-20-causal-integration/FINAL_MODEL.md).
> No simultaneous SFb/SFc/SFl architecture is currently approved.

`final_model/` is the small, maintained pointer area for the current calibration references. It contains settings, generated configs, resolved snapshots, fit summaries, diagnostics, and commands. Large ROOT files, HistFactory workspaces, and TREx products remain in their recorded external campaign directories.

## Current state

- `K1_REFERENCE` is the accepted ttbar baseline. Its C65 model still misses the closure target, so `TTBAR_REFERENCE` is not frozen.
- `Z3_REFERENCE` is the current Zll configuration. The 70–65 result is retained; profiled expected information concludes `ZLL65_STATUS=NEW_MEASUREMENT_DESIGN_REQUIRED` for the 65–0 topology.
- `ZHF1_BC_TRUTH_ORACLE` is diagnostic only.
- The later exact product-likelihood stress tests have run, but no simultaneous
  SF-sharing architecture passed both stressed closure and nominal/good-model
  covariance gates. Do not read this standalone reference snapshot as a
  validated simultaneous model.

The C65 likelihood projector finds active raw-GN2 child migration to be the largest `bl/lb`-internal SFc-aligned component. The origin-conditioned audit finds a positive known-top-b child projection in all four pT bins, but its source migration varies with orientation and other origins contribute. Controlled FitStrategy0 reruns produced valid RooFitResults for the CvsLight and active-b migration candidates. Both remain rejected for C65 closure; the active-b result is a mechanism test and does not recover the central values. Its corrected population-matched closure, C77/SFb protection, and fit status are recorded in [`2026-10-05-global-closure-identifiability/FINAL_PHYSICS_DECISION.md`](../2026-10-05-global-closure-identifiability/FINAL_PHYSICS_DECISION.md). Sherpa and Powheg+Pythia origin audits are complete; their ambiguous fractions are not interpreted as a physical generator transfer. The Zll expected-information audit finds only 10–44% of conditional SFl65 information after profiling and a covQual 2 local Hessian; a new measurement design is required. K1/Z3 truth grids do not align for a common-SF compatibility audit. The active C65 session has no further candidate action; see [NEXT_ACTION.md](NEXT_ACTION.md).

## Environment

Run Fit commands from `Fit/` after sourcing the maintained environment:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
```

Regenerate all tracked reference configs in temporary output roots and compare them to the preserved configs:

```bash
./final_model/run/generate_configs.sh
```

The manual equivalent for one model is `genconfig --settings SETTINGS.ini`; the wrapper temporarily redirects only `output_root`, normalizes that generated path, and compares both the generated config and resolved snapshot byte-for-byte.

Reference fit inputs, C65 diagnostic parent files, accepted ROOT outputs,
trial decisions, historical C65 oracle trial records, and provenance are in
`manifests/`. Rebuild the current input/output/trial/provenance tables from the
preserved settings and fit summaries with:

```bash
python final_model/run/build_reference_manifests.py
```

Rebuild the consolidated fit, parameter, pull, correlation, truth, and model
scorecard tables from the preserved K1, A1, Z3, and ZHF1 extractions with:

```bash
python final_model/run/build_reference_records.py
```

## Fit and plot commands

The fit wrappers print the settings, config, output root, expected fit ROOT, summary table, and plot directory before execution. They refuse an existing output directory. For a fresh reproduction, pass a new human-selected output root:

```bash
./final_model/run/fit_ttbar.sh K1_REFERENCE --output-root /home/leet/FF/campaign_outputs/sim_cali_fit_1_10/K1_REFERENCE_reproduction
./final_model/run/fit_zll.sh Z3_REFERENCE --output-root /home/leet/FF/campaign_outputs/sim_cali_fit_1_10/Z3_REFERENCE_reproduction
```

`TTBAR_REFERENCE`, `ZLL_REFERENCE`, and `COMBINED_REFERENCE` are intentionally gated until the physics status records those models as frozen. `fit_combined.sh` also requires `COMBINED_COMMON_SF_STATUS=PASSED`.

The manual equivalent after config generation is:

```bash
cd /path/to/new/output/root
/home/leet/FF/sim_cali_test/Fit/trex-fit.sh /path/to/config.config hwf
```

The current topology statuses deliberately reject these requests before any
fit starts:

```bash
./final_model/run/fit_ttbar.sh TTBAR_REFERENCE
./final_model/run/fit_zll.sh ZLL_REFERENCE
./final_model/run/fit_combined.sh COMBINED_REFERENCE
```

Use `K1_REFERENCE` and `Z3_REFERENCE` for safe standalone reproductions, with
a new explicit `--output-root` as shown above.

Plot the currently consolidated K1 and Z3 scale-factor references with:

```bash
./final_model/run/make_plots.sh
```

Run the repository checks and exact config comparison with:

```bash
./final_model/run/validate_all.sh
```

The validation wrapper checks the preserved configs, rebuilds input and
provenance records, compiles the campaign and plot scripts, checks shell
syntax, and runs `git diff --check`. It does not start a fit.

No wrapper submits jobs, publishes files, or changes the physics settings.
