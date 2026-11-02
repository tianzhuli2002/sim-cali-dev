# `z_cv_oracle` source record

This is a fixed C+V source-standardisation oracle, not a standalone likelihood fit. There is no settings INI, generated TREx config, or fit output to copy.

Source result tables:

- `Fit/2026-10-18-causal-physics-next/results/MASTER_CANDIDATE_SCOREBOARD.csv` — normal-WP SFl source-oracle RMS: MadGraph 0.0823649 and Powheg 0.0446406.
- `Fit/2026-10-18-causal-physics-next/continuation/zll/results/ZLL_EXACT_ORACLE_CLOSURE.csv` — coordinate-level exact fixed-oracle closure.
- `Fit/2026-10-18-causal-physics-next/continuation/zll/results/ZLL_C_PLUS_V_ORACLE.csv` — C+V source transformation definition and checks.

This oracle nearly removes the calibration-driving source mismatch, but it does not demonstrate a data-constrainable nuisance or a validated likelihood model. Do not run it with `genconfigalt` or label its score as a fitted closure result.
