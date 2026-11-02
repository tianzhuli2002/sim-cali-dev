# final_v7 closure audit

Audited before the targeted final_v8 study on 2026-10-22.

## State

- No `plot_flavour_origin_final_v7.py` process was running.
- `plots/final_v7/VALIDATION.csv` contains 37 checks; all 37 are `PASS`.
- `plots/final_v7/VALIDATION.txt`, `README.md`, `CAPTIONS.md`, and `PLOTTED_VALUES.csv` are present. The last v7 artefacts were written on 2026-10-21 at 10:11 UTC.
- The output contains 191 PNG and 191 PDF files. Their relative stems match exactly, so no figure is missing its paired format. This is the 187-pair base set plus the four targeted W-position SF follow-up figures.
- `python -m py_compile Fit/2026-10-19-flavour-origin/tools/plot_flavour_origin_final_v7.py` passed. `git diff --check` reported no whitespace errors.

## Cached W products

The v7 W caches were validated without scanning the 180 ntuple shards again.

- The 2,818-row lead/subleading cache was summed by generator, pT, |eta|, truth flavour, and `PartonTruthLabelID`. It closes to all 882 raw W-probe primitive cells in `RAW_PROBE_ASSOCIATION_PRIMITIVES.csv`; maximum absolute sumw and sumw2 differences are 1.31e-9 and 4.82e-9. The original validation records 10,534,814 events and 21,069,626 selected probes.
- The 384-row W-position primitive cache and 177-row cross-moment cache independently regenerate all 96 rows of `W_POSITION_SF.csv`. All output fields match numerically. The derivation checks 1,152 canonical count/weight closures, 96 derived cells, and 66 statistically supported lead/subleading ratios.
- The saved PP8 role state remains `role-information-unavailable`; Sherpa role matches and unresolved states retain their existing separate interpretation.

No v7 rerun or ntuple rescan was needed. `final_v3` through `final_v6` were not modified. The v7 output is treated as a frozen validated input to v8.
