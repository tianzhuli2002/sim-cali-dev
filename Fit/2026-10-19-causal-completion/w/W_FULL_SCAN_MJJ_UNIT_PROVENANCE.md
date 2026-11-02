# Full scan m_jj unit provenance

PID 411421 started the full all-pair source scan at 2026-10-19 11:16:25 local,
before the continuation script's m_jj unit correction. The code loaded by that
process divided `W_HyPER_mjj_NOSYS` by 1000 in both the vectorized chunk path and
the legacy event path. A schema/value probe later confirmed that the branch is
already in GeV (`Float_t` branch; representative values have median about
80 and extend above 700). Therefore any `2W_purity_by_mjj` rows produced by
PID 411421 are invalid and must be excluded from decisions.

The direct-M × pair-flavour table, selected-parent closure, and max-HyPER-score
purity use separate branches/calculations and are unaffected by this unit bug.
The currently edited `analyze_w_all_pair_uproot.py` contains the corrected
no-conversion logic for future runs, but does not change code already loaded by
PID 411421. `analyze_w_mjj_purity_uproot.py` is the narrow corrected pass to run
after PID 411421 exits; its output is authoritative for m_jj purity.

When the full pass finishes, add this status and the PID/start-time fact to its
generated provenance JSON. Preserve its raw m_jj rows for audit, clearly marked
invalid, and use the corrected narrow-pass table for the decision plot/report.
