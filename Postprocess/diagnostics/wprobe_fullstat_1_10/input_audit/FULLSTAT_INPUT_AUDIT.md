# Full-stat 1_10 input audit

Source: `/data/leet/FFTutorial/sim_cali_postprocess_1_10/all`. The configured Run-3 inventory contains 8 files: `W_jets_Sherpa_run3`, `Z_jets_Sherpa_run3`, `diboson_run3`, `single_top_run3`, `ttbar_nonallhad_Herwig_run3`, `ttbar_nonallhad_Sherpa_run3`, `ttbar_nonallhad_run3`, `data_run3`.

Checked 75 required parent objects across 8 files; 75 exist and 75 pass the dimension, shared-axis, requested pT-edge, and frozen auxiliary-edge contracts. Data truth parents are not required.

Each key is exact and is resolved from the logical parent name plus the ordered variable list. The CSV records ROOT class, dimension, axis titles/edges, entries, SumW and SumW2. Required pT boundaries are checked against the source axes; `mjj`, `mult3` and ordered SV-mass edges are checked against `FINAL_PARENT_SCHEMA.md`.

The reconstruction truth parent contains the ordered flavour axis and a match-count axis. For Sherpa, the match-count axis is not certified as a truth-matching observable because the upstream input lacks `event_jet_truth_idx`; use reconstructed proxies without a causal truth-match claim.

Verdict: PASS. Missing/invalid required parents: 0.
