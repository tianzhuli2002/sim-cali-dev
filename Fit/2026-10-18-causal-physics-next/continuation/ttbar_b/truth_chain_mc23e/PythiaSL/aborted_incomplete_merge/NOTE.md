# Preserved incomplete Pythia mc23e merge

FastFrames returned exit code 0, but the ROOT log reports repeated
`TTree::CopyEntries` writable-file warnings and TFile recovery. Structural
inspection found only 40,060 `reco` entries and a missing required average W
pair SV-mass branch. This output is incomplete and is excluded from analysis.
The ROOT file and full log are retained at
`/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e/PythiaSL/aborted_incomplete_merge/`.
The complete retry writes to `/data` after the workspace quota failure was
addressed.
