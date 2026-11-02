# Pythia mc23e truth-chain retry

The first full-list attempt stopped after 40 input files because event
524664211 in `user.leet.50723490._000456.output.root` carries the documented
three-slot all-unmatched sentinel (`event_jet_truth_idx=[-1,-1,-1]`, candidate
counts `[0,0,0]`). The frame normalized the role counts to six zeros, but the
direct leptonic-b matcher still rejected the three-slot sentinel.

`Root/Variables.cc::leptonicTopBMatchedJetIndex` now returns `-1` for that
explicit all-unmatched sentinel, matching the existing hadronic-role and
b-origin handling. The modified library built successfully. A complete
single-file FastFrames run on the exact failing input completed with 59,696
entries; event 524664211 retained three `-1` role indices, six zero match
counts, direct leptonic-b match index `-1`, and ambiguous bLep origin code 6.

The partial first-attempt ROOT file is preserved at
`/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e/PythiaSL/aborted_schema3/ttbar_blep_stage_PythiaSL_601229_mc23e_partial_schema3.root`
and is not used. The later invalid-truth-pT attempt is retained at the sibling
`aborted_invalid_truth_pt/` archive path. The full mc23e file list remains
unchanged for the retry.
