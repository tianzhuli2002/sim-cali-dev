# Aborted Herwig truth-chain pass

The first full MC23e Herwig pass stopped after processing 220,523 events across the 487 listed input files when a valid fully hadronic ttbar decay had W daughter PDGs `top=(-3,4), antitop=(3,-4)`. The reco tree written before the exception contained 84,861 entries, so this file is incomplete and is not used.

Archived ROOT file:
`/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e/HerwigSL/aborted_nonsemileptonic_truth_side/ttbar_blep_stage_HerwigSL_601414_mc23e_partial_0W_side.root`

The truth-side helper now returns the explicit `-1` side sentinel for known fully hadronic or dileptonic decays, which have no unique leptonic-top b coordinate. Unknown or malformed W daughter PDGs still fail with context.

A second pass stopped after 240,732 events / 487 files because the direct truth-match helper still rejected side `-1`; the `-1` sentinel now propagates to the direct leptonic-b match index. Its partial file is also retained and not used:
`/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e/HerwigSL/aborted_nonsemileptonic_truth_side/ttbar_blep_stage_HerwigSL_601414_mc23e_partial_side_sentinel_propagation.root`
