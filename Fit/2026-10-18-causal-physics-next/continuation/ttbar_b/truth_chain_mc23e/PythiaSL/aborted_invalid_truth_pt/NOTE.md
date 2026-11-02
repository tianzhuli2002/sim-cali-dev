# Preserved invalid-truth-coordinate attempt

The full 1,207-file mc23e Pythia FastFrames run stopped because a source event
had `-1 MeV` for the selected after-FSR leptonic-top b pT. The ROOT output
contains a readable tree but came from a failed run and is not used for the
analysis. Its log is retained here. The producer now emits an explicit
`parton_truth_lep_b_kinematics_valid_NOSYS` flag and `-1`/`-999` sentinels for
invalid coordinates; the analysis reports invalid truth rows and excludes them
from truth-pT bins.

The failed ROOT file is retained at
`/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e/PythiaSL/aborted_invalid_truth_pt/ttbar_blep_stage_PythiaSL_601229_mc23e_invalid_truth_pt.root`.
