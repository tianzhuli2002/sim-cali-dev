# Master input validation status

**Status: blocked; no release or `/data/leet/FF/sim_cali_inputs/master` was
published.** The checks below validate the production route and representative
parents. They do not establish a complete master bundle.

## Passed checks

- `merge ttbar --dry-run` and `merge zll --dry-run` resolved every configured
  exact source family to complete ROOT-header-valid shards. The Powheg+Pythia
  Z family resolved to 200 files (0.245 GB). No merge jobs were submitted.
- A fresh `make-inputs zll --only Zll_W_jets_Sherpa_run3.root` projection from
  the existing merged compact parent passed full projection validation:
  1,472 histograms and 400 compact-parent closure checks.
- The normal `make-inputs zll --only Zll_Z_jets_Powheg_Pythia_run3.root`
  pipeline, with `joint_hier3.parent_files` enabled, passed full validation:
  720 histograms and 168 compact-parent closure checks. It wrote 48 HIER3
  histograms from `ZllCalibrationGN2NominalPtJointTruth`; HIER3 category,
  flavour and parent closure passed, and all 48 HIER3 templates had
  non-negative bins.
- Fresh Sherpa and MadGraph projections from the available compact parents
  each passed full validation (1,472 histograms and 400 compact-parent closure
  checks). A temporary three-source shape-binning pilot across Sherpa,
  MadGraph and the validated Powheg projection found 384 shared parents,
  merged 536 histograms in each of Sherpa and MadGraph and 282 in Powheg, and
  preserved SumW and SumW2. It resolved 393 negative input-bin occurrences
  without clipping. The MG-yield/Sherpa-shape mapper then produced 1,472
  conditional histograms across 384 parents. An independent scan verified MG
  parent SumW/SumW2 closure and the per-bin MG-only variance allocation; the
  largest absolute differences from the stated mapping equations were below
  `2e-9`. The mapped pilot retained the shared-binning provenance. This pilot
  covered only those three Z sources, not the complete configured inventory.
- Focused tests passed:

  ```bash
  cd /home/leet/FF/sim_cali_test/Fit
  source setup.sh
  export PYTHONPATH="../Postprocess:src:$PYTHONPATH"
  export MPLCONFIGDIR=/tmp/matplotlib
  python ../tests/test_publish_master_inputs.py
  python ../tests/test_prepare_master_release.py
  python ../tests/test_postprocess_config_alignment.py
  python ../tests/test_canonical_configuration.py
  python ../tests/test_blep_wmax_projection.py
  python ../tests/test_mapped_templates.py
  python ../tests/test_zll_shape_binning.py
  python ../tests/test_fit_interface.py
  python ../tests/test_postprocess_job_registry.py
  python ../tests/test_source_registry.py
  python ../tests/test_fastframes_sample_configs.py
  ```

  Results: 4, 3, 4, 16, 2, 11, 3, 9, 4, 2 and 7 tests passed, respectively.
- The Fit parser dry-run passed for the combined, ttbar nominal, Herwig,
  corrected-Sherpa, Zll nominal and Zll alternative settings. The central
  combined and Zll settings resolve to the MG-yield/Sherpa-shape source and
  request threshold-0.90 CvsLight, HIER3 and `light_65=constrain` with width
  0.20. This is settings-resolution evidence only; no ROOT model was built.
- The atomic release publisher passed its four isolated tests. It was not
  invoked against `/data/leet/FF/sim_cali_inputs`. It now also checks that the
  manifest SHA256 identifies the exact `validation.json` bytes.
- The release-evidence producer and independent mapped-file validator passed
  their focused ROOT/unit tests. The producer checks exact release inventories,
  full compact-to-projection closure, complete shared Zll binning, HIER3 closure,
  and mapped MG-only content/Sumw2 equations before writing either evidence
  file. It was not run on a real release because the canonical `releases/`
  directory and valid complete inputs are absent.
- The production mapper now requires matching shared-binning metadata for the
  exact complete Zll split inventory and carries that metadata into the hybrid
  ROOT file. Its full-inventory guard was unit-tested. The three-source pilot
  used the lower-level mapper after validating a shared plan for that subset.

## Blocking input issues

1. The archived `postprocess_16_10.yml` referred to eight HIER3 files under
   `Fit/2026-10-07-fit-convergence/zll/joint65/templates/source_projected/`;
   all eight are absent. Current Run 2/Run 3 Sherpa, MadGraph and Zll
   background compact parents contain the ordinary shared and raw-GN2 parents,
   but not `ZllCalibrationGN2NominalPtJointTruth`. Only the approved Run 3
   Powheg compact parent has that joint histogram. The current data compact
   parents also lack a reco joint parent. The missing raw-GN2 × CvsLight
   correlation cannot be recovered from separate marginal histograms.

2. The regenerated `Zll_W_jets_Sherpa_run3.root` projection contains negative
   integrated expected parents. For example, the GN2Flip PCBT65 parent in
   common pT 60–140 GeV (also native 100–150 GeV) has SumW
   `-2.7019205` and uncertainty `2.7019205`. Several CvsLight children inherit
   the same negative parent total. Adjacent-bin merging cannot make that
   parent non-negative while preserving its total, so the configured shared
   non-negative binning correctly fails. Do not clip, zero or silently remove
   this background.

3. Both maintained FastFrames configurations set `automatic_systematics` to
   false, and the maintained Fit settings do not request systematic endpoints.
   The present contract is nominal-only; the bundle cannot be claimed to
   support systematic endpoint studies without compatible upstream outputs.

## Work not yet performed

The master directory is not complete or published. The documented maintained
Fit settings now point to the intended root, but their ROOT inputs are absent.
The code that produces a master manifest and comprehensive validation JSON is
implemented, but no release evidence or Fit ROOT model-generation smoke test
or model equivalence comparison was produced. Those outputs require valid
common HIER3 parents and a physics-approved resolution of the negative W+jets
parent first. C×V and BottomCV65 response-model integration was not changed in
this input-consolidation stage.

The FastFrames sample-config test passed all 7 tests against
`/data/leet/ntuples/datasets.txt`. Its coverage check resolves the current
Run-3 simulation tags and limits assertions to exact DSID/campaign pairs in the
active FastFrames sample maps; unrelated diagnostic records are outside that
coverage check. It also recognizes the separately sourced Powheg compact input
and the explicit mapped Fit source.

The smallest safe unblock is to provide newly approved compact parents that
retain the joint raw-GN2 × CvsLight state for each required MC source and data
reco, then resolve the negative W+jets integrated parent through sample and
selection review. There is no statistically or physically safe Postprocess
fallback for either missing correlation or negative parent yield.

The wider `unittest discover` run was stopped after about five minutes in the
CPU-heavy `test_wprobe_candidates` test. Before stopping, it reported errors in
the Muon tag-side test fixture (it expects a missing `ttbar.wprobe` section),
the synthetic ttbar fixture (missing the exact Muon raw-GN2 truth parent),
three synthetic Zll projection checks (direct common closure, invalid-score
status, and raw-GN2 closure), and campaign-reference tests pointing at the
absent `Fit/2026-10-01-fit-campaign/` directory. The focused tests above
completed successfully; the broad suite remains incomplete.
