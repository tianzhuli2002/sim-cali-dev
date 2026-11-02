# Correctness and validation log

## Full ttbar b truth chain

- Full MC23E scans exist for Pythia (49,607,739 entries), Herwig
  (23,236,577), and Sherpa (56,455,667). The `reco` tree and 26 required
  branches were checked; all weight, weight-square, side, role, and count
  mismatch counters are zero. Invalid truth events, negative weights, and the
  exact schema-3 unavailable-match sentinel remain counted explicitly.
- A 50,000-entry-per-generator parity comparison against the maintained
  PyROOT reference matched event counts exactly; 1,584 stage values and 90
  m_lb values agreed within `rel_tol=2e-10, abs_tol=2e-7`.
- The full-file positive unique-match index bound check compared every
  positive unique match index with that event's `jet_pt` collection. All three
  generators have zero out-of-range indices and `MATCH_INDEX_BOUNDS.json`
  reports `PASS`. `validate_b_full_products.py` also passes all 180 nested
  stage cells, 120 transfers, 30 m_lb rows, finite SumW/Sumw2, and provenance
  coverage checks.

## Direct hard-W source

- The first full vector scan inverted the 0W/2W labels. The raw output is
  preserved; `correct_w_m_state_labels.py` performs the documented relabeling
  without changing counts or weights. Corrected Pythia and Herwig direct
  state counts agree with the independent truth-state table.
- The first scan also allowed both unique hard-W daughter roles to point to
  one reconstructed jet. The corrected classifier makes that state `unknown`
  (`i1 != i2` is required). Pythia and Herwig match the independent table;
  Sherpa rows from the old pass remain explicitly invalid until the corrected
  Sherpa-only full pass completes. No invalid Sherpa-derived value is used in
  a final decision.
- The full-pass `W_HyPER_mjj_NOSYS` branch was divided by 1000 despite already
  being in GeV. Only those first-pass m_jj purity rows are invalid. A narrow
  full source pass uses raw GeV values and the corrected duplicate-role
  state. It is still running; no m_jj purity result is yet accepted.
- The candidate fit ROOTs have no max-HyPER-score or W-HyPER-m_jj histogram
  in data or configured MC. The adjacent `all/` compact parents do contain
  the separate 13D D1c CvsLight score parent in data and all seven MC files;
  it is not the max-HyPER score. The direct-M source trees have no D1c branch,
  so no direct-M×D1c purity table or exact source-to-likelihood projection is
  available. A truth-purity result for max-HyPER score or m_jj alone is not
  treated as a likelihood identifiability handle.

## Zll V systematic integrity

- The old common V-logit endpoint test is invalid: it wrote Up/Down histograms
  only in Sherpa Z+jets while aggregate Zll samples sum seven HistoFiles.
  Global `HistoChecks: NOCRASH` allowed TREx to continue after
  `Cannot find histogram`; its old endpoint closure and non-monotonicity
  rejection are not used.
- The corrected candidate writes the endpoint representation to all seven
  contributing files. It checks every candidate log for missing histograms
  and aborts on a match. The audit found 1,680 endpoint histograms, zero
  missing-histogram diagnostics, and nominal SumW/Sumw2 in the six common
  files. The bounded odds-mode scan passed all 24 monotonicity, endpoint, and
  parent-total checks.
- No global HistoChecks setting was changed. The fail-fast gate is local to
  the corrected candidate workflow.
- Both corrected V closure fits and all four injections completed with fit
  status 0 and covQual 3; amplitude recovery was within 0.13 sigma. This
  validates the implementation, not its promotion: it worsens MadGraph and
  only modestly improves Powheg.

## q/g joint-source availability

- The completed q/g ROOT parents have pT, |eta|, PCBT, truth flavour, parton
  label, and GN2 probability status, but no joint CvsLight-child × SV-state
  axes. The inspected campaign does not retain selected-probe Zll ntuples
  from which to create the missing table.
- The separate flavour-origin builder exited on an invalid selected
  electron bLep index (`-1/4`) in Run3 Pythia at entry 43140; its configured
  results directory is empty. That run's products are not used. The q/g
  decision uses only completed q/g inputs whose schemas were inspected.

## Candidate and combined fits

- No exact alpha_M fit was run. The M pair-composition source overpredicts
  the observed low-pT Herwig `lc+cl` movement, the SF projection is only a
  finite-response proxy, and no candidate data/MC quality histogram exists
  to break the alpha_M–SFc degeneracy.
- The corrected V exact fits and injections are the only new exact candidate
  fits in this continuation. No q/g auxiliary-mode fit was run because its
  joint source response is unavailable. No final combined shared-SFl fit was
  run because the q/g-to-C×V projection and light-universality choice remain
  unresolved.

## Maintained files and output safety

- No maintained Fit model/configuration source was changed. Analysis products,
  scripts, and reports are confined to this new continuation directory.
- The earlier campaign products and `/data` source files were read-only; no
  active campaign output was overwritten. Invalid derived W products carry
  explicit invalid-state suffixes; the raw first full-pass CSV is retained as
  provenance and its limitations are recorded in `w/WORKSTREAM_W_DECISION.md`.
