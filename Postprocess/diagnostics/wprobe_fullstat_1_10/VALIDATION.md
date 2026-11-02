# Source-study validation

Branch: `refactor/p2-full-architecture`.
HEAD: `ee89e95379bfc23b41bc7a1834a1e46db77c6ddf`.
The checkout already contained extensive maintained/untracked campaign work.
No reset, branch change, commit or production-config edit was made.

Changed for this task: the existing source scan and diagnostic plot scripts,
the campaign README, and `tests/test_wprobe_fullstat_source.py`. Generated
source contracts, sufficient-statistic tables, support tables, plots and
decision reports live in this diagnostic directory. No essential production
physics implementation was added to generated output.

Validation commands are in README.md. Results:

* Exact extraction of 24 signal ROOT objects across Sherpa, PP and PH.
* 36 source representations; 702,000 signed-support rows.
* Source extraction and table writing: 172.488 s, ROOT 6.37.01.
* Baseline/flavour/pT/PCBT marginal content and SumW2 accounting passed.
  Maximum absolute discrepancy: 6.781192496e-9.
* Populated matching-count domain checked independently on the three real
  reconstruction truth parents: only -1,0,1,2; no populated invalid flow.
  Sherpa's populated value is -1 (unavailable).
* 19 focused tests passed in 2.059 s: truth mapping, ordered groups, source
  ratio/SumW2 errors, signed N_eff, scalar definitions, invalid handling,
  LH≠HL, SV validity/coarsening, exact source edges, exhaustive signed grids,
  rejection of negative probability-like contrasts, proxy reweighting and its
  shared-denominator covariance checked against numerical derivatives,
  data-safe axes, ROOT
  projection/marginal/SumW2 validation and repeated physical W attachments.
* Syntax compilation passed for both diagnostic scripts and the new test.
* All 29 required base artifacts exist and are nonempty; additional common-
  support/local-comparison/sign-audit and proxy-mixture decomposition tables
  are included. Five frozen models are also recorded in FROZEN_CANDIDATES.csv.
* 26 diagnostic plots generated; ordered lc/cl plot visually inspected.
* `git diff --check` passed.

Fit environment was initialised with `cd Fit; source setup.sh`; its log is
`logs/fit_setup.log`. W00 config generation was then tested with the existing
matching ROOT/Python39 environment; it failed explicitly on the unpublished
electron WMax90/CvsB light-reference histogram. See
`logs/W00_availability.log` for the exact file/histogram and command context.
No broad rebuild was started to bypass that failure.

W00 fit runs: 0. Candidate fit runs: 0. FastFrames/merge/Postprocess production
runs: 0. Thresholds were chosen from source-bin edges and source composition/
support, never fitted SF closure.
