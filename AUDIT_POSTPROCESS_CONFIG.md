# Postprocessing and TRExFitter workflow audit

Audit date: 2026-07-23  
Branch: `tim_revamp_merge_sdellasa_main`

## 1. Executive summary

The maintained workflow is scientifically coherent at the ROOT-template and
configuration-generation levels after the changes documented here. The
literal pT contract is now implemented once in Python and once in the C++ ROOT
backend: intervals are `[low, high)`, exact axis edges are required, underflow
and overflow are excluded, and the only open-final-bin mode is the explicit
`overflow: include_final`, which produces a `toinf` name. Synthetic TH2 and
TH3 tests cover axes ending at 400, axes extending beyond 400, exact edges,
regular contents above 400, overflow, W1/W2 independence, nonuniform bins and
strict-domain closure.

Generated split ROOT files are fresh transactional products. Running the
writer twice leaves one cycle per key, identical contents/errors, and no stale
key from an earlier region inventory. The independent validator compares
stored projections with their parents bin-by-bin, including bin edges and
errors.

The generated ttbar model is large but internally structured: the audited
representative configuration has 416 regions, 3944 samples, 186 NormFactor
blocks and 30 distinct shared `Norm_W` parameters. A representative
`Norm_W_lcl` resolves to 114 sample blocks across 38 PCBT regions; `Norm_W_lb`
and `Norm_W_bl` each resolve to 38 samples across the same 38 regions. Thus the
common W rate is not independently floated per PCBT category. The generator
now rejects duplicate parameters, PCBT-specific `Norm_W` names, dangling
sample/region references and a supposedly shared `Norm_W` that resolves to
fewer than two regions. The resulting parameter map is machine-readable.

Anti-SF coefficients close numerically and no fundamental WP100 SF is emitted.
Increasing expression precision reduced the worst all-SF=1 rendered anti-SF
deviation from `3.52e-6` to `2.10e-12` in the combined representative config,
without changing region, sample or parameter inventories.

The most important live-output finding is a stale Zll alternative-MC
workspace. Its 32 HistFactory XML data references exist, but the pseudo-data
metadata timestamp is about four minutes later than `model.root`. The current
XML-referenced ROOT total is `20,924,023.0`, while workspace `obsData` is
`20,924,023.864261374`. This workspace was built before the pseudo-data
transformation and must not be used for closure claims. The code now validates
XML object fingerprints, `_orig` preservation, and workspace/ROOT total
agreement, and directs the user to rerun cleanly as `h -> pseudo-data -> w`.

Two genuine risks remain. First, active generated configs contain no
`Systematic:` blocks; the model is statistical-only apart from explicit
parameters unless this is a deliberate current analysis choice. Second,
`Fit/setup.sh` requests `StatAnalysis,0.7,latest`; repeated setup invocations
were observed to expose different/stale ROOT environments. Neither point was
silently changed because the intended systematic inventory and release pin
cannot be inferred safely.

## 2. End-to-end workflow

```text
FastFrames campaign YAML
  -> raw per-job ROOT files
  -> Postprocess job 1: exact configured sample grouping + hadd
  -> results/all/<sample>.root, NOSYS/<region>/<parent histogram>
  -> Postprocess job 3: C++ pT/secondary-variable projections
  -> temporary fresh ROOT file + independent closure validation
  -> atomic results/splitByPt/<sample>.root
  -> genconfig(settings INI + sim_calib YAML + CDI + ROOT efficiencies)
  -> generated-configs/<human fit name>.config
  -> trex-fit.sh CONFIG h
  -> trex-output-*/<fit>/Histograms/*_histos.root
  -> alternative expectation is already selected/scaled by config sample blocks
  -> trexpseudodata (canonical + _regBin; preserve _orig; atomic replacement)
  -> trex-fit.sh CONFIG w
  -> HistFactory channel XML + combined XML + model.root/RooWorkspace
  -> trex-fit.sh CONFIG f and/or d
  -> fit results, YAML/PNG region plots
  -> plotsf / plotsfcompare / plotcorr / plotnftruth / SFl summary tools
```

The pseudo-data command does not construct the alternative expectation. The
config routes the requested alternative samples into the data-like templates
during `h`; pseudo-data then deterministically transforms that expectation.
Rerunning `h` after pseudo-data discards the transformation, while running `w`
before it freezes the wrong dataset into the workspace.

## 3. Active entry points and job inventory

### Postprocess

The only maintained public runner is
`python3 Postprocess/runPostprocessing.py JOB TOPOLOGY`. It accepts `ttbar` or
`zll`; `combined` is a Fit profile that consumes both products, not a third
postprocessing implementation. Dispatch and return-code propagation are in
`Postprocess/runPostprocessing.py:17-64`; the single job table is
`Postprocess/postprocess_jobs.py:344-357`.

| Job | Name | Topology | Product |
|---:|---|---|---|
| 1 | merge | ttbar, zll | exact merged files under `all/`; Condor by default, local optional |
| 2 | flavour-fractions | ttbar, zll | ROOT plus PNG/PDF flavour-fraction diagnostics |
| 3 | pt-split | ttbar, zll | validated templates under `splitByPt/`; Zll also retains pT x abs-eta |
| 4 | sv-mass | ttbar, zll | focused per-flavour SV-mass plots |
| 5 | plots | ttbar, zll | TREx prefit diagnostic plots |
| 6 | check-outputs | ttbar, zll | configured merged-file validation |
| 7 | per-flavour | ttbar, zll | broad per-flavour diagnostics |
| 8 | alt-nom-plots | ttbar, zll | named nominal/alternative comparison profile |
| 10 | flavour-yields | zll | nominal/alternative flavour yields |

Job 9 is not active. The former separate Zll runner and standalone C++ job
wrappers have no remaining active caller; their distinct functionality is
covered by the table above and the common C++ class.

### Fit

Installed CLIs are declared at `Fit/pyproject.toml:20-30`:

| Command | Purpose |
|---|---|
| `genconfig` | validate settings and render one deterministic TREx config |
| `genconfigalt` | canonical alternative-MC `genconfig -> h -> pseudo -> w/f` workflow |
| `simcali-settings` | validate active INI settings without ROOT |
| `trexpseudodata` | deterministic `round` or `asimov` conversion and XML/workspace validation |
| `plotsf`, `plotsfcompare` | SF result and comparison plots |
| `plotcorr` | exact fit correlation plot |
| `maphisto` | diagnostic ROOT histogram mapping |
| `sfltransfer` | fixed-rate or profiled shared-`Norm_W` SFl comparison |
| `plotnftruth` | fitted NormFactor/truth comparison |

`Fit/trex-fit.sh` is the exact local TREx wrapper. It uses explicit local build
paths, returns subprocess failures, and does not wildcard-discover outputs.

## 4. Current configuration model

Postprocessing has one source of truth,
`Postprocess/configs/postprocess.yml:1-123`. It defines raw inputs, exact merged
sample filenames, output subdirectories, job-specific inputs, and two schemes:

- common: 20-40, 40-60, 60-140, 140-400;
- Zll native: 20-50, 50-100, 100-150, 150-300.

Both currently use strict flow exclusion. Zll job 3 writes common and native
schemes; no 300-500 analysis bin is generated.

Fit settings use one validated INI format. The 30 maintained top-level files
are:

```text
settings_combined.ini
settings_combined_alt.ini
settings_combined_alt_truthcl.ini
settings_combined_direct.ini
settings_combined_tau100.ini
settings_ttbar_sl_65GN2_100mlb.ini
settings_ttbar_sl_65GN2_100mlb_tau100.ini
settings_ttbar_sl_alt_100mlb.ini
settings_ttbar_sl_alt_100mlb_run2.ini
settings_ttbar_sl_alt_100mlb_run2_plotsimon.ini
settings_ttbar_sl_alt_65GN2_100GN2.ini
settings_ttbar_sl_alt_65GN2_100mlb.ini
settings_ttbar_sl_alt_65GN2_100mlb_noMergelcl.ini
settings_ttbar_sl_alt_65GN2_100mlb_tau100.ini
settings_zll.ini
settings_zll_Flip.ini
settings_zll_Flip_alt.ini
settings_zll_Flip_alt_fixSFbc.ini
settings_zll_Flip_alt_truthSFbc.ini
settings_zll_Flip_alt_truthSFbc_100GN2.ini
settings_zll_Flip_alt_truthSFbc_100GN2_alt.ini
settings_zll_Flip_alt_truthSFbc_65GN2.ini
settings_zll_Flip_alt_truthSFbc_constrainNFb.ini
settings_zll_Flip_alt_truthSFbc_constrainNFb_tau5.ini
settings_zll_Flip_alt_truthSFbc_constrainNFc_tau5.ini
settings_zll_Flip_alt_truthSFbc_truthNFb.ini
settings_zll_Flip_alt_truthSFbc_truthNFc.ini
settings_zll_Flip_alt_truthSFbc_truthNFl.ini
settings_zll_alt_truthSFbc.ini
settings_zll_alt_truthSFbc_65GN2.ini
```

Superseded formats are isolated in `Fit/settings/legacy/` and are deliberately
not accepted by current validation. INI settings define the human fit name,
target/profile, reconstruction, tagger/WPs, inputs/outputs, samples, pT bins,
SF/NF policy, split policy, CDI files and plot settings. The topology YAML is a
human-readable TREx block template; derived regions, samples, parameter names
and anti-SF expressions are generated once and structurally audited before use
(`Fit/src/config_tools/generate_config.py:87-116`).

## 5. Transition audit

| Transition | Producer / consumer | Naming and ROOT layout | Destructive / idempotent | Test |
|---|---|---|---|---|
| raw -> `all/` | job 1 merge / jobs 2-8 and Fit | configured filename; `NOSYS/<region>/<hist>` | temp output plus atomic replacement; failed `hadd` propagates | merge/context tests |
| `all/` -> `splitByPt/` | `run_split` / config generator | `pTSplits/<region>/<observable>_ptLOWtoHIGH_<region>`; open mode uses `toinf` | fresh temp ROOT, validate, atomic replace; stale keys cannot survive | TH2/TH3 and transaction tests |
| ROOT + settings -> `.config` | `genconfig` / TREx | explicit Job/Fit/Region/Sample/NormFactor blocks | deterministic overwrite; repeated input is byte-identical | settings/config/snapshot tests |
| config -> `Histograms/` | TREx `h` / pseudo and `w` | flat or one-wrapper nested TREx layout | TREx product; must rerun cleanly before pseudo | ROOT layout tests |
| histograms -> pseudo | `trexpseudodata` / HistFactory XML | `_orig` preserved; canonical and `_regBin` independently transformed | temp copy, `kOverwrite`, metadata, atomic replace; double application rejected | flat/nested/negative/flow tests |
| pseudo -> XML/workspace | TREx `w` / fit | XML exact `InputFile/HistoPath/HistoName`, usually `_regBin`; `combined/obsData` | rebuild required after any pseudo change | XML fingerprint and RooWorkspace total test |
| workspace -> fit/plots | TREx `f`,`d` / plot CLIs | exact human fit output path, YAML plus PNG | output-producing; no stale-directory guessing | parser/plot calculation tests; full production fit not rerun |

Every audited ROOT handle is closed in `finally` or immediately after use.
Objects that outlive input files are cloned/detached. The production split
indexes one source scan for its operations rather than reopening the file per
histogram. Pseudo-data uses one compiled C++ pass over cells rather than Python
bin loops.

## 6. Findings

### Critical

#### C1. Existing Zll closure workspace contains pre-pseudo data

- Location: generated
  `Fit/trex-output-sim-zll/SIM_CAL_GN2Flip_PCBT_HyPER_zll_Flip_alt_truthSFbc_100GN2_alt`;
  validator at `Fit/src/root_tools/trex_pseudodata.py:136-297`.
- Observed: 32 XML `<Data>` objects exist, but `model.root` has timestamp
  2026-07-22 08:57:59 UTC and pseudo metadata is 2026-07-22 09:02:10 UTC.
  XML ROOT data total is `20,924,023.0`; workspace `obsData` is
  `20,924,023.864261374` (difference `0.864261374`).
- Consequence: that workspace did not fit the integerised pseudo-data now
  visible in the histogram files; closure conclusions from it are invalid.
- Resolution: implemented XML fingerprint, metadata, `_orig`, and workspace
  total validation. The generated output itself was not modified. It must be
  rebuilt from clean `h`, then pseudo-data, then `w`.

### High

#### H1. Ambiguous final-bin overflow policy

- Location: C++ selector `PostprocessingPtIntervals.h:40-88`; Python selector
  `Fit/src/config_tools/pt_intervals.py:48-88`; dispatch
  `Postprocess/postprocess_split.py:168-188`.
- Observed: historical code could make `140to400` include overflow when the
  axis ended at 400.
- Consequence: a nominally finite SF parameter could constrain `pT >= 140`,
  mixing out-of-range events and changing efficiencies/yields.
- Resolution: implemented strict `[low,high)` default independent of parent
  xmax, plus explicit `[low,+inf)`/`toinf` mode. Regression tests cover TH2,
  TH3, overflow and regular bins above 400.

#### H2. `_regBin` and `_orig` policy was not protected end-to-end

- Location: `Fit/src/root_tools/trex_pseudodata.py:169-297` and flat writer.
- Observed: HistFactory XML reads `_regBin`; older metadata in the live output
  listed `_orig`, canonical and `_regBin` as changed. `_regBin` may differ in
  binning from the canonical histogram.
- Consequence: changing only the canonical histogram does not change fitted
  data; copying bins blindly can corrupt a nontrivial TREx regularisation.
- Resolution: implemented. `_orig` is fingerprinted and preserved. Canonical
  and `_regBin` are transformed independently in their own binning. Every XML
  reference must match recorded post-transform content/errors.

#### H3. Active model has no explicit systematic blocks

- Location: `Fit/sim_calib_zll.yaml:132` (commented example) and generated
  representative configs (zero `Systematic:` blocks).
- Observed: explicit SF/NF parameters and MC statistical treatment exist, but
  no active experimental/modelling systematic block was generated.
- Consequence: fit uncertainties are not a complete calibration uncertainty
  unless a statistical-only fit is explicitly intended.
- Resolution: not implemented; the intended systematic inventory cannot be
  inferred. Before physics results, either document this as a statistical-only
  study or configure the reviewed systematics explicitly.

#### H4. Anti-SF expression serialization lost visible closure precision

- Location: `Fit/src/config_tools/antisf_policy.py:29-105,157-186` and yield
  integration `Fit/src/config_tools/yield_io.py:54-60`.
- Observed: coefficients were rendered with six decimal places. Worst unity
  closure deviation was `1.41e-6` (ttbar) and `3.52e-6` (combined).
- Consequence: small artificial tagged/fail non-unitarity entered the model.
- Resolution: implemented immediate yield/efficiency closure validation and
  12-significant-digit expression coefficients. Deviations are now
  `6.68e-12` and `2.10e-12`. The physical SV-mass underflow is explicitly
  included as the no-reconstructed-SV category; overflow is excluded.

### Medium

#### M1. NormFactor sharing was inspectable only by reading thousands of blocks

- Location: `Fit/src/config_tools/config_audit.py:30-172`.
- Observed: names are pT-cell and flavour-family specific, not PCBT specific,
  but there was no generated attachment map or singleton guard.
- Consequence: an accidental per-category rate could absorb SFl migration.
- Resolution: implemented machine-readable parameter-to-pattern/sample/region
  map, duplicate detection, and sharing guards. Fixed and profiled SFl studies
  now use distinct explicit modes (`sfl_transfer_validation.py:311-341`).

#### M2. Fixed-rate transfer was liable to be over-interpreted

- Location: `Fit/src/workflow_tools/sfl_transfer_validation.py:287-341`.
- Observed: only a fixed-`Norm_W=1` technical comparison was explicit.
- Consequence: it tests CDI mapping and migration but cannot establish better
  data description when W normalization is mismodelled.
- Resolution: implemented `--study fixed` (`hw`) and `--study profiled`
  (`hwfd`). Profiled variants retain identical floating shared `Norm_W`
  inventories and differ only in SFl central values/output identity. Full
  production fits were not launched during this audit.

#### M3. One-bin counting regions were labelled as SV-mass shapes

- Location: `Fit/src/config_tools/region_renderer.py:271-281`.
- Observed: regions with `Binning: -1000,26000` had an SV-mass title.
- Consequence: a single yield point could be presented as a shape measurement.
- Resolution: implemented `Event yield` for one-bin PCBT regions. Three-bin
  WP100 regions retain the SV-mass title.

#### M4. Fit environment selection is not reproducibly pinned

- Location: `Fit/setup.sh` StatAnalysis setup.
- Observed: repeated setup invocations exposed ROOT 6.38.02 in one shell and
  stale 2026-07-20 paths/no importable ROOT in another. The default Miniforge
  Python imported ROOT 6.37.01 consistently during this audit.
- Consequence: ROOT-dependent tests can be skipped accidentally or run against
  a different ABI/release.
- Resolution: not implemented. Pin the reviewed StatAnalysis/ROOT release once
  the production release is confirmed; do not use a guessed pin.

#### M5. Region count is high and ordered W1/W2 symmetry is unproven

- Location: PCBT Cartesian generation
  `Fit/src/config_tools/region_renderer.py:135-172` and pT pair generation.
- Observed: 416 ttbar regions, dominated by ordered PCBT/pT cells.
- Consequence: many one-bin diagnostic plots and a large model/runtime.
- Resolution: not reduced. W1 and W2 are named/selected as ordered objects and
  physical exchangeability was not established. Merging without a selection
  symmetry proof could discard information. Automatic SFl summary/ranking and
  heatmap tools should be preferred over presenting every TREx plot.

### Low

#### L1. Generated artifacts existed under maintained source directories

- Location: untracked `Postprocess/PostprocessingCpp/plots/`, `__pycache__`,
  `.pyc` and ACLiC products.
- Consequence: noisy inventories and risk of reviewing stale products.
- Resolution: 65 untracked plot files and generated caches were moved to the
  desktop trash. They are recoverable; no tracked source or ROOT input was
  removed.

#### L2. Dry-run output omitted several resolved physics choices

- Location: `Fit/src/config_tools/generate_config.py:32-70`.
- Resolution: implemented output of exact input/output paths, half-open pT
  intervals, WPs, observed/nominal sample routing, parameter policies and
  region-split policy.

## 7. Region, sample and parameter audit

Representative generated inventories before/after the changes are identical:

| Profile | Regions | Samples | NormFactor blocks | distinct `Norm_W` |
|---|---:|---:|---:|---:|
| ttbar | 416 | 3944 | 186 | 30 |
| Zll | 24 | 96 | 84 | 0 |
| combined | 440 | 4040 | 198 | 30 |

The 30 W parameters are three flavour policies (`lcl`, `lb`, `bl`) for ten
unordered pT cells. `lcl` coherently merges `ll`, `lc` and `cl`; `lb` and `bl`
remain ordered. Other heavy pairs are handled by their SF policy and are not
given an unreviewed free per-PCBT rate. The generated comparison validator
requires unity-SFl and CDI-SFl hypotheses to have identical Region, Sample and
NormFactor inventories.

No generated region or sample reference is dangling. Duplicate Region, Sample
or NormFactor names are fatal. Shared-SF pT definitions originate from the
same canonical interval collection, so combined ttbar/Zll regions cannot
silently attach incompatible labels to one parameter.

## 8. Anti-SF and pseudo-data numerical checks

For every tested active flavour/pT cell:

- tagged efficiencies plus fail efficiency close to one;
- all tagged SFs set to one produce anti-SF one;
- denominator and fail efficiency must be finite and positive;
- WP100 is the derived fail category, not a fundamental `SF*_WP100`;
- formula variables and coefficients parse back to the generated values;
- pT integration uses exact coordinate edges and strict flow exclusion;
- observable-yield integration explicitly includes SV-mass underflow and
  excludes overflow.

Pseudo-data `round` uses C++ `std::lround` (nearest integer, half away from
zero) and Poisson errors `sqrt(N)`. `asimov` preserves expected contents and
uses the documented expected-count errors. Negative bins are fatal by default;
clamping requires an explicit option. Flow cells are excluded by default.
There is no random toy mode.

## 9. Removed or deprecated code

The current branch removes the separate ttbar/Zll postprocessing runners,
standalone C++ pT/flavour wrapper mains, old pseudo-data Python/Bash scripts,
old plotting entry points, obsolete settings from the active directory, and
duplicate settings/sample utilities. Caller searches found no remaining active
references; unique behavior is covered by the maintained runner, package CLIs
and legacy settings directory. No additional physics interface was retained as
a compatibility alias.

## 10. Tests and commands

Added or materially extended tests cover:

- Python interval-to-bin and label policy;
- C++ TH2 and TH3 strict/open splitting, W1/W2 independence and closure;
- repeated transactional writing, one key cycle and stale-key removal;
- anti-SF coefficient, formula and WP100 behavior;
- config duplicate/dangling/`Norm_W` sharing semantics;
- one-bin presentation title;
- flat/nested pseudo-data, independent `_regBin`, preserved `_orig`, negative
  and flow policy, XML extraction/fingerprints;
- synthetic RooWorkspace `obsData` total match and mismatch;
- fixed versus profiled SFl workflow policy.

Commands used and final outcomes:

```bash
PYTHONPATH=Postprocess:Fit/src MPLCONFIGDIR=/tmp/matplotlib \
python3 -m unittest discover -s Postprocess/tests -p 'test_*.py' -v

cd Fit
PYTHONPATH=src MPLCONFIGDIR=/tmp/matplotlib \
python -m unittest discover -s tests -p 'test_*.py' -v

PYTHONPATH=src python -m workflow_tools.sfl_transfer_validation \
  --base-settings settings_ttbar_sl_65GN2_100mlb.ini \
  --output-dir /tmp/sfl-transfer-profiled-audit \
  --study profiled --dry-run

python -m py_compile <changed Python modules>
git diff --check
```

- Postprocess suite: 21 tests passed in 25.3 s; 0 skipped.
- Fit suite: 79 tests passed in 1.47 s; 0 skipped. ROOT-backed TH1/TH2/TH3,
  pseudo-data and RooWorkspace tests executed rather than skipping.
- Python compilation: passed for all Python files under `Postprocess/`,
  `Fit/src/`, `Fit/tests/` and `Fit/tools/`.
- CLI help: passed for the Postprocess runner and all ten installed Fit CLIs.
- Active settings validation: all 30 maintained top-level INI files passed.
- Fixed and profiled SFl generation dry-runs: passed; 30 `Norm_W` parameters
  fixed in the technical study and the identical 30 floated in the profiled
  study.
- `git diff --check`: passed.
- Full production TREx `h/w/f/d`: skipped because the available representative
  model has 416 regions and the live Zll workspace must first be regenerated
  from a clean `h` product; exact commands are documented above and in
  `Fit/README.md`.

Representative ttbar, Zll and combined configs were rendered twice from
stable inputs and were byte-identical. Enhanced structural audit passed for
all three. The only numerical config changes were the intended anti-SF
precision improvement; one-bin title changes are presentation-only. Counts,
sample routing, pT edges, NormFactor inventory and histogram paths were
unchanged.

## 11. Remaining risks and unresolved questions

1. Confirm and configure the production systematic inventory before quoting
   total uncertainties.
2. Confirm a pinned StatAnalysis/ROOT release and replace `latest`.
3. Rebuild the identified Zll alternative-MC output in the required order and
   run the new XML/workspace validator before interpreting its fit.
4. Run the full profiled unity/CDI SFl fits and compare NLL, residuals,
   category fractions, fitted `Norm_W`, pulls and correlations. Dry-run proves
   config equivalence and parameter sharing, not the physics outcome.
5. A full production TREx `h/w/f/d` rerun was intentionally not launched for
   the 416-region model. ROOT-level, config-level and synthetic workspace
   validation are complete; production fit runtime and numerical minimization
   remain campaign validation.
6. Do not merge ordered W1/W2 regions until selection symmetry and equivalent
   sample composition are demonstrated numerically.
