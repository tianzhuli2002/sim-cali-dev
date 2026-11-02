# Configuration and workflow implementation report

## Scope and live state

Work continued on branch `refactor/p2-full-architecture` in the dirty repository.
The initial status is retained in
`Fit/validation/config_refactor/before/git_status.txt`. Existing scientific
changes, campaign outputs and FastFrames physics were preserved. The installed
`ftag-simultaneous-calibration-physics` skill was used to protect the likelihood,
SF/AntiSF, parent-rate and source-routing contracts. No new calibration model,
W nuisance, region, pT boundary or generator choice was inferred from naming.
No expensive fits or production Postprocess campaigns were run for this refactor.

## Before → after

| Responsibility | Before | Implemented |
|---|---|---|
| Human configuration | Multiple generations, nested and legacy sections | Strict flat topology sections and exact keys |
| Parsing | Semantic INI translated through legacy-shaped state | Direct immutable typed `FitSettings` construction |
| Historical reproduction | Compatibility in normal parser | Explicit `legacy_settings` / `legacy_config` tool |
| Source selection | Exact registry, with corrected Sherpa campaign patch | Exact explicit roles, including calibrated SL/fixed DL |
| Zll mapping | Filename-centric generic mapper | Shared `MappedTemplate` owners and parent-preserving product |
| Generation | Separate data / alternative entry points | `genconfig --settings`, target dispatch for `--fit-plot` |
| Resolved output | YAML sidecar plus rendered config | Exact settings.ini + model.json + existing TREx config |
| Postprocess YAML | Job-oriented source and split sections | samples / projections / mappings; diagnostics separate |
| Paths | Multiple constructors | Existing deterministic `fit_paths` resolver shared by generation/plots |

The parser returns `FitSettings`, with frozen typed policy, rate, auxiliary and
source-model objects. Public mappings are read-only. A mutable cache is explicitly
non-physics runtime state; it cannot change the configured policies. Numerical
builders consume these typed values; raw ConfigParser stays inside parsing.
The statistical model is constructed before the TREx renderer. The renderer
serialises resolved blocks and makes no generator choice.

`profile` specifies ttbar/zll/combined scope only. SF policies, observation target,
sources, auxiliary splits and the light-65 policy remain explicit. The complete
public surface, defaults and required conditions are in `Fit/SETTINGS.md`.
`Fit/CONFIGURATION_DESIGN.md` records the implemented boundaries.

## Implemented and verified

### Canonical settings and physics preservation

Eleven maintained root INIs and the Herwig/corrected-Sherpa BNF3 validation INIs
were migrated. `[scale_factors]` remains mandatory and modular: b/c/l policies
are independent of profile. Strict parsing rejects unknown sections/keys/enums,
duplicate keys, invalid policies, bad grids, absent topology/source declarations
and irrelevant/conflicting light-65 fields. Boolean values are true/false only.
The parser does not accept historical exact1c/D1c model switches.

`light_65 = inherit|free|fixed|constrain|tie_to_70` makes the interval explicit.
Fixed defaults to unity; constrain requires a positive fractional sigma. **The
existing generic INI implementation constrains SF, not log SF.** The recent
October log-SF RooFit constraint and exact C×V/BottomCV65 response workspaces
remain campaign implementations. This refactor neither changes their prior nor
claims that they were already implemented by the generic INI generator.

The central reference's BNF3, A90/X90, AX0, b-lepton controls, m_lb and W parent
rate mathematical definitions are preserved. The new public configuration says
what their groupings and attachments do; campaign labels remain provenance.

### Source routing

`[samples]` owns exact topology-prefixed nominal, alternative, background and
data sources. Renaming a fit does not change sources. Combined topologies resolve
independently. Corrected Sherpa requires explicit calibrated and fixed component
roles matching its registered composite. The statistical builder splits these
samples before rendering and rejects any NF attachment to fixed DL samples.
This reproduces the earlier `split_corrected_sherpa_config.py` transformation.

Zll yield and template owners must be supplied together, or both default to the
nominal source. The nominal source equals the template owner. Different owners
resolve through the shared exact source contract, without substring inference.
Calibration denominators and nominal merged pseudo-data inputs use the yield
owner; conditional fit histograms use the mapped template product.

### Statistical-model equivalence

`Fit/validation/config_refactor/MODEL_EQUIVALENCE.csv` and JSON record **12 exact
passes**, including ttbar, Zll, combined, factorised validation variants and both
BNF3 generator references. Comparison is of complete statistical block dictionaries:
regions, samples, histogram paths, NF/SF attachments, numeric AntiSF formulae,
parameter definitions, MC-stat settings and rendering options. No numeric
coefficient or input path is normalised away. The corrected-Sherpa reference
includes its historical explicit component-splitting step.

Old snapshots and original paths are retained under `before/`. Both old and new
models use the same explicitly recorded validation root. Some historical roots
are absent, so those comparisons use retained 16_10 inputs as a declared
validation override; maintained production input paths were not silently changed.
One older threshold-0.90 Zll setting cannot build: required score histograms are
absent locally. It is reported INPUT_UNAVAILABLE, not passed or substituted.

### Focused validation

The final fast acceptance suite passes **44 tests with no skips or failures**.
Five additional targeted regression tests pass after adapting historical fixtures
to frozen settings and the canonical Postprocess keys.

### End-to-end real-input smoke

`smoke_config.py` builds the Zll alternative reference against real inputs:
24 regions, 96 samples, 84 NormFactors, **672 ROOT histogram references audited**.
The generated TREx config is audited before atomic publication. Exact input
settings bytes and model.json structure/AntiSF content are inspected. Outputs
are isolated under `Fit/validation/config_refactor/smoke/`.

### Postprocess and mapping

The default YAML and maintained Sherpa source YAML now describe samples and
projections. A contract test proves the default source and projection settings
are identical to their preserved pre-refactor counterparts. Production still
uses the same merge and compact projection implementations and atomic
publication. The required projection superset is deliberately retained; removing
optional objects would break existing campaign consumers without improving
configuration safety. Diagnostics have separate configuration and imports.

`runPostprocessing.py map-templates zll` implements the new explicit mapping
contract. For each flavour/pT/PCBT parent, contents and total Sumw2 equal the
yield owner's values. The template owner supplies the conditional SV distribution
and auxiliary-category fractions. All score/HIER3 children share the **unsplit
parent** scale. Non-fit projections belong to the yield owner. This new product
is not asserted equivalent to the old diagnostic mapper's per-child rescaling.
Existing mapped production files were not modified.

Mapping checks exact parent identity and axes, required parents, finite Sumw/
Sumw2, nonnegative bins, denominators and staged closure, then atomically publishes.
Tests cover deterministic contents, conditional fractions, parent/error closure,
missing parents, non-finite/negative bins, incompatible axes, invalid denominators
and preservation of existing output on failure. A small extracted real Sherpa/
MadGraph **100–90 light, 20–40 GeV** parent also passes. Its explicit numerical
results are in `mapping_smoke/result.json`.

## Partially validated / genuine limitations

- Full real tagged-child mapping is **not approved**: trial charm and light
  tagged SV parents contained negative high-SV tail bins (e.g. charm C-low bin
  18, −0.3029104661; light unsplit bin 22, −0.1406696699). The mapper correctly
  rejects them. No clipping, rebinning or zero substitution was introduced.
  A production decision about signed tails requires explicit physics treatment.
- The threshold-0.90 older Zll score setting lacks its requested local inputs.
- Nominal historical input roots are not all mounted; equivalence uses explicit
  shared validation roots recorded in the CSV. These are not production defaults.
- Existing mixed-coordinate combined references retain their previous statistical
  model; preservation does not newly validate GN2Flip→direct SF transfer.
- Full campaign closure fits and TREx execution were unnecessary for dictionary-
  identical models and were not rerun. Protected pseudo-data execution is retained
  and its order remains explicit, but no new full closure fit was performed.
- Broad repository regression results include historical fixture/input and
  projection failures; see the machine-readable test results. No claim of an
  entirely green scientific repository is made. The final broad run exercised **301 tests: 0 assertion failures, 14 errors, no
skips**, with one explicitly excluded slow diagnostic test. Four earlier
migration issues were repaired and their targeted tests pass. The remaining
errors concern absent historical fixtures, external dataset inventory assumptions
and unchanged synthetic projection contracts. One particularly slow legacy
  W-observation attachment test was interrupted after several CPU minutes and
  excluded from the subsequent broad run; the targeted acceptance tests cover
  production routing and exact complete-model equality instead.

The remaining broad failures divide into seven missing historical campaign
fixture checks, two external dataset-inventory format checks, and five synthetic
projection checks (two missing raw-GN2 truth parents and three Zll closure/invalid-
category checks). These are not bypassed or repaired by changing calibration
semantics in this configuration task.

## Legacy handling, removals and deliberately retained complexity

`LEGACY_ARCHIVE.csv` records **18 byte-preserving moves** of superseded root
settings to `Fit/settings/legacy/pre_canonical/`, caller checks and original
relative-path base. Dated campaigns/results and existing nested example fixtures
remain recoverable. `SETTING_MIGRATION.csv` and `KEY_MIGRATION.csv` map maintained
paths and keys. Explicit historical generation uses `legacy_config`; there is
no normal-parser compatibility fallback or recurring deprecation warning.

Removed from the active path: INI translation and argparse-like intermediate
state; mandatory YAML resolved sidecar; genconfigalt and maphisto console entry
points (including their verified generated stubs in Fit/.venv/bin); duplicated mapping-name dictionary; eager diagnostic job imports;
duplicate path-construction logic. `DEAD_CODE_AUDIT.csv` records classification,
action and caller evidence. `FALLBACK_AUDIT.csv` records the source/path/default
boundaries. No unique historical numerical builder was deleted.

Legacy numerical constructors and read-only compatibility properties remain
where historical campaign/test callers require their distinct mathematics.
Diagnostic R1c/D1c/ordered-observation implementations are not accepted as normal
production settings; the D1c renderer import is lazy and guarded. Old generic
MapHisto remains an explicit diagnostic module. pT binning remains an explicit analysis choice; FastFrames axes and projection
contracts were not rewritten into a new shared C++/Python framework. No generic workflow engine,
settings hash paths, schema versions or broad migration framework was added.

## Main implementation paths

- Fit parsing/policies: `Fit/src/config_tools/arguments_utils.py`, `fit_settings.py`,
  `parameter_policy.py`; explicit historical loader: `legacy_settings.py`, `legacy_config.py`.
- Build/render/workflow: `trex_model.py`, `source_model.py`, `generate_config.py`,
  `workflow_tools/genconfig_alt.py`; output ownership: `fit_paths.py`, `model_artifact.py`.
- Shared identities: `selection_catalogue.py`, `sample_naming.py`, `template_mapping.py`.
- Postprocess: `postprocess_context.py`, `postprocess_jobs.py`, `mapped_templates.py`,
  `postprocess_diagnostic_jobs.py`, `postprocess_legacy.py`, production/diagnostic YAML, including the maintained score-study override.
- Acceptance tests: `tests/test_canonical_configuration.py`, `test_mapped_templates.py`;
  historical tests explicitly use historical parsing and preserved fixtures.
- Documentation: root README, `Fit/README.md`, `Fit/SETTINGS.md`,
  `Fit/CONFIGURATION_DESIGN.md`, `Postprocess/README.md`.

## Exact normal commands

From repository root, after initialising the Fit ROOT environment:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
cd ..
python3 Postprocess/runPostprocessing.py merge ttbar
python3 Postprocess/runPostprocessing.py make-inputs ttbar
python3 Postprocess/runPostprocessing.py check ttbar --stage inputs
python3 Postprocess/runPostprocessing.py merge zll
python3 Postprocess/runPostprocessing.py make-inputs zll
python3 Postprocess/runPostprocessing.py check zll --stage inputs
# Only for explicitly declared different owners and validated nonnegative inputs:
python3 Postprocess/runPostprocessing.py map-templates zll
cd Fit
genconfig --settings settings_combined.ini --dry-run
genconfig --settings settings_combined.ini
genconfig --settings settings_combined.ini --fit-plot
genconfig --settings settings/ttbar_sherpa_validation.ini --fit-plot
plotsf --settings settings_combined.ini
plotdiagnostics --settings settings/ttbar_sherpa_validation.ini
```

`--dry-run` parses/resolves only; normal config generation performs actual ROOT
input/model audits. `--verbose` exposes detailed generation. All derived paths
come from the explicit output root and the existing fit identity resolver.

## Reproduce validation

From Fit after setup, preserve the inherited ROOT PYTHONPATH:

```bash
export PYTHONPATH=/home/leet/FF/sim_cali_test/Postprocess:${PYTHONPATH}
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/run_focused.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/compare_models.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/smoke_config.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/mapping_real_smoke.py
# Recorded broad regression (excludes one expensive historical attachment test):
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/run_regression.py
# Complete repository suite, including historical/external-fixture tests:
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python -m unittest discover -s ../tests -p 'test_*.py' -v
cd ..
git diff --check
```

`FOCUSED_TEST_RESULTS.json`, `REGRESSION_TEST_RESULTS.json`, the equivalence CSV
and real-mapping JSON provide the recorded numerical outcomes. The initial
status and before models are retained to separate this task from pre-existing
working-tree changes.
