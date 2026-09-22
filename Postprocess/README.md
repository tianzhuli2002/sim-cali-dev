# Postprocess operator workflow

Run the maintained production chain from the repository root. FastFrames
production is upstream; these commands merge compact parents, project exact
Fit inputs, and run the configured checks:

```bash
python Postprocess/runPostprocessing.py merge ttbar
python Postprocess/runPostprocessing.py make-inputs ttbar
python Postprocess/runPostprocessing.py check ttbar --stage inputs
```

The Zll equivalent is:

```bash
python Postprocess/runPostprocessing.py merge zll
python Postprocess/runPostprocessing.py make-inputs zll
python Postprocess/runPostprocessing.py check zll --stage inputs
```

Use `python Postprocess/runPostprocessing.py --list-jobs` for production
operations. The maintained diagnostics are exposed through `runDiagnostics.py`;
historical implementations are retained under `Postprocess/legacy/` for
reproduction. Focused small-real-subset validation is exposed by
`runPhysicsValidation.py`.

## Repository roles

**PRODUCTION**

`merge`, `make-inputs`, and `check` are the production Postprocess jobs. They
write or validate the merged `all/` and final `splitByPt/` products consumed by
Fit.

**MAINTAINED DIAGNOSTICS**

The current optional diagnostics are `flavour-fractions`, `sv-mass`,
`per-flavour-plots`, `alt-nom`, `flavour-yields`, `b-enh-diagnostics`, and
`probe-diagnostics`. The maintained b-enhanced implementation is
`diagnostics/b_enhanced.py` with renderer `diagnostics/render_b_enhanced.py`.

**ACTIVE STUDIES**

`probe-score-plots` and `score-study`, together with their score-study modules
under `diagnostics/`, are current development/study jobs. They are read-only
diagnostic products and are not production Fit inputs.

**LEGACY**

Historical Postprocess implementations retained for reproduction live under
`Postprocess/legacy/`; historical Fit settings live under
`Fit/settings/legacy/`. They are not selected by the maintained diagnostic
registry.

## Files and ownership

`output_root` in `configs/postprocess.yml` is the single output location:

```text
<output_root>/
|-- all/             merged FastFrames outputs
|-- splitByPt/       final and only Fit-input ROOT files
|-- diagnostics/     CSV tables and plots
`-- logs/            local run logs
```

FastFrames owns event cleaning, object definitions, HyPER assignment, valid
`bLep`, `bHad`, `W1`, and `W2` objects, the fixed `bHad` PCBT 65-0 requirement,
base regions, systematics, and sparse parents. Postprocess owns exact shard
merging, pT/secondary splitting, derived W-jet anti-tag projections, closure
checks, diagnostics, and atomic publication. The job registry and dispatch
facade are in `postprocess_jobs.py`; production orchestration is in
`postprocess_production.py`; read-only merged/split validation is in
`postprocess_validation.py`. The compact projection facade remains in
`compact_projection.py`, with topology-independent mechanics in
`projection_core.py` and ttbar/W and Zll implementations in
`ttbar_projection.py` and `zll_projection.py`. Fit consumes only a selection
token and exact paths in `splitByPt`; it does not interpret score thresholds.

The calibrated probe is `bLep`. `bHad` remains the fixed tight selector and is
not a second calibration probe.

## b-enhanced selections

The shared catalogue is `../selection_catalogue.py`. Only `base` and `WAnti90`
are Fit-approved. The other rows remain available for diagnostic comparisons,
but are not projected as maintained Fit children:

| Token | Exact definition | ROOT region |
|---|---|---|
| `base` | no derived cut | `Electron_basic_final_HyPER_B` |
| `WAnti90` | `w_max < -1.34` | `Electron_basic_final_HyPER_B_WAnti90` |
| `WAnti85` | `w_max < -0.378` | diagnostic-only |
| `WAnti77` | `w_max < 0.844` | diagnostic-only |
| `WAntiAsym90_77` | `w_min < -1.34` and `w_max < 0.844` | diagnostic-only |

`BHad6` (`bHad > 6`) and `BHad6_WAntiAsym90_77` (that cut plus the
asymmetric W-jet anti-tag) are diagnostic-only and are not projected into Fit
inputs. Comparisons are strict: equality fails. Invalid sentinels, NaN, and
infinity fail every derived selection.

The maintained ttbar split set is configured by
`jobs.split.ttbar.derived_selections`; the current value is `[base, WAnti90]`.
Both families are written in one source-file pass. A selection must be
Fit-approved and supported by the compact parent axes.

The pT convention is half-open `[low, high)`. The common bins are 20-40,
40-60, 60-140, and 140-400 GeV. Zll additionally retains its native 20-50,
50-100, 100-150, and 150-300 GeV scheme.

## Joint W-probe score candidates

The ttbar compact W-probe parent stores the fitted SV mass jointly with both
ordered W1/W2 pT and PCBT ranks, raw GN2 scores, per-W charm/light scores,
validity, and event-level charm scores.  This is one sufficient parent: a
single `make-inputs` pass keeps the ordinary unsplit W-probe templates and can
also write the configured raw-GN2 and charm-score children.  Fit settings only
route the representation they want to use.

Development score variants are explicit entries in
`jobs.split.ttbar.wprobe_score_splits`, for example:

```yaml
- name: d1c_max_100x90_t0p70
  score: d1c_max
  parents: [100x90]
  mode: binary
  edges: [0.70]
  invalid: separate
```

`binary` writes `low`, `high`, and `invalid`; `multi_bin` writes one disjoint
child per interval plus `invalid`; `ordered` writes `LL`, `LH`, `HL`, `HH`,
and `invalid` using one common W1/W2 threshold.  W-probe score edges must be
exact FastFrames boundaries on the 0.025 grid.  Zll score variants use the
same explicit interval model on their own authoritative 0.02 score grid.
Physical parent pairs and score tokens are validated centrally.  Invalid
probability cases are retained as explicit children rather than discarded.

## Production controls

`make-inputs` first proves that the current nominal and alternative fine raw-score
parents agree with the independent fixed-rank parents in `Sumw` and `Sumw2`. It
then builds each sample in a temporary workspace under `splitByPt`, performs
ordinary splitting and every configured WAnti projection, validates the exact
region/histogram inventory, finite contents, `Sumw2`, and pT closure, and
publishes once with `os.replace`. A prior equivalence CSV is reused only when its
input files, pT intervals, selection labels, working points, and exact cuts are
still current.

- Normal mode fails if the output exists.
- `--resume` skips a current valid merge/input output and rebuilds a stale,
  incomplete, or invalid one.
- `--force` atomically rebuilds an existing merge or input output.
- `--only NAME.root` limits merge or input production.
- `--workers N` runs up to `N` independent `make-inputs` source files in
  parallel; it defaults to 1 and is rejected for other jobs.
- `--dry-run` inspects configured sources and current outputs.
- `--verbose` prints physical merge shards.
- `--allow-missing` is development-only; production configurations should not
  use it.

Merge inventories are exact. Exact-file/shard-family ambiguity, incomplete
`Njobs/jobIndex` families, invalid ROOT headers, and stale temporary outputs are
hard failures. Condor scripts and logs live below `/home/leet`; ROOT outputs
remain below `/data`.

## Diagnostics

```bash
python Postprocess/runDiagnostics.py --list-jobs
python Postprocess/runDiagnostics.py b-enh-diagnostics ttbar --tables-only
python Postprocess/runDiagnostics.py b-enh-diagnostics ttbar --plots-only
python Postprocess/runDiagnostics.py b-enh-diagnostics ttbar --named-only
```

The explicit small-real-subset validation families are run independently:

```bash
python Postprocess/runPhysicsValidation.py --help
```

The validator requires exact ROOT paths for the requested family; it does not
discover or guess inputs.  For example, supply the current smoke files before
running a controls family:

```bash
python Postprocess/runPhysicsValidation.py \
  --output /tmp/validation \
  --family controls \
  --ttbar-electron-nominal /path/to/ttbar_nominal.root \
  --ttbar-electron-alternative /path/to/ttbar_alternative.root \
  --ttbar-electron-data /path/to/ttbar_data.root
```

The maintained b-enhanced diagnostic uses
`diagnostics/b_enhanced/{aggregates,tables,plots,logs}`. Its implementation is
`diagnostics/b_enhanced.py` and its renderer is
`diagnostics/render_b_enhanced.py`.
The default command builds the compact compiled sparse aggregates and full
continuous scans. `--named-only` retains only the named operating points and
essential plots. `--plots-only` reads validated tables/NPZ products and never
opens the large sparse ROOT parents.

The fixed WP rank and raw-score definitions are checked in both `Sumw` and
`Sumw2`. Material disagreement is fatal. Weighted efficiencies preserve signed
MC weights and use `(Sumw)^2/Sumw2` for effective event counts.

Generator comparisons are a standalone diagnostic and take explicit source
labels and ROOT files; they do not import Fit settings or infer generator
identity from filenames. Supported modes are `yield`, `unit-area`,
`pcbt-efficiency`, `w-composition`, `conditional-shape`, `data`, and
`fit-reference`:

```bash
PYTHONPATH=. python Postprocess/diagnostics/generator_comparison.py \
  unit-area \
  --reference Sherpa=/path/to/Zll_Z_jets_Sherpa_run3.root \
  --compare MadGraph=/path/to/Zll_Z_jets_MadGraph_run3.root \
  --hist pTSplits/Zll_basic_final_GN2v01_passPCBTWP90_b/jet1_SV_mass_pt20to40_Zll_basic_final_GN2v01_passPCBTWP90_b \
  --output /tmp/zll-generator-shape
```

The command writes CSV, PNG, and PDF products. Missing files, histograms,
axes, or non-positive normalisation denominators are hard failures.

`fit-reference` compares an explicitly supplied fitted-SF table against one
or more explicit topology-transfer tables. It accepts the CSV products from
the existing truth diagnostics without importing Fit or reading a settings
file:

```bash
PYTHONPATH=. python Postprocess/diagnostics/generator_comparison.py \
  fit-reference \
  --fit-csv /path/to/combined_c0_sf_points.csv \
  --transfer-csv "Herwig_over_Sherpa=/path/to/tagger_process_sf_points.csv" \
  --output /tmp/fit-vs-generator-transfer
```

The transfer CSV must contain `truth_sf`, `truth_sf_error`, flavour, PCBT and
pT columns; `process`, `probe`, and explicit sample-label columns are retained
in the numerical output when present.

## Systematic support

The 29/30 July FastFrames productions currently expose the required b-enhanced
sparse parents only under `NOSYS`. Postprocess therefore supports nominal and
reduced-validation WAnti inputs for those files. It does not copy baseline
systematics into selected regions. `check --stage inputs` reports
`nominal_only` for these products. Encountering additional variations with the
current nominal-only projection is a hard failure. These files must not be used
for a full-systematic production fit.

## Zll physical taggers and auxiliary splits

One additive FastFrames contract, `ZllCalibrationTaggerReco` and its MC-only
`ZllCalibrationTaggerTruth` counterpart, stores the selected probe jet's
continuous pT, SV mass, both physical PCBT ranks, nominal-GN2v01
c-vs-light and probability status.  The raw GN2 b-discriminant is stored
separately in ZllCalibrationTaggerRawReco/Truth so the two auxiliary
coordinates are never multiplied into one oversized sparse parent.
The truth parent adds `jet_Zll_probe_fit_flavour`; truth axes are never added
to data.  The historical GN2Flip parents remain available as regression
oracles.

`make-inputs zll` projects this same continuous parent for the Cartesian
product of physical tagger and pT scheme:

```text
GN2Flip/native   GN2Flip/common
GN2v01/native    GN2v01/common
```

The physical tagger selects the rank axis (`GN2Flip` selects
`jet_Zll_probe_GN2Flip_pcbt_rank`; `GN2v01` selects
`jet_Zll_probe_GN2_pcbt_rank`).  The six exclusive intervals are
`100-90`, `90-85`, `85-77`, `77-70`, `70-65` and `65-0`; the latter is the
canonical PCBT65 interval.  Native pT is `20-50, 50-100, 100-150, 150-300`
GeV and common pT is `20-40, 40-60, 60-140, 140-400` GeV.  Boundaries are
projected directly from the continuous axis using the maintained half-open
`[low, high)` convention.

The optional c-vs-light children always use the nominal-GN2v01 probabilities,
even inside a GN2Flip physical parent.  The split can target any canonical
PCBT interval (or `all`) and either active pT grid.  The optional
`pcbt65_raw_gn2` split is a separate auxiliary: it uses the canonical signed
`jet_Zll_probe_GN2_b_discriminant`, with higher values more b-like, and the
reference threshold is 3.5 (an exact 0.1-axis edge).  Its children are
`GN2lt3p5`, `GN2ge3p5` and, when needed, `GN2invalid3p5`.  Invalid/status
entries are never silently folded into the low child.  Parent and children
are both emitted; Fit replaces a parent with its explicitly enabled children
and rejects overlapping replacement splits rather than double counting.

The corresponding split configuration is declarative:

```yaml
jobs:
  split:
    zll:
      score_splits:
        c_vs_light:
          parents: [90-85, 85-77]
          pt_schemes: [native, common]
          variants:
          - {name: binary_t0p88, mode: binary, edges: [0.88]}
      raw_gn2_splits:
      - {name: pcbt65_raw_gn2, parents: [65-0], threshold: 3.5,
         pt_schemes: [native, common], invalid: separate}
```

Every configured score/raw partition is checked in mSV contents, Sumw,
Sumw2 and flow bins.  A c-vs-light score of exactly 1 is included in the
final category.  These are projection auxiliaries only: no nominal-GN2 SF is
ever selected by a GN2Flip child, and no migration matrix is inverted.

## Zll probe GN2 diagnostics

The compact Zll parents use one canonical acceptance-aware probe index
(`jet_Zll_probe_index_NOSYS`): the leading baseline-JVT jet with pT > 20 GeV
and |eta| < 2.5. Probe pT, eta, SV mass, GN2Flip rank, auxiliary probabilities,
and truth flavour are all read from that index. The output object remains
named `jet1_SV_mass` for the stable Fit contract. `pb`, `pc`, `pu`, and `ptau`
are native GN2 outputs.
`plight = pu + ptau` is derived centrally; it is not a native GN2 output.

Diagnostics take the physical tagger explicitly.  Their output labels state
the physical rank (`GN2Flip` or `GN2v01`) and identify the auxiliary as
`GN2v01 c_vs_light` or `GN2v01 raw b-discriminant`; the two coordinates are
never conflated.  The rank-migration diagnostic reads both coordinates from
the shared truth parent and is diagnostic only.

Resolve the configured bounded inputs without opening ROOT files:

```bash
PYTHONPATH=.:Postprocess:Fit/src \
python3 Postprocess/runDiagnostics.py probe-diagnostics zll --dry-run
```

Run the diagnostics, or restrict the projection to selected PCBT intervals:

```bash
PYTHONPATH=.:Postprocess:Fit/src MPLCONFIGDIR=/tmp/matplotlib \
python3 Postprocess/runDiagnostics.py probe-diagnostics zll

PYTHONPATH=.:Postprocess:Fit/src MPLCONFIGDIR=/tmp/matplotlib \
python3 Postprocess/runDiagnostics.py probe-diagnostics zll \
  --selection Base --selection PCBT90
```

Selections and score threshold grids live in `configs/postprocess.yml`.
Thresholds must be exact boundaries of the corresponding score parent; the
diagnostic job reports and ranks all configured candidates and never edits Fit
settings.  Outputs are written below the configured
`probe_diagnostics.zll.output_dir`.  Add a future diagnostic score once in
`diagnostics/gn2_scores.py`, then add the matching compact parent schema in
`diagnostics/schemas.py` and FastFrames axis definition.

The common GN2 score registry and exact weighted score partitions are defined
in `diagnostics/gn2_scores.py`. It provides `pc`, `cvsb`, `log_c_over_b`,
`c_vs_light`, and comparison-only `c_vs_u` and `log_c_over_light`; `plight`
is explicitly `pu + ptau`. W-pair score formulas are defined in
`Root/Variables.cc` and wired through the FastFrames configuration;
`diagnostics/score_study_core.py` groups the score-study products. These are
diagnostic observables and do not change the Fit selection or calibration
definition.

Run the maintained read-only charm/light scan with:

```bash
cd Postprocess
python3 runDiagnostics.py score-study ttbar
python3 runDiagnostics.py score-study zll
```

Each required THnSparse parent is iterated once per nominal or alternative
sample and accumulated into a compact Sumw/Sumw2 table. All score scans then
reuse that table. For W, the target is exactly `lc + cl`; `cc` and
`lb + bl + cb + bc + bb` are separate contaminations. For Zll, the target and
competitor are charm and light. The reported split migration is
`100*((H/L)_alternative/(H/L)_nominal - 1)`, which is invariant under an
overall alternative-sample rescaling.

## ttbar background composition

The authoritative ttbar single-lepton background set is shared by FastFrames,
Postprocess diagnostics, and Fit:

```text
W_jets_Sherpa
Z_jets_Sherpa
single_top
diboson
```

Maintained Fit settings hard-fail if this exact composition is not present.

## Fit and end-to-end validation

Fit settings carry the Postprocess input root and one physical selection token
directly in each INI; the normal workflow does not require an environment
variable:

```ini
[paths]
postprocess_root = /data/leet/FFTutorial/sim_cali_postprocess_30_7
output_root = trex-output-sim-combined

[regions]
blep_selection = WAnti90

[region_split.blep_untagged_mlb]
enabled = true
variable = mLB
edges = [0, 60, 100, 150]
overflow = last
```

Use an explicit `[paths] postprocess_root` only when intentionally validating a
different Postprocess production.

Fit-approved values are `base` and `WAnti90`; `WAnti85`, `WAnti77`, and
`WAntiAsym90_77` remain diagnostic-only. Obsolete tokens hard-fail.

Validate exact merged and final inventories with:

```bash
python Postprocess/runPostprocessing.py check ttbar --stage merged
python Postprocess/runPostprocessing.py check ttbar --stage inputs
```

These commands validate the merged and final compact Postprocess products.
Fit-side TREx generation and its exact histogram-reference audit are run from
`Fit/` using the selected maintained INI. The INI also declares CDI files,
scale-factor policies, normalisation models, and plotting settings; see
`../Fit/README.md` for the complete interface.

Changing from old projected `W0Tag*` names to `WAnti*` names requires rebuilding
`splitByPt`. Existing merged `all/` files remain usable when their required
sparse parents pass `check --stage merged`. Removing the unused historical
double-b parents from future FastFrames files requires FastFrames reproduction,
but no reproduction is needed to stop consuming them downstream.
