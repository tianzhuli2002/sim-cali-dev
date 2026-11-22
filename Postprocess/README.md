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

For the inputs of the developed fits (`Fit/settings/README.md`) two further steps follow
`make-inputs`: the Sherpa-shape x MadGraph-yield Z product, and the bLep 65-0 D_b children
from a histogram pass of the D_b child parent:

```bash
python Postprocess/runPostprocessing.py map-templates zll
python Postprocess/blep_db_children.py SHARD_DIR RELEASE/splitByPt OUTPUT_DIR \
  ttbar_nonallhad_run3=ttbar_nonallhad_2022,ttbar_nonallhad_2023,ttbar_nonallhad_2024 ...
```

The children must close with the fit parent in yield and SumW2; link `<stem>_blepDb.root` and
`blepDb_children.csv` into the release `splitByPt/`.

Use `python Postprocess/runPostprocessing.py --list-jobs` for production
operations. Optional legacy diagnostics are exposed separately by
`runDiagnostics.py`; focused small-real-subset validation is exposed by
`runPhysicsValidation.py`.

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
checks, diagnostics, and atomic publication. Fit consumes only a selection token
and exact paths in `splitByPt`; it does not interpret score thresholds.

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

The pT convention is half-open `[low, high)`. Both topologies use
`binning.calibration_pt` from `configs/postprocess.yml` for the common
projections, including the tight bLep and Zll children. Zll also retains
its native 20–50, 50–100, 100–150 and 150–300 GeV scheme. A Fit INI's
`[binning].pt` must describe the fitted intervals in the chosen input release.
To produce a different grid, use exact FastFrames axis edges and rebuild the
affected inputs. Archived HIER3 templates support only the intervals they
contain. The bLep child command accepts the same `--config` as the main runner.

The ordinary Zll SV-mass histograms retain edges at −1000, 0, 2000 and
6000 MeV for the simple reference fits. The joint tight categories retain
their own mass axis.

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

The diagnostics use `diagnostics/b_enhanced/{aggregates,tables,plots,logs}`.
The default command builds the compact compiled sparse aggregates and full
continuous scans. `--named-only` retains only the named operating points and
essential plots. `--plots-only` reads validated tables/NPZ products and never
opens the large sparse ROOT parents.

The fixed WP rank and raw-score definitions are checked in both `Sumw` and
`Sumw2`. Material disagreement is fatal. Weighted efficiencies preserve signed
MC weights and use `(Sumw)^2/Sumw2` for effective event counts.

## Systematic support

The 29/30 July FastFrames productions currently expose the required b-enhanced
sparse parents only under `NOSYS`. Postprocess therefore supports nominal and
reduced-validation WAnti inputs for those files. It does not copy baseline
systematics into selected regions. `check --stage inputs` reports
`nominal_only` for these products. Encountering additional variations with the
current nominal-only projection is a hard failure. These files must not be used
for a full-systematic production fit.

## Zll GN2 split

The maintained Zll GN2 split is exactly 3.5. Region and histogram tokens are
`GN2lt3p5`/`GN2ge3p5` (and the corresponding `GN2Flip` forms); the old `lt6`/`ge6`
labels are not used for this Zll split. The unrelated ttbar W-probe split at 6 is
unchanged.

## Zll probe GN2 diagnostics

The compact Zll parents use one canonical acceptance-aware probe index
(`jet_Zll_probe_index_NOSYS`): the leading baseline-JVT jet with pT > 20 GeV
and |eta| < 2.5. Probe pT, eta, SV mass, GN2Flip rank, auxiliary probabilities,
and truth flavour are all read from that index. The output object remains
named `jet1_SV_mass` for the stable Fit contract. `pb`, `pc`, `pu`, and `ptau`
are native GN2 outputs.
`plight = pu + ptau` is derived centrally; it is not a native GN2 output.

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
`diagnostics/blep_scores.py`, then add the matching compact parent schema in
`diagnostics/schemas.py` and FastFrames axis definition.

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
