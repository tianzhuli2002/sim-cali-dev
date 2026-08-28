# Postprocess operator workflow

Run the maintained ttbar chain from the repository root:

```bash
python Postprocess/runPostprocessing.py merge ttbar
python Postprocess/runPostprocessing.py b-enh-diagnostics ttbar
python Postprocess/runPostprocessing.py make-inputs ttbar
python Postprocess/runPostprocessing.py check ttbar --stage inputs
```

The Zll equivalent is:

```bash
python Postprocess/runPostprocessing.py merge zll
python Postprocess/runPostprocessing.py make-inputs zll
python Postprocess/runPostprocessing.py check zll --stage inputs
```

Use `--list-jobs` for the production, study, and plotting commands. Numeric job
numbers remain temporary aliases; named commands are the maintained interface.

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

The shared catalogue is `../selection_catalogue.py`. Maintained Fit selections
are:

| Token | Exact definition | ROOT region |
|---|---|---|
| `base` | no derived cut | `Electron_basic_final_HyPER_B` |
| `WAnti90` | `w_max < -1.34` | `Electron_basic_final_HyPER_B_WAnti90` |
| `WAnti85` | `w_max < -0.378` | `Electron_basic_final_HyPER_B_WAnti85` |
| `WAnti77` | `w_max < 0.844` | `Electron_basic_final_HyPER_B_WAnti77` |
| `WAntiAsym90_77` | `w_min < -1.34` and `w_max < 0.844` | `Electron_basic_final_HyPER_B_WAntiAsym90_77` |

`BHad6` (`bHad > 6`) and `BHad6_WAntiAsym90_77` (that cut plus the
asymmetric W-jet anti-tag) are diagnostic-only and are not projected into Fit
inputs. Comparisons are strict: equality fails. Invalid sentinels, NaN, and
infinity fail every derived selection.

The pT convention is half-open `[low, high)`. The common bins are 20-40,
40-60, 60-140, and 140-400 GeV. Zll additionally retains its native 20-50,
50-100, 100-150, and 150-300 GeV scheme.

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
- `--dry-run` inspects configured sources and current outputs.
- `--verbose` prints physical merge shards.
- `--allow-missing` is development-only; production configurations should not
  use it.

Merge inventories are exact. Exact-file/shard-family ambiguity, incomplete
`Njobs/jobIndex` families, invalid ROOT headers, and stale temporary outputs are
hard failures. Condor scripts and logs live below `/home/leet`; ROOT outputs
remain below `/data`.

## b-enhanced study

```bash
python Postprocess/runPostprocessing.py b-enh-diagnostics ttbar --tables-only
python Postprocess/runPostprocessing.py b-enh-diagnostics ttbar --plots-only
python Postprocess/runPostprocessing.py b-enh-diagnostics ttbar --named-only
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

The compact Zll diagnostic parents use the leading baseline-JVT jet (the same
probe as `jet1_SV_mass`) and retain the native pT interval and the exhaustive
PCBT interval rank.  `pb`, `pc`, `pu`, and `ptau` are native GN2 outputs.
`plight = pu + ptau` is derived centrally; it is not a native GN2 output.

Resolve the configured bounded inputs without opening ROOT files:

```bash
PYTHONPATH=.:Postprocess:Fit/src \
python3 Postprocess/runPostprocessing.py probe-diagnostics zll --dry-run
```

Run the diagnostics, or restrict the projection to selected PCBT intervals:

```bash
PYTHONPATH=.:Postprocess:Fit/src MPLCONFIGDIR=/tmp/matplotlib \
python3 Postprocess/runPostprocessing.py probe-diagnostics zll

PYTHONPATH=.:Postprocess:Fit/src MPLCONFIGDIR=/tmp/matplotlib \
python3 Postprocess/runPostprocessing.py probe-diagnostics zll \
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

Fit settings use the repository Postprocess root by default and one physical
selection token:

```ini
[blep_regions]
selection = WAnti90
electron_100_mlb = four_bin
```

Use an explicit `[paths] postprocess_root` only when intentionally validating a
different Postprocess production.

Allowed values are `base`, `WAnti90`, `WAnti85`, `WAnti77`, and
`WAntiAsym90_77`. Obsolete tokens hard-fail.

Validate exact merged and final inventories with:

```bash
python Postprocess/runPostprocessing.py check ttbar --stage merged
python Postprocess/runPostprocessing.py check ttbar --stage inputs
```

These commands validate the merged and final compact Postprocess products.
Fit-side TREx generation and its exact histogram-reference audit are run from
`Fit/` using the selected maintained INI.

Changing from old projected `W0Tag*` names to `WAnti*` names requires rebuilding
`splitByPt`. Existing merged `all/` files remain usable when their required
sparse parents pass `check --stage merged`. Removing the unused historical
double-b parents from future FastFrames files requires FastFrames reproduction,
but no reproduction is needed to stop consuming them downstream.
