# Postprocess operator workflow

Run the maintained production chain from the repository root. FastFrames
production is upstream; these commands merge compact parents, project exact
Fit inputs, and run the configured checks:

```bash
python Postprocess/runPostprocessing.py merge ttbar
python Postprocess/runPostprocessing.py make-inputs ttbar
```

The Zll equivalent is:

```bash
python Postprocess/runPostprocessing.py merge zll
python Postprocess/runPostprocessing.py make-inputs zll
```

Each `splitByPt/<source>_<period>.root` contains its physical parents and all
configured fit children. In ttbar, `projections.ttbar.blep_db_files` selects
the exact merged filenames that require tight WAnti90 bLep raw-D_b children.
It can include either period when the corresponding parents exist. The
maintained list reflects the Run-3 inputs and historical Run-2 files retain
their simpler projection. The other ttbar projections include WAnti90 bLep
m_lb and the configured ordered W raw-D_b subdivisions. FastFrames
must supply the bLep sparse parent with pT, PCBT, maximum W rank and raw-D_b
child axes, plus the flavour axis for MC. Postprocess checks the tight
WAnti90 child yield and SumW2 against the SV parent in the same production.

The Run-3 compatibility release `sim_cali_master_v2` includes the frozen
`sim_cali_master_v1` ordinary histograms and its historical bLep D_b children
in the same ROOT files. Their axes, bin contents, errors and flows are
preserved. The release retains the historical child-production and rescaling
records under `provenance/`. A fresh production requires the compact parent
from the same selection, trigger weights and sample pass as the other inputs.

## Mapped templates

Run `map-templates` after the ordinary files exist in the release.

```bash
python Postprocess/runPostprocessing.py map-templates zll \
  --yields Zll_Z_jets_MadGraph --templates Zll_Z_jets_Sherpa \
  --period run3 --output-root /path/to/release   # nominal data calibration
python Postprocess/runPostprocessing.py map-templates zll \
  --yields Zll_Z_jets_Powheg_Pythia --templates Zll_Z_jets_Sherpa \
  --period run3 --output-root /path/to/release
python Postprocess/runPostprocessing.py map-templates zll \
  --yields Zll_Z_jets_Powheg_Pythia --templates Zll_Z_jets_MadGraph \
  --period run3 --output-root /path/to/release
python Postprocess/runPostprocessing.py map-templates ttbar \
  --yields ttbar_nonallhad --templates ttbar_nonallhad_Herwig \
  --period run3 --output-root /path/to/release --fallback yields
```

Zll parents are defined by tagger, flavour, pT and PCBT. In ttbar, bLep parents
also carry the selection. W parents are ordered W1/W2 event cells, with both
jets' flavour, pT and PCBT indices. Each conditional bin is multiplied by the
ratio of the yield-owner to the template-owner integral of the physical parent.
All children of that parent use the same scale. The parent SumW2 comes from the
yield owner and is allocated by the absolute template-bin contents. Signed-bin
cancellation can give different total allocated variances across alternative
representations of a parent. The mapping provides no separate template-owner
MC-statistical uncertainty.

Both topologies write the fitted subdivisions and the inclusive views built
from their mapped flavours (or ordered W pairs), so inclusive = b + c + l bin
by bin in content and SumW2. (Mapping an inclusive histogram with its own
parent would impose the template owner's flavour mixture; Zll products made
before 2026-11-28 have such views, which no fit route reads.) Use the yield
owner for physical efficiency inputs and the ordinary merged files for
continuous diagnostics. Fit builds a mapped observation from the
flavour-resolved histogram sum.

Strict mapping rejects unsupported nonzero conditional populations. For ttbar,
`--fallback yields` retains the complete yield-owner histogram and its bin
errors for unsupported parents, including their conditional children. It also
preserves the shape and variance of zero-net yield-owner populations with
nonzero SumW2 and signed nominal populations with negative totals. Those
nominal populations cannot be represented by a nonnegative conditional
probability scaled to the nominal total. Missing or incompatible inputs remain errors. The ROOT
`template_mapping` record gives the policy and the retained parent paths
with their SumW and SumW2 from both owners. A fallback product represents
partial template variation. `--resume` verifies the current inputs and exact
policy before reuse. Use a fresh output root for a separate variation.

The Herwig W templates have unsupported cells (empty Herwig parents with positive
Pythia yields); the fallback keeps their Pythia templates. The original Herwig file
of `sim_cali_master_v2` combined legacy-trigger bLep parents with corrected-trigger
raw-D_b children. In `sim_cali_run3_2026_11_27` its fitted bLep histograms are the
maintained projection of the corrected-trigger 2026-11-12 production of the same
Herwig samples, checked against the nominal Pythia projection of that production.
A verified Run-3 Sherpa
inclusive non-allhad product is also required before using Sherpa as a ttbar
template owner. The Sherpa-mix MC-to-MC nominal of `sim_cali_run3_2026_11_27_shmix`
(`ttbar_nonallhad_SherpaSL_PPy8DL`) is the bin-by-bin sum of its two corrected-trigger
components, Sherpa single-lepton and Powheg+Pythia8 dilepton, projected with the maintained
bLep projection; the components are kept in the release (see its `README.md` and `provenance/`).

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
`projections.ttbar.derived_selections`; the current value is `[base, WAnti90]`.
Both families are written in one source-file pass. A selection must be
Fit-approved and supported by the compact parent axes.

The pT convention is half-open `[low, high)`. Both topologies use
`binning.calibration_pt` from `configs/postprocess.yml` for the common
projections, including the tight bLep and Zll children. Zll also retains
its native 20–50, 50–100, 100–150 and 150–300 GeV scheme. A Fit INI's
`[binning].pt` must describe the fitted intervals in the chosen input release.
To produce a different grid, use exact FastFrames axis edges and rebuild the
affected inputs. Archived HIER3 templates support only the intervals they contain.

The ordinary Zll SV-mass histograms retain edges at −1000, 0, 2000 and
6000 MeV for the simple reference fits. The joint tight categories retain
their own mass axis. The Run-3 MC filenames under
`projections.zll.joint_hier3.parent_files` require
`ZllCalibrationGN2NominalPtJointTruth` in the merged input.
The corresponding data parent is `ZllCalibrationGN2NominalPtJointReco`.
The available Powheg+Pythia8 and data merged files have those parents.
For the archived Sherpa, MadGraph and background files, use the verified
compatibility release or rerun FastFrames with the current joint definition.

## Joint W-probe score candidates

The ttbar compact W-probe parent stores the fitted SV mass jointly with both
ordered W1/W2 pT and PCBT ranks, raw GN2 scores, per-W charm/light scores,
validity, and event-level charm scores.  This is one sufficient parent: a
single `make-inputs` pass keeps the ordinary unsplit W-probe templates and can
also write the configured raw-GN2 and charm-score children.  Fit settings only
route the representation they want to use.

Development score variants are explicit entries in
`projections.ttbar.wprobe_score_splits`, for example:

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
- `--force` atomically rebuilds an existing merge, input or mapped output.
- Mapping accepts `--config`, `--output-root`, `--period`, `--dry-run`, `--resume`
  and `--force`. A valid mapped output is reused with `--resume`.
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

Use `--output-root` to point diagnostics at a Run-3 working directory with
the required `all/` or `splitByPt/` inputs. Put the output in a working
directory if the source release is frozen. For a diagnostic restricted to particular sources,
give their exact paths in the relevant `diagnostics` section of `--config`.

```bash
python Postprocess/runDiagnostics.py --list-jobs
python Postprocess/runDiagnostics.py alt-nom ttbar --output-root /path/to/working-release
python Postprocess/runDiagnostics.py alt-nom zll --output-root /path/to/working-release
python Postprocess/runDiagnostics.py b-enh-diagnostics ttbar --tables-only
python Postprocess/runDiagnostics.py b-enh-diagnostics ttbar --plots-only
python Postprocess/runDiagnostics.py b-enh-diagnostics ttbar --named-only
```

`flavour-fractions`, `sv-mass`, `per-flavour-plots` and `flavour-yields` read the per-category flavour histograms of
the earlier FastFrames booking (e.g. `Electron_basic_final_HyPER_B_l`); the current compact parents do not contain them,
and `b-enh-diagnostics` needs the WP90/85/77 rank inputs of that booking. For current products, `probe-diagnostics`
projects the compact GN2 diagnostic parents (continuous scores, selections and score partitions, nominal vs alternative
vs data), and the Fit command `plotdistributions composition --settings S --output DIR` gives the flavour composition
of every fitted route (bLep, W pairs, Z+jets children) from the fit-ready products; `plotdistributions templates`
compares two sources on those routes.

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
systematics into selected regions. These projections support nominal inputs. Encountering additional variations with the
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

The score diagnostics need FastFrames GN2 diagnostic parents in the merged
Run-3 files. Archived Run-3 fit products can have all fit templates while
lacking these continuous diagnostic parents. Resolve the configured paths
without opening ROOT files:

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
postprocess_root = /data/leet/FF/sim_cali_inputs/sim_cali_run3_2026_11_28_zyieldMG
output_root = ../../trex-output-sim/data/combined

[regions.blep]
selection = WAnti90

[regions.blep.mlb_split]
parents = 100-90
edges = 0, 60, 100, 150, inf
```

Use an explicit `[paths] postprocess_root` only when intentionally validating a
different Postprocess production.

Fit-approved values are `base` and `WAnti90`; `WAnti85`, `WAnti77`, and
`WAntiAsym90_77` remain diagnostic-only. Obsolete tokens hard-fail.

Production checks the projected ROOT file and its closure before publication.
Fit-side TREx generation and its exact histogram-reference audit are run from
`Fit/` using the selected maintained INI. The INI also declares CDI files,
scale-factor policies, normalisation models, and plotting settings; see
`../Fit/README.md` for the complete interface.

Changing from old projected `W0Tag*` names to `WAnti*` names requires rebuilding
`splitByPt`. Existing merged `all/` files remain usable when their required
sparse parents match the projection requirements. Removing the unused historical
double-b parents from future FastFrames files requires FastFrames reproduction,
but no reproduction is needed to stop consuming them downstream.
