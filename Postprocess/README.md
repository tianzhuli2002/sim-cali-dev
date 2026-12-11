# Postprocess

Postprocess turns FastFrames histogram output into the reusable input collection of every calibration fit. It knows
the samples, periods, histogram parents, pT grids, conditional subdivisions and generator mappings; it does not know
the statistical prescription of any fit (that is the Fit settings INI). Run it from the repository root after
`source Postprocess/setup.sh` (ROOT and the repository on `PYTHONPATH`).

```text
runPostprocessing.py   merge | make-inputs | map-templates <topology>     (configs/postprocess.yml)
runDiagnostics.py      input figures, and the studies on the merged files  (configs/diagnostics.yml)
production/            configuration (context), job table, hadd merge planning, pT split, generator mapping
projections/           exact projections of the compact FastFrames parents: shared mechanics, ttbar (bLep, W probes,
                       bLep W-max partitions), Z+jets, Z HIER3, and the compact-parent dispatch
diagnostics/           the input diagnostics of diagnostics.yml (inputs.py) and the studies (studies.py and their modules)
```

The selections and score categories shared with FastFrames and Fit are in the repository root
(`selection_catalogue.py`, `sample_naming.py`, `template_mapping.py`).

## Configuration and output

`configs/postprocess.yml` is the one maintained configuration. Edit its paths for a production (or keep a site copy
and pass `--config FILE`):

- `output_root`; `samples.<topology>.source_dir` (FastFrames output directory, overridable per output) and, for every
  merged file, its list of FastFrames inputs (`outputs:`), Run 2 and Run 3;
- `binning`: the physical pT grids (`calibration_pt` 20, 40, 60, 140, 400 GeV for every population, `zll_native_pt`
  20, 50, 100, 150, 300 GeV for Z+jets);
- `projections`: which merged files are projected, the bLep selections (`base`, `WAnti90`), the W raw-GN2 pairs, the
  bLep D_b and W-max inputs, the Z CvsLight and joint D_b x CvsLight ("HIER3") parents, and the pT schemes;
- `execution`: HTCondor merge settings.

The input diagnostics have their own configuration, `configs/diagnostics.yml` (below).

```text
<output_root>/
|-- all/          merged FastFrames files, one per sample and period (e.g. ttbar_nonallhad_run3.root)
|-- splitByPt/    fit inputs: one histogram per region, pT bin, PCBT interval and truth flavour, conditional
|                 children, and mapped generator products (each with its template_mapping record)
`-- logs/
```

`--output-root DIR` replaces `output_root` for one run; `all/` and `splitByPt/` are then read and written below DIR.
Fit reads only `splitByPt/`; the selection controls and the studies of the diagnostics also read `all/`.

## Merge, project, map

```bash
python3 Postprocess/runPostprocessing.py --list-jobs
python3 Postprocess/runPostprocessing.py merge ttbar --local            # without --local: one HTCondor job per output
python3 Postprocess/runPostprocessing.py merge zll --local
python3 Postprocess/runPostprocessing.py make-inputs ttbar              # or --only data_run3.root, one file at a time
python3 Postprocess/runPostprocessing.py make-inputs zll
```

`merge` hadds the FastFrames shards of each configured output. `make-inputs` projects the compact multidimensional
parents into `splitByPt/<sample>_<period>.root`: every fitted histogram and its conditional children (bLep m_lb and
raw D_b, W raw-D_b, Z CvsLight and HIER3). Each child is checked against an independent projection of its parent
(yield and SumW2) before the file is published. The pT bins are half-open; a new grid needs FastFrames axis edges at
the new bin edges.

The children need their exact multidimensional parents in the same merged file, filled in the same FastFrames job:
the bLep raw-D_b sparse next to the inclusive bLep parent (`ElectronCalibration[Truth]Parent`), and the Z joint
65-0 x raw D_b x CvsLight sparse (`ZllCalibrationGN2NominalPtJoint{Truth,Reco}`) next to the direct and GN2Flip parents.
Both FastFrames configurations book them for every sample. `make-inputs` stops on a merged file without them
("Missing exact compact parent"); joint categories are never rebuilt from one-dimensional marginals.

The generator mappings used by the maintained settings (run after `make-inputs` of both owners):

```bash
python3 Postprocess/runPostprocessing.py map-templates zll --yields Zll_Z_jets_MadGraph --templates Zll_Z_jets_Sherpa --period run3
python3 Postprocess/runPostprocessing.py map-templates zll --yields Zll_Z_jets_Powheg_Pythia --templates Zll_Z_jets_MadGraph --period run3
python3 Postprocess/runPostprocessing.py map-templates ttbar --yields ttbar_nonallhad --templates ttbar_nonallhad_Herwig \
    --period run3 --fallback yields
```

They write `Zll_Z_jets_SherpaShape_MadGraphYield`, `Zll_Z_jets_MadGraphShape_PowhegPythiaYield` and
`ttbar_nonallhad_HerwigShape_PythiaYield`. A fitted template N(k) = Y(parent) x P(k | parent) takes the parent yield
Y (flavour x pT x PCBT, for W the ordered W1/W2 cell with both flavours) from the yield owner, which fixes the tagging
efficiencies and so the meaning of the SFs, and the conditional distribution P (SV mass, D_b, CvsLight, m_lb) from the
template owner. The yield owner's parent SumW2 is shared over the bins in proportion to their content: the template
owner's own MC statistics are not propagated. Inclusive views are the sum of the mapped flavours. Fit refuses a mapped
file without its record and uses the yield owner for every efficiency, AntiSF and truth SF. Strict mapping fails on a
parent the template owner cannot describe; `--fallback yields` (ttbar) keeps the yield-owner templates there and lists
those parents in the record. Both owners must come from the same Postprocess version (identical conditional
inventories).

The MC-to-MC ttbar nominal `ttbar_nonallhad_SherpaSL_PPy8DL` is Sherpa single-lepton (700809/700810) plus
Powheg+Pythia8 dilepton (601230) ttbar. `merge ttbar` builds it from the FastFrames samples `ttbar_nonallhad_Sherpa` and
`ttbar_dilep_PPy8` (601230 alone; the same DSID is also part of `ttbar_nonallhad`). Every FastFrames output is
normalised per DSID, so the merged file is the sum of the two, and `make-inputs` projects it like any other MC file.

## Reusing an input collection

A complete collection serves the whole fit matrix: data and MC-to-MC settings read the same `splitByPt/`. To change a
fit prescription (NFs, responses, regions, a provided pT grid), rerun only `genconfig`/`runfit`. Rerun `make-inputs`
only when the FastFrames output or the projection changes, and `map-templates` when an owner changes. To build a new
collection from existing merged files, link them into `<new root>/all/` and run `make-inputs` and `map-templates`
with `--output-root <new root>`.

## Production safety

- Outputs are written to a temporary file and published atomically. An existing output is an error unless `--resume`
  (reuse valid outputs, rebuild stale ones) or `--force`. `--dry-run` prints the resolved plan and checks the inputs.
- Shard families must be complete (`Njobs/jobIndex`); ambiguous or unreadable inputs are errors.
- Each `hadd` call merges at most 100 files (the StatAnalysis 0.8.0 `hadd` batch mode above 127 inputs can drop
  histograms); every merge checks that each output key is readable and holds the summed entries of its inputs.
- Parents are booked for `NOSYS` only: the inputs support the statistical calibration, not a systematics production.

## Input diagnostics

`configs/diagnostics.yml` says which input-level figures to make; no fit settings, TREx configuration or fit is
involved. Run it in the Fit environment (`source Fit/setup.sh`, which provides ROOT and the plotting package):

```bash
python3 Postprocess/runDiagnostics.py                                  # every request of configs/diagnostics.yml
python3 Postprocess/runDiagnostics.py --plots composition              # one request (repeatable)
python3 Postprocess/runDiagnostics.py --family wprobe                  # one population (repeatable)
python3 Postprocess/runDiagnostics.py --plots generator_templates --redraw   # re-render from the saved numbers
python3 Postprocess/runDiagnostics.py --config my_diagnostics.yml --dry-run  # check a configuration, list the units
```

The YAML has five parts. `postprocess_config` names the production configuration, whose `output_root` is the input
collection read (`--inputs DIR` reads another one); `output_root` is the figure directory (relative to the input
collection; `--output-root DIR` overrides). `samples` gives the nominal prediction of each topology (main process,
backgrounds, data) by the names of `sample_naming.SOURCE_REGISTRY`; a mapped product is named by its stem
(`Zll_Z_jets_SherpaShape_MadGraphYield`: MadGraph yields, Sherpa conditional shapes). `regions` gives the categories
of each population with the keys of the `[regions.*]` sections of a fit settings INI (same checks: the subdivision
thresholds are those of the projected inputs). `comparisons` names main-process generator comparisons: a reference
and alternatives of one topology; the backgrounds stay those of `samples` and every ratio is to the reference.
`plots` lists named requests, each one `kind`:

| kind | Figures (in `<output_root>/<request>/...`) | Reads |
|---|---|---|
| `controls` | Data/MC of the FastFrames selection controls stacked by process, process yields (`variables:` restricts) | `all/` |
| `composition` | b/c/light and ordered W-pair composition per PCBT interval and pT, Z HIER3 yields, P(f \| category) and P(category \| f), W1/W2 flavour marginals, W SV states, fine SV Data/MC (`figures:` restricts) | `splitByPt/` |
| `efficiencies` | exclusive and cumulative PCBT efficiencies; with `comparisons`, the alternative's and the truth SF eff(alternative) / eff(reference) per population | `splitByPt/` |
| `templates` | per region and truth class (b, c, light; ordered W pairs): yields and unit-area shapes of reference and alternative with their ratio, the unit-area responses (No SV included), the conditional children as categories (`views:`, `scale:`, `select:`) | `splitByPt/` |

Every request takes `populations` (blep, wprobe, zll) and `comparisons` (for `controls` and `composition`: one set of
figures per sample with that sample as main process). `select` for `templates` is `representative` (one pT cell, the
SV-binned and subdivided parents), `all`, or exact bins of the configured grid: `pt`, `pcbt`, `child`, `flavours` for
b-enhanced and Z+jets; `w1_pt`, `w2_pt`, `w1_pcbt`, `w2_pcbt`, `child` and `pairs` (ordered W1, W2 flavours) for W
probes. A selection that the inputs cannot provide (a pT range that is not a bin, a jet flavour for W pairs) is a
configuration error. Example, charm SV templates at high pT:

```yaml
  high_pt_charm:
    kind: templates
    populations: [blep, zll]
    comparisons: [ttbar_generators, zll_generators]
    select: {pt: [140, 400], pcbt: [85-77], flavours: [c]}
    views: [yield, shape]
```

A request runs as independent units (one sample layout each). A missing input file or histogram stops only its unit;
`<output_root>/execution.csv` lists every unit with SUCCESS, NOT_REQUESTED, UNAVAILABLE_SOURCE (the missing file or
histogram), INVALID_CONFIGURATION or EXECUTION_ERROR. The exit code is 0 when everything requested was made, 1 when
inputs were missing, 2 on configuration or execution errors. Every figure has its numbers beside it (CSV, with a JSON
of what a redraw needs); `--redraw` re-renders the selected requests from them with the current `formats` and `scale`
without opening a ROOT file. A new selection or sample needs a new extraction: each extraction records what its
numbers depend on (input collection, samples, pT grid, region subdivisions, `select`, `variables`) in
`extraction_<topology>.json`, and `--redraw` refuses a unit whose current definition differs. The template response
small multiples are not redrawn.

`--settings INI` makes the same figures for the exact inputs of one fit (its samples, categories and, for MC-to-MC
settings, its alternative and pseudo-data) instead of `samples`, `regions` and `comparisons`.

`runDiagnostics.py <study> <topology>` runs one study of the `studies` section on the merged files (`--list-jobs`):
`probe-diagnostics` (continuous GN2 scores and score partitions of the probes, nominal vs alternative vs data; bLep
candidate ranking and W-probe origin) and `b-enh-diagnostics` (b-enhanced selection scans).
