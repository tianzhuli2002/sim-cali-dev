# Postprocess

Postprocess merges the FastFrames histograms, prepares the fit inputs and
combines parent yields and conditional shapes from different generators
where needed. The same input collection can be used by several fits.

| Command | Purpose |
|---|---|
| `runPostprocessing.py` | merge the FastFrames outputs, prepare the fit inputs, map generator templates |
| `runDiagnostics.py` | input diagnostics: checks of one fit's inputs, generator comparisons, specialised studies |

Run the production commands from the repository root:

```bash
source Postprocess/setup.sh
```

The input diagnostics use the Fit environment (see below). Shared selections and sample definitions are in
`selection_catalogue.py` and `sample_naming.py`; `sample_naming.SOURCE_REGISTRY` lists every sample stem with its
role (primary, background, data, component, validation), its generator and the run periods with a merged product.

## Configuration and output

`configs/postprocess.yml` is the one maintained configuration. Edit its paths for a production (or keep a site copy
and pass `--config FILE`):

- `output_root`; `samples.<topology>.source_dir` (FastFrames output directory, overridable per output) and, for every
  merged file `<stem>_<run2|run3>.root`, its FastFrames inputs (`outputs:`). The inputs must be samples
  `<stem>_<year>` of the same run period, of the stem itself or of its components (the Sherpa-mix nominal); stems
  and periods are checked against `sample_naming.SOURCE_REGISTRY`. The Run-3 data, nominal ttbar and ttbar
  backgrounds have their own `source_dir` (in the reference production they were made separately, with the 2023
  electron-trigger list);
- `binning`: the physical pT grids (`calibration_pt` 20, 40, 60, 140, 400 GeV for every population, `zll_native_pt`
  20, 50, 100, 150, 300 GeV for Z+jets);
- `projections`: which merged files are projected, the bLep selections (`base`, `WAnti90`), the W raw-GN2 pairs, the
  lepton channels of the W probes (`wprobe_leptons`: `muon`, `electron`, each under its own names), the optional
  `wprobe_mass_split` (dijet-mass categories of the 100-90 x 100-90 pairs, `_mjj_<a>to<b>`, and the `_correct` /
  `_wrong` components of the ll, lc, cl pairs; correct pairs only from `correct_pair_files`), the optional
  `tau_split` (hadronic-tau parts `_tau0`, `_tau1`, `_tau2`, `_tau12` of the light W templates and `_tau0`, `_tau` of
  the light b-enhanced templates), the optional Z `balanced_pt_bins` (bins of the common grid whose GN2v01 templates
  come from the balanced-selection parents), the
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

## Preparing the fit inputs

```bash
python3 Postprocess/runPostprocessing.py --list-jobs
python3 Postprocess/runPostprocessing.py merge ttbar --period run3 --local   # without --local: one HTCondor job per output
python3 Postprocess/runPostprocessing.py merge zll --period run3 --local
python3 Postprocess/runPostprocessing.py make-inputs ttbar --period run3     # or --only data_run3.root
python3 Postprocess/runPostprocessing.py make-inputs zll --period run3
```

The optional `dilepton` topology (`merge dilepton`, `make-inputs dilepton`; Run 3 only) reads the FastFrames
outputs of `TtbarDileptonCalibration.yml`, sums the two probe parents and writes `Dilepton_<sample>_run3.root` with
`pTSplits/Dilepton_passPCBTWP<k>` (`_b`, `_c`, `_l` for MC) per pT bin; 100-90 also split in min m(l, jet) at 150 GeV.

The W+c topology `wc` (`merge wc`, `make-inputs wc`; Run 3 only) reads the FastFrames outputs of
`WcSoftMuonCalibration.yml` (data there need the Z veto list, custom option `wc_z_veto_file`), applies
`projections.wc.selection` (`mt_min`, `max_jets`, `veto_rank` for SR, `control_rank` for CR; the SV-mass overflow is
added to the last bin) and writes `Wc_<sample>_run3.root` with, per pT bin,
`pTSplits/Wc_{OS,SS}_{el,mu}_{SR,CR}_passPCBTWP<k>` (MC also `_l`, `_c` single charm, `_b`, `_cc` double charm, `_p`
light label with a prompt soft muon), checked against the parent after the same selection.

For `Wc_W_jets_Sherpa_run3.root` it also writes `Wc_W_jets_Sherpa_toPythia8_run3.root` and
`Wc_W_jets_Sherpa_toHerwig7_run3.root`: the same histograms with the tagged intervals multiplied by the factors of
`projections.wc.generator_factors` and 100-90 adjusted so that every flavour keeps its yield in every sign, lepton,
region and pT bin (see `docs/physics_contract.md`). The three files are checked before any of them is published. A
100-90 factor that is <= 0 or undefined stops the job with the channel, flavour and yields; no file of that input is
published. The definitions are tested by `python3 -m unittest discover -s Postprocess/tests` (needs ROOT).

`--period run2|run3` restricts `merge` and `make-inputs` to the files of one run period (the period is read from the
file name); without it every configured file is processed, and a missing input of either period is an error.
`--only FILE` must name a file of the selected period.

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

## Generator-template mapping

The mappings below are used by the supplied settings (`--period` defaults to `run3`). Run `make-inputs` for both
generators before mapping them; `--dry-run` names the inputs and reports missing owners:

```bash
python3 Postprocess/runPostprocessing.py map-templates zll --yields Zll_Z_jets_MadGraph --templates Zll_Z_jets_Sherpa
python3 Postprocess/runPostprocessing.py map-templates zll --yields Zll_Z_jets_Powheg_Pythia --templates Zll_Z_jets_MadGraph
python3 Postprocess/runPostprocessing.py map-templates ttbar --yields ttbar_nonallhad --templates ttbar_nonallhad_Herwig \
    --fallback yields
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
`ttbar_nonallhad_SherpaSL_SherpaDL` is the Sherpa-only sum, built the same way from `ttbar_nonallhad_Sherpa` and
`ttbar_dilep_Sherpa` (700808). Both can be the nominal or the alternative (pseudo-data) of a fit.

## Reusing an input collection

A complete collection serves the whole fit matrix: data and MC-to-MC settings read the same `splitByPt/`. To change a
fit prescription (NFs, responses, regions, a provided pT grid), rerun only `genconfig`/`runfit`. Rerun `make-inputs`
only when the FastFrames output or the projection changes, and `map-templates` when an owner changes. To build a new
collection from existing merged files, link them into `<new root>/all/` and run `make-inputs` and `map-templates`
with `--output-root <new root>`.

## Output validation and resuming production

- Outputs are written to a temporary file and published atomically. An existing output is an error unless `--resume`
  (reuse valid outputs, rebuild stale ones) or `--force`. `--dry-run` prints the resolved plan and checks the inputs.
- Shard families must be complete (`Njobs/jobIndex`); ambiguous or unreadable inputs are errors.
- Each `hadd` call merges at most 100 files (the StatAnalysis 0.8.0 `hadd` batch mode above 127 inputs can drop
  histograms); every merge checks that each output key is readable and holds the summed entries of its inputs.
- Parents are booked for `NOSYS` only: the inputs support the statistical calibration, not a systematics production.

## Input diagnostics

`runDiagnostics.py` makes input-level figures; no TREx configuration or fit is needed. Run it in the Fit environment
(`source Fit/setup.sh`, which provides ROOT and the plotting package). It serves three purposes.

**Checks of the inputs of one fit.** With `--settings INI` the figures use exactly the samples, categories and pT bins
of that fit and its input collection:

```bash
python3 Postprocess/runDiagnostics.py --settings "$S"                         # every applicable request
python3 Postprocess/runDiagnostics.py --settings "$S" --plots composition --family wprobe
python3 Postprocess/runDiagnostics.py --settings "$S" --dry-run               # the resolved plan only
```

The output goes to `<input collection>/diagnostics/<fit name>/` (`--output-root DIR` overrides). For a data fit the
requests are the selection controls (Data/MC), the flavour composition and the PCBT efficiencies. For an MC-to-MC fit
the generator requests compare its nominal with its alternative (truth SFs and templates). A request that does not
apply to the fit, such as a generator comparison for a data fit, is listed as `NOT_APPLICABLE` with the reason.

**Generator comparisons.** Without `--settings`, `configs/diagnostics.yml` defines the samples, categories and the
named generator comparisons, independently of any fit:

```bash
python3 Postprocess/runDiagnostics.py                                  # every enabled request of configs/diagnostics.yml
python3 Postprocess/runDiagnostics.py --plots truth_scale_factors      # one request (repeatable)
python3 Postprocess/runDiagnostics.py --family wprobe                  # one population (repeatable)
python3 Postprocess/runDiagnostics.py --plots generator_templates --redraw   # re-render from the saved numbers
python3 Postprocess/runDiagnostics.py --config my_diagnostics.yml --dry-run  # check a configuration, list the units
```

**Specialised studies.** `runDiagnostics.py <study> <topology>` runs one study of the `studies` section on the merged
files (`--list-jobs`): `probe-diagnostics ttbar|zll` (continuous GN2 scores and score partitions of the probes,
nominal vs alternative vs data; bLep candidate ranking and W-probe origin) and `b-enh-diagnostics ttbar` (b-enhanced
selection scans, flavour composition and the check that the fixed-WP rank and raw-score W anti-tag selections agree).

### The diagnostics configuration

`postprocess_config` names the production configuration, whose `output_root` is the input collection read (`--inputs
DIR` reads another one); `output_root` is the figure directory (relative to the input collection; `--output-root DIR`
overrides). `samples` gives the nominal prediction of each topology (main process, backgrounds, data) by the names of
`sample_naming.SOURCE_REGISTRY`; a mapped product is named by its stem (`Zll_Z_jets_SherpaShape_MadGraphYield`:
MadGraph yields, Sherpa conditional shapes). `regions` gives the categories of each population with the keys of the
`[regions.*]` sections of a fit settings INI (the subdivision thresholds are those of the projected inputs).
`comparisons` names main-process generator comparisons: a reference and alternatives of one topology; the backgrounds
stay those of `samples` and every ratio is to the reference. `plots` lists named requests, each of one `kind`:

| kind | Figures (in `<output_root>/<request>/...`) | Reads |
|---|---|---|
| `controls` | Data/MC of the FastFrames selection controls stacked by process, process yields (`variables:` restricts) | `all/` |
| `composition` | b/c/light and ordered W-pair composition per PCBT interval and pT, Z HIER3 yields, P(f \| category) and P(category \| f), W1/W2 flavour marginals, W SV states, fine SV Data/MC (`figures:` restricts) | `splitByPt/` |
| `efficiencies` | exclusive and cumulative PCBT efficiencies; with `comparisons`, the alternative's and the truth SF eff(alternative) / eff(reference) per population | `splitByPt/` |
| `templates` | per region and truth class (b, c, light; ordered W pairs): yields and unit-area shapes of reference and alternative with their ratio, the unit-area responses (No SV included), the conditional children as categories (`views:`, `scale:`, `select:`) | `splitByPt/` |

Every request takes `populations` (blep, wprobe, zll), `comparisons` (for `controls` and `composition`: one set of
figures per sample with that sample as main process) and `enabled: false`. `select` for `templates` is
`representative` (one pT cell, the SV-binned and subdivided parents), `all`, or exact bins of the configured grid:
`pt`, `pcbt`, `child`, `flavours` for b-enhanced and Z+jets; `w1_pt`, `w2_pt`, `w1_pcbt`, `w2_pcbt`, `child` and
`pairs` (ordered W1, W2 flavours) for W probes. A selection that the inputs cannot provide (a pT range that is not a
bin, a jet flavour for W pairs) is a configuration error. The `high_pt_charm` request is a targeted example of such a
selection (charm SV templates at 140–400 GeV).

A request runs as independent units (one sample layout each). A missing input file or histogram stops only its unit;
`<output_root>/execution.csv` (`plan.csv` for `--dry-run`) lists every unit with SUCCESS, NOT_REQUESTED,
NOT_APPLICABLE, UNAVAILABLE_SOURCE (the missing file or histogram), INVALID_CONFIGURATION or EXECUTION_ERROR. The exit
code is 0 when everything requested was made, 1 when inputs were missing, 2 on configuration or execution errors.
Every figure has its numbers beside it (CSV, with a JSON of what a redraw needs); `--redraw` re-renders the selected
requests from them with the current `formats` and `scale` without opening a ROOT file. Each extraction records what
its numbers depend on (input collection, samples, pT grid, region subdivisions, `select`, `variables`) in
`extraction_<topology>.json`, and `--redraw` refuses a unit whose current definition differs. The template response
small multiples are not redrawn.
