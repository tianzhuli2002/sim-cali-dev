# Full flavour/origin truth-transfer study

This campaign extends the validated 2026-10-17 q/g study. Existing W-probe
ttbar ntuples and Zll weighted parents are reused; the only new ttbar
FastFrames pass is the selected electron-channel bLep population. `ZLL_COUNT_RECOVERY.md`
records recovery of the 19 absent Sherpa count shards, correction of Sherpa
index 45, and validation of all three isolated merged count parents.

## Contracts and audit

- `TRUTH_ORIGIN_CONTRACT.md` freezes the raw truth classifier and its limits.
- `TRUTH_BRANCH_AUDIT.csv` contains branch inventories, types, shapes,
  sampled availability/value ranges, cross-tabs, and the Run-2/Run-3 schema
  comparison.
- `SELECTION_AND_PROBE_CONTRACT.md` records the active selected probes,
  selections, ranks, and event weights.

## Reproduction

The final metadata preparation is reproducible with:

```bash
python3 Fit/2026-10-19-flavour-origin/tools/prepare_electron_blep_production.py
```

The selected-probe smoke regression, which compares the generalized W-light
and Zll-light cells with the previous campaign, is:

```bash
python3 Fit/2026-10-19-flavour-origin/tools/build_flavour_origin_tables.py \
  --ttbar-w-manifest Fit/2026-10-19-flavour-origin/smoke/ttbar_smoke_manifest.csv \
  --zll-manifest Fit/2026-10-17-topology-qg/inputs/zll_smoke_sources.csv \
  --electron-manifest Fit/2026-10-19-flavour-origin/smoke/electron_smoke_manifest.csv \
  --no-parquet \
  --regression-baseline Fit/2026-10-17-topology-qg/results/smoke/TRANSFER_TABLE.csv \
  --output-dir /data/leet/FF/campaign_outputs/flavour_origin_19_10/smoke/regression_tables
```

The smoke result matched all 168 comparable PP8/Sherpa light transfer cells
within relative/absolute tolerance `1e-9`. The electron smoke manifest is
`smoke/electron_smoke_manifest.csv`; it also exercises the pooled ttbar path
and checks that combined raw yields and event-cluster moments equal the sum
of the electron and muon populations.

After all 24 electron DSID×campaign groups have 20 valid ntuple shards, freeze
the exact shard list, recover/merge the missing Zll counts, and build the
complete tables with:

```bash
python3 Fit/2026-10-19-flavour-origin/tools/collect_electron_ntuple_manifest.py
python3 Fit/2026-10-19-flavour-origin/tools/prepare_zll_count_recovery.py --extra-sherpa-index 45
# The exact recovery indices and reasons are listed in
# ZLL_COUNT_RECOVERY_SHARDS.csv; submit only those Sherpa lines from inputSamples.txt.
python3 Fit/2026-10-19-flavour-origin/tools/merge_zll_count_parents.py
python3 Fit/2026-10-19-flavour-origin/tools/build_flavour_origin_tables.py \
  --electron-manifest Fit/2026-10-19-flavour-origin/SOURCE_MANIFEST_ELECTRON_NTUPLES.csv \
  --zll-manifest Fit/2026-10-19-flavour-origin/ZLL_SOURCE_MANIFEST.csv \
  --output-dir /data/leet/FF/campaign_outputs/flavour_origin_19_10/results
python3 Fit/2026-10-19-flavour-origin/tools/plot_flavour_origin.py
python3 Fit/2026-10-19-flavour-origin/tools/summarize_flavour_origin.py \
  --tables /data/leet/FF/campaign_outputs/flavour_origin_19_10/results \
  --report Fit/2026-10-19-flavour-origin/QUANTITATIVE_INTERPRETATION.md
```

The six electron ntuple batch configurations are in `configs/` and were
submitted to Condor clusters `3805293`–`3805298` (160 jobs total; 20 per
single-DSID sample and 40 per two-DSID Sherpa sample). Batch submission
configuration and submit files are retained under
`/home/leet/FF/fastframes/python/BatchSubmission_<timestamp>/`; scheduler
stdout, stderr, and log files are retained under
`/home/leet/FF/BatchSubmission_<timestamp>/`. The cluster-to-path mapping is
recorded in `BATCH_SUBMISSION.csv`.

The builder takes `--workers N` (shard-parallel; shard yields and event
moments are additive, and the parallel smoke output is bit-identical to the
serial one). The login node allows about 4 CPUs per user, so run it detached:

```bash
setsid nohup python3 Fit/2026-10-19-flavour-origin/tools/build_flavour_origin_tables.py \
  --electron-manifest Fit/2026-10-19-flavour-origin/SOURCE_MANIFEST_ELECTRON_NTUPLES.csv \
  --zll-manifest Fit/2026-10-19-flavour-origin/ZLL_SOURCE_MANIFEST.csv \
  --workers 4 --output-dir /data/leet/FF/campaign_outputs/flavour_origin_19_10/results \
  > Fit/2026-10-19-flavour-origin/logs/build_full.log 2>&1 < /dev/null &
```

## Curated Run-3 figures

The final talk-level plot set (18 primary SF figures, 18 topology-ratio
heatmaps, composition and ttbar hard-origin figures) is regenerated from the
validated CSV tables only:

```bash
cd Fit/2026-10-19-flavour-origin/tools
python3 plot_primary_flavour_origin_results.py
```

Output goes to `/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final/`
with `PLOTTED_VALUES.csv` and `PLOT_VALIDATION.txt`. The script fails if any
plotted value differs from its source row or if an invalid cell is drawn.

## Final figures v2 (`plots/final_v2/`)

Redesigned set; the earlier `plots/final/` set is kept unchanged. It is rebuilt
from the validated CSV tables only, in two steps:

```bash
cd Fit/2026-10-19-flavour-origin/tools
python3 build_eta_integrated_tables.py      # |eta|-integrated SF and ratio tables, with self-tests
python3 plot_flavour_origin_final_v2.py     # all figures + PLOTTED_VALUES.csv + PLOT_VALIDATION.txt (~2.5 min)
```

| folder | content |
|---|---|
| `composition/` | q-/g-like/other stacked bars per flavour: `*_integrated`, `*_by_pt` |
| `sf_native/` | 18 figures (flavour x PCBT): top row tt combined vs Z->ll, bottom row tt e / tt mu / Z->ll; columns inclusive / q-like / g-like; true pT axis with bin ranges |
| `overview/` | per flavour, 100(SF-1)% for 4 populations x 3 categories, PCBT x pT |
| `ratio_common_grid/` | per flavour, 100(SF_tt/SF_Z - 1)% for combined/e/mu over Z, PCBT x pT |
| `hard_origin/` | top-decay role -> final-jet association matrix; SF at fixed hard role (q-/b-associated and a separate rare g-associated diagnostic) |
| `diagnostics_eta/` | |eta|-resolved SF and ratio figures (appendix) |

Data provenance: `results/RUN3_ETA_INTEGRATED_SF.csv` and
`RUN3_ETA_INTEGRATED_RATIOS.csv` sum the four |eta| cells of each pT bin from
the primitive yields of `FULL_FLAVOUR_ORIGIN_SF_TABLE.csv` (SFs are never
averaged; the muon cross-cell event term is neglected). The builder fails
unless it reproduces every canonical cell's SF, error and support status, every
single-cell ratio of `REGION_TOPOLOGY_RATIOS.csv`, and the fully integrated
`RUN3_INTEGRATED_TRANSFER.csv`. Composition comes from `PARTITION_CLOSURE.csv`,
hard-origin figures from `hard_role/run3_results/`. Ratio uncertainties are in
`RUN3_ETA_INTEGRATED_RATIOS.csv`, not in the heatmap cells. In the heatmaps a
cell is grey italic when its support is LOW_SUPPORT or its uncertainty exceeds
20 percentage points; the status itself is unchanged in the tables.

**pT binning.** ttbar native bins (20-40, 40-60, 60-140, 140-400 GeV) equal the
common comparison grid. The validated Zll summary parents were booked with the
same common edges, so the native Zll bins 20-50, 50-100, 100-150, 150-300 GeV
are not in any table, and no compact Zll ntuple exists to rebuild them; Zll is
plotted on its actual (common) bin ranges and labelled so. Native Zll bins need
a new FastFrames pass over the Zll PP8 and Sherpa upstream files with the probe-pT axis
edges changed (plus a QA overflow bin above 300 GeV). Ratios only divide rows with identical pT
edges (checked).

**q-/g-associated vs q-/g-like.** q-/g-associated is a final-jet
PartonTruthLabelID classification. For genuine ttbar W/top decay quarks it agrees
with the known hard ancestry at >99% (W->u/d/s 99.1/99.5%, W->c 99.5/99.6%,
top-b 99.4/99.6% for PP8/Sherpa), so it is a strong practical proxy for q-like/g-like
origin in those populations; it is not claimed to be a complete generator-level
hard-ancestry definition, especially for Z+jets, where no recoil-parton role exists
(`ZLL_HARD_ORIGIN_AUDIT.md`).

## Final presentation v3 (`plots/final_v3/`)

Regenerate the presentation from the validated CSV tables with one command from
the repository root:

```bash
cd Fit && source setup.sh && python3 2026-10-19-flavour-origin/tools/plot_flavour_origin_final_v3.py
```

All ttbar/Z→ll comparisons use the common pT bins 20–40, 40–60, 60–140 and
140–400 GeV. The plotter rechecks the eta-integrated SFs from primitive yields
and event-cluster moments, checks pooled ttbar against e+μ primitive sums, and
does not interpolate or remap SFs. Existing table statistics are retained,
including the documented omission of the cross-eta event-cluster term for
two-probe μ events.

The output has 6 composition figures, 18 combined-ttbar/Z→ll headline SF
figures, 54 single-panel region figures, 9 ratio summaries, 2 hard-origin
figures and 2 targeted eta diagnostics. Filled markers are supported; open,
faded markers are low support. Main SF and ratio figures integrate over
|η| < 2.5; detailed eta dependence is kept under `diagnostics_eta/`.

Here q-associated and g-associated mean the final-jet
`jet_PartonTruthLabelID` categories (also called q-like and g-like in figure
labels). This is a practical q-like proxy for the validated ttbar W/top decay
populations, not a hard-process ancestry definition for Z→ll.

## Final presentation v4 (`plots/final_v4/`)

Regenerate the eta-resolved presentation from the validated CSV tables:

```bash
cd Fit && source setup.sh && python3 2026-10-19-flavour-origin/tools/plot_flavour_origin_final_v4.py
```

All ttbar/Z→ll plots use pT bins 20–40, 40–60, 60–140 and 140–400 GeV and
|η| bins 0.0–0.6, 0.6–1.2, 1.2–1.8 and 1.8–2.5. Headline-plot colour denotes
Inclusive, q-associated or g-associated; filled/open circles denote ttbar/Z→ll,
with a faint connector only between each matched pair. Region plots use a fixed
colour/marker for tt combined, e+jets, μ+jets and Z→ll. Faded points are
low-support cells; invalid cells are blank. The q/g labels are
`jet_PartonTruthLabelID` association categories (q-like/g-like shorthand), not
hard-process ancestry labels for Z→ll.

The output contains 18 four-eta-panel headline figures, 54 four-eta-panel
regional figures, six composition figures, nine ratio summaries, two
hard-origin figures, two targeted eta-SF diagnostics and five eta-ratio
diagnostics (light 90–85 inclusive/q, charm 77–70 inclusive/q, and charm
65–0 g-associated). Main raw-SF figures retain pT×|η|; the v3 eta-integrated
figures remain unchanged. Outputs and cell-level checks are saved under
`/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v4/`.

## Hard-process roles (Run 3 ttbar)

`ZLL_HARD_ORIGIN_AUDIT.md` records that no Z+jets recoil-parton role exists;
Zll keeps the jet-level association only. For ttbar,
`TTBAR_HARD_ROLE_CONTRACT.md` defines `hard_origin` (top-decay role) next to
the jet-level association. The saved compact role masks are only valid for
Run-3 Sherpa, so the roles are rebuilt from the upstream MCMC:

```bash
export X509_USER_PROXY=/home/leet/x509_u15778
# compact (DSID, run, event, nJets) for the union of electron and muon shards
python3 Fit/2026-10-19-flavour-origin/tools/extract_ttbar_role_sidecar.py keys
# one pass over each upstream file (Run3_sherpa and Run3_pp8 groups are first;
# the run was stopped after them, Run 2 and Herwig are not used)
python3 Fit/2026-10-19-flavour-origin/tools/extract_ttbar_role_sidecar.py extract --workers 6
python3 Fit/2026-10-19-flavour-origin/tools/extract_ttbar_role_sidecar.py align --dsid 700809 --dsid 700810
python3 Fit/2026-10-19-flavour-origin/tools/extract_ttbar_role_sidecar.py align --dsid 601229
python3 Fit/2026-10-19-flavour-origin/tools/build_ttbar_hard_origin_tables.py \
  --period Run3 --generator pp8 --generator sherpa --workers 2 \
  --output-dir /data/leet/FF/campaign_outputs/flavour_origin_19_10/hard_role/run3_results
python3 Fit/2026-10-19-flavour-origin/tools/plot_ttbar_hard_origin.py \
  --tables /data/leet/FF/campaign_outputs/flavour_origin_19_10/hard_role/run3_results
```

The align step fails on any missing or duplicated event or a different jet
multiplicity. The table builder requires the rebuilt Run-3 Sherpa masks to
equal the saved frame masks jet by jet.

The complete tables are built from selected-probe inputs. Plotting reads the
CSV tables only; it does not reopen ROOT inputs or redefine selections.
`ORIGIN_CROSS_MOMENTS.csv` stores the same-event cross-products between
quark-associated, gluon-associated, and other-origin probes. The composition
counterfactual uses these moments to propagate its MC statistical error with
the event-cluster delta method.

The canonical SF and composition products use only the common `20–400 GeV`
grid. The existing `400–10000 GeV` parent bin is retained in `HIGH_PT_QA.csv`
for yield and six-rank partition checks only.

## Final presentation v5 (`plots/final_v5/`)

Regenerate the PP8/Sherpa and Zll MadGraph+Pythia8/Sherpa figures and
diagnostics from the validated tables:

```bash
cd Fit && source setup.sh && python3 2026-10-19-flavour-origin/tools/plot_flavour_origin_final_v5.py
```

The outputs are under
`/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v5/`.
The PP8/Sherpa branch has 18 four-eta headline plots, 54 regional plots, three
topology atlases, nine regional-driver atlases, six composition figures, nine
ratio summaries, two hard-origin figures, two generator-decomposition plots,
six PCBT migration plots and the charm high-pT g-associated QA table. The Zll
MG+Pythia8/Sherpa branch has 18 headline plots, three transfer atlases, six
composition figures and six PCBT migration plots.

**Generator provenance.** In the current topology comparison, `pp8` means
Powheg+Pythia8 for ttbar (DSID 601229) and for Z→ll (DSIDs 601189–601190);
their Sherpa partners are ttbar DSIDs 700809–700810 and Zll DSIDs 700786–700791.
Zll MadGraph+Pythia8 is a separate existing source (DSIDs 558480–558509), with
the same leading baseline-JVT `Zll_pass_calibration_NOSYS` probe definition as
Zll Sherpa. Its common-grid primitive cells are already in
`FULL_FLAVOUR_ORIGIN_SF_TABLE.csv` as `MadGraph/Sherpa`; no new table build or
production was required. Full source paths and provenance are in
`results/SOURCE_MANIFEST.csv` and `final_v5/GENERATOR_PROVENANCE.txt`.

All raw comparisons use pT bins 20–40, 40–60, 60–140 and 140–400 GeV and |η|
bins 0.0–0.6, 0.6–1.2, 1.2–1.8 and 1.8–2.5. In topology headlines, colour
denotes Inclusive/q-associated/g-associated and filled/open markers denote
ttbar/Z→ll; thin connectors join only the matched pair. Regional plots use a
fixed population colour/marker. Every drawable point has full opacity; error
bars show its uncertainty, invalid cells are blank, and weak-support cells do
not set the raw-SF axes. q-/g-associated means the final-jet
`jet_PartonTruthLabelID` category; it is a practical q-like proxy for genuine
ttbar W/top decay jets, not a hard-ancestry definition for Z→ll. Atlas cells
beyond the compact colour scale carry a small direction marker; exact values
remain in `PLOTTED_VALUES.csv`.

Exclusive PCBT efficiencies close to unity. Cumulative central efficiencies
sum exclusive numerator yields over their shared primitive denominator. Their
error bars use a conservative Cauchy bound because cross-rank event-cluster
moments are not stored in the canonical table. The existing v3 and v4 output
trees remain unchanged.

## final_v7 closure audit

The interrupted v7 presentation was audited on 2026-10-22 before continuing. Its 37 machine checks pass; all 191 PNG files have matching PDFs; and the cached W-position products reproduce from their saved primitives and cross moments. No ntuple rescan or v7 rerun was required. Details are recorded in [`FINAL_V7_AUDIT.md`](FINAL_V7_AUDIT.md). The v7 output and earlier `final_v3`–`final_v6` outputs remain unchanged.

## Final presentation v7 (`plots/final_v7/`)

Build the consolidated headline set and complete backup figure suite from the
validated campaign tables and retained selected-probe inputs:

```bash
cd Fit && source setup.sh && python3 2026-10-19-flavour-origin/tools/plot_flavour_origin_final_v7.py
```

The output is under
`/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v7/`.
`00_HEADLINE/` contains nine figures. The full suite keeps both 18-figure raw
SF pairings, all conditional maps and residual families, direct Zll generator
comparisons, and the all-light-WP composition counterfactual. It also splits
the selected W probes into higher- and lower-pT candidates, closing each split
to the pooled event-level probe counts and weights. The saved top-role mask is
valid for Run-3 Sherpa only; PP8's all-zero role fields are marked unavailable.

The counterfactual uses an equal-weight mean of the ttbar/Zll and
Powheg+Pythia8/Sherpa selected-probe association fractions. Its statistical
uncertainty includes the saved cross-category event-cluster moments; ttbar-only
and Zll-only common-reference checks are recorded alongside it. See the v7
`README.md`, `CAPTIONS.md` and `VALIDATION.txt` for figure meanings, caveats,
source closure and numerical checks. The validated `final_v3` through
`final_v6` outputs are preserved.

Because the W-leading and W-subleading compositions differ, v7 also derives
targeted ttbar PhPy8/Sherpa SF maps for light PCBT 90–85 and charm PCBT 77–70.
The exact W1/W2 rank branches are used; numerator and denominator primitives
close to the pooled common-grid rows, and the leading/subleading SF-ratio
uncertainty retains same-event cross moments within each generator. These SF
maps use the canonical 20–400 GeV grid. The selected-probe composition plots
also retain the parent 400–10000 GeV overflow interval; those overflow probes
are not assigned to a common-grid SF cell.

## final_v8 region-specific composition study

The targeted light PCBT 90–85 study and its interpretation are under
`/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v8/`.
It reuses the audited v7 canonical tables and W caches; it does not scan
ntuples or rerun production. The headline interpretation, figure captions,
cellwise counterfactuals, residual tests, and full systematic backup are in
that output directory. The v7 audit is recorded in `FINAL_V7_AUDIT.md`.

To rebuild v8 after moving/removing an existing output directory:

```bash
cd Fit && source setup.sh && python3 2026-10-19-flavour-origin/tools/plot_flavour_origin_final_v8.py \
  --output /data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v8
```
