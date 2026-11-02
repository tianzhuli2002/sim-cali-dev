# Zll q/g truth-transfer diagnostics

This campaign isolates the non-fit truth-origin study from the active fit-side
work. FastFrames writes one sparse parent with the selected Zll calibration
probe pT, absolute eta, raw PCBT rank, raw `jet_TruthFlavour`, raw
`jet_PartonTruthLabelID`, and GN2v01 probability status. The physics selection
and event weights are taken from the maintained Zll frame and recorded in
`docs/SOURCE_AND_SELECTION.md`.

The three intended source groups are exact `2LOSZ_L` Run-3 MCMC reprocessings:

| Generator | DSIDs | Production tag | Campaign tags |
|---|---|---|---|
| Powheg+Pythia8 | 601189, 601190 | e8514 / p7266 | mc23a, mc23d, mc23e |
| Sherpa | 700786–700791 | e8514 / p7017 | mc23a, mc23d, mc23e |
| MadGraph+Pythia8 | 558480–558509 | e8575 / p7017 | mc23a, mc23d, mc23e |

Powheg's complete direct catalog and `NOSYS` normalization are reused from
`Fit/2026-10-16-corrected-sherpa-closure/`. The exact Sherpa and MadGraph
task-level DIDs are retained in `inputs/`; their complete file catalogs,
replicas, filelists, selected PMG rows, and `NOSYS` sums are written under
`/data/leet/FF/campaign_outputs/topology_qg_17_10/`.

## Commands

Run these from `/home/leet/FF` after sourcing ATLASLocalRootBase and setting up
Rucio:

```bash
source /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh
lsetup rucio
python3 sim_cali_test/Fit/2026-10-17-topology-qg/tools/catalog_zll_qg_inputs.py
```

Build and install the custom class to the isolated campaign location, then
write the campaign configs:

```bash
cmake -S sim_cali_test \
  -B /data/leet/FF/campaign_outputs/topology_qg_17_10/custom_build \
  -DCMAKE_PREFIX_PATH=/home/leet/FF/install \
  -DCMAKE_INSTALL_PREFIX=/data/leet/FF/campaign_outputs/topology_qg_17_10/custom_install
cmake --build /data/leet/FF/campaign_outputs/topology_qg_17_10/custom_build -j4
cmake --install /data/leet/FF/campaign_outputs/topology_qg_17_10/custom_build
python3 sim_cali_test/Fit/2026-10-17-topology-qg/tools/prepare_zll_qg_fastframes.py
python3 sim_cali_test/Fit/2026-10-17-topology-qg/tools/prepare_zll_qg_fastframes.py --smoke
```

The first production gate is one representative source file per generator,
followed by branch/vector, truth-partition, rank-closure, transfer-point, and
plot validation. Each weighted parent has a matching unit-weight sparse parent
with luminosity normalization disabled. The unit-weight parent supplies exact
per-cell probe counts; `THnSparse` stores weighted sums and SumW2 but does not
store raw per-cell fill counts. The smoke configs use one file selected from each exact
generator filelist and write to `/data/leet/FF/campaign_outputs/topology_qg_17_10/smoke/`.
Run each smoke batch config through `/home/leet/FF/fastframes/python/batch_submit.py`
with `--dry-run`, inspect the generated submission files, then submit the
resulting Condor description. Repeat for the `batch_smoke_zll_qg_counts_*.yml`
configs. Only after both weighted and count smokes pass should the weighted and
count production configs be submitted. Heavy ROOT outputs and logs live under
`/data`; small decision tables and plots live in this campaign's `results/`
directory.

`configs/qg_binning.yml` separates the stored parent axes from the analysis
axes. The parent pT bins are 20–40, 40–60, 60–140, 140–400 GeV plus an
explicit 400–10000 GeV QA bin; the stored |eta| bins are 0–0.6, 0.6–1.2,
1.2–1.8, and 1.8–2.5. The analysis grid starts with those same edges. If
support requires it, analysis eta edges can merge complete stored eta bins
without rerunning Zll production. Never split a stored bin. The ttbar adapter
recomputes event-cluster moments from ntuples on the selected analysis grid.
Raw rank values are retained, including the invalid sentinel and any
unexpected rank code.

`docs/TTBAR_ACCEPTANCE_CONTRACT.md` records the common parent fields and exact
ttbar input contract. It records the exact expected source families; production
paths are taken only from the audited catalog and are not guessed.
`docs/TRUTH_LABEL_SEMANTICS.md` records the producer evidence and the raw
`PartonTruthLabelID` category contract used by both topologies.

## Common aggregation and plots

`results/*/TRANSFER_TABLE.csv` is the canonical table. It includes the raw
parent and valid-rank sums, fixed-origin efficiencies, transfers, parent
fractions, closure checks, provenance, and composition-only/fixed-composition
counterfactuals. The plotter reads this table only.

For the Zll smoke and full sources:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python3 2026-10-17-topology-qg/tools/aggregate_qg_parent.py \
  --source-manifest 2026-10-17-topology-qg/inputs/zll_smoke_sources.csv \
  --output-dir 2026-10-17-topology-qg/results/smoke
python3 2026-10-17-topology-qg/tools/plot_qg_transfers.py \
  --data-dir 2026-10-17-topology-qg/results/smoke \
  --plot-dir 2026-10-17-topology-qg/results/plots/smoke
```

Full FastFrames outputs are one ROOT file per split job. After every exact
weighted and unit-weight job index exists for all three generators, merge the
200 matched shard pairs per generator. The merger checks each pair's exact
histogram key, six axes, entries, finite contents, weighted/count agreement,
and merged closure before atomically replacing the parent ROOT files. Then
build the full canonical tables and plots:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python3 2026-10-17-topology-qg/tools/merge_zll_qg_shards.py --jobs 200
python3 2026-10-17-topology-qg/tools/aggregate_qg_parent.py \
  --source-manifest 2026-10-17-topology-qg/inputs/zll_full_sources.csv \
  --output-dir 2026-10-17-topology-qg/results/zll_full
python3 2026-10-17-topology-qg/tools/plot_qg_transfers.py \
  --data-dir 2026-10-17-topology-qg/results/zll_full \
  --plot-dir 2026-10-17-topology-qg/results/plots/zll_full
```

The same aggregator and plotter accept the ttbar source adapter without
changing the common table shape. The ntuple adapter writes the six-axis sparse
parents plus event-cluster moments because each selected ttbar event can
contribute both W probes:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python3 2026-10-17-topology-qg/tools/prepare_ttbar_qg_fastframes.py --mode smoke
source /data/leet/FF/campaign_outputs/topology_qg_17_10/custom_class/build/setup.sh
python3 /home/leet/FF/fastframes/python/FastFrames.py \
  --config 2026-10-17-topology-qg/configs/smoke_ttbar_qg_pp8.yml \
  --step n --samples ttbar_qg_pp8_smoke --no_progress_bar
python3 /home/leet/FF/fastframes/python/FastFrames.py \
  --config 2026-10-17-topology-qg/configs/smoke_ttbar_qg_herwig.yml \
  --step n --samples ttbar_qg_herwig_smoke --no_progress_bar
python3 /home/leet/FF/fastframes/python/FastFrames.py \
  --config 2026-10-17-topology-qg/configs/smoke_ttbar_qg_sherpa.yml \
  --step n --samples ttbar_qg_sherpa_smoke --no_progress_bar
python3 2026-10-17-topology-qg/tools/aggregate_ttbar_qg_ntuple.py \
  --source-manifest 2026-10-17-topology-qg/inputs/ttbar_qg_smoke_ntuple_sources.csv
python3 2026-10-17-topology-qg/tools/aggregate_ttbar_qg_secondary.py \
  --source-manifest /data/leet/FF/campaign_outputs/topology_qg_17_10/ttbar_qg_adapter/ttbar_qg_source_manifest.csv
python3 2026-10-17-topology-qg/tools/aggregate_qg_parent.py \
  --source-manifest /data/leet/FF/campaign_outputs/topology_qg_17_10/ttbar_qg_adapter/ttbar_qg_source_manifest.csv \
  --output-dir 2026-10-17-topology-qg/results/ttbar_smoke
```

The ntuple config also retains `jet_is_good_fiducial_NOSYS`, the maintained
baseline-JVT mask with pT >= 20 GeV and |eta| < 2.5. The secondary adapter
uses it to compare valid-rank truth-light jets associated with a top W, other
top roles, non-top production, and unresolved truth association. It keeps
unresolved jets separate from non-top jets. Its `TTBAR_ASSOCIATION_*` tables
include category closure and PP8/Sherpa and Herwig/Sherpa transfers.

The same command produces `TTBAR_W_MATCHING_EVENTS.csv` for P(2W/1W/0W and
ambiguous states), `TTBAR_W_MATCHING_ORIGIN.csv` for the raw-label mixture
among all selected W probes, and `TTBAR_W_MATCHING_*` valid-rank truth-light
transfer tables. Event-cluster covariance is retained for both W probes in an
event. These are secondary results within events passing
`pass_ttbar_calibration_NOSYS`; they do not replace the W-probe headline
comparison. The `2W`/`1W`/`0W` categories are used only after the six-role
truth mask closes to the frame's W-daughter match count. Ambiguous and
unavailable states remain explicit.

Run the exact MCMC DID-state audit before preparing any full ttbar FastFrames
jobs. It checks all four intended DSIDs across mc23a/d/e and writes the current
Rucio state under the external campaign audit directory:

```bash
source /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh
lsetup rucio
python3 Fit/2026-10-17-topology-qg/tools/audit_ttbar_qg_sources.py
```

The refreshed exact Rucio source audit at 17:59 UTC on 17 October found
all twelve intended CNF_1LS_MCMC_7d7cf1c_output containers still open and
AVAILABLE, with 34 child DIDs across the twelve containers. The timestamped
snapshot is results/ttbar_source_status_20261017_1759UTC.csv; the current
mirror is results/ttbar_source_status_20261017.csv and the external status is
/data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_source_status.csv.
All three copies were verified byte-identical. The exact list-content snapshot
made at 14:15 UTC contained 4,188 file DIDs, 255,236,755 input events, and
330,477,185,872 bytes; every file had nonzero metadata and an available WAN
replica. The 12 cells were all represented. The frozen records are
audit/ttbar_files_open_snapshot_20261017_1415UTC.csv and
inputs/ttbar_filelist_open_snapshot_20261017_1415UTC.txt under the external
campaign directory. This is an open-source snapshot, not a closed production
catalog; the full catalog step below remains gated.

The 17:58 UTC PanDA run/finished queries showed ten target MCMC tasks active
(four running, six pending) and two done. Progress ranges from 31% to 99%; all
twelve report zero failed output files. Their exact JEDI IDs and file counters
are in the [campaign decision report](../2026-10-16-corrected-sherpa-closure/results/STAGE0_EXISTING_RESULTS_DECISION.md).
The 17:57 UTC Condor snapshot showed 342 Zll_QG jobs, all with JobStatus 2:
337 Sherpa and five MadGraph jobs.

The 17:59 UTC inventory contained 434 weighted shards (200 Powheg, 198
MadGraph, and 36 Sherpa) and 421 unit-weight shards (200 Powheg, 197 MadGraph,
and 24 Sherpa). Powheg had all 200 matched indices, MadGraph had 196, and
Sherpa had 18. MadGraph weighted-only indices were 128 and 139; count-only
index 105 remained. Sherpa weighted-only indices were 2, 7, 14, 22, 52, 55,
64, 71, 81, 84, 107, 114, 164, 177, 179, 185, 193, and 197; count-only
indices 48, 59, 70, 117, 154, and 186 remained. All 855 indexed files were
nonzero. The inventory and cumulative pair counts are in
results/ZLL_QG_LIVE_SHARD_AUDIT_20261017_1759UTC.csv.

The 17:59 UTC cumulative strict pair audit passed all 414 currently matched
pairs: 200 Powheg, 196 MadGraph, and 18 Sherpa. The 386 earlier validated
pairs remain unchanged. Eleven additional MadGraph pairs (indices 29, 49, 95,
99, 110, 141, 145, 159, 160, 164, and 189) and seventeen Sherpa pairs
(indices 3, 4, 9, 16, 32, 33, 40, 54, 74, 82, 108, 111, 129, 147, 153, 168,
and 195) passed ROOT class/axis, finite SumW/SumW2, count-integrality/closure,
entry-total, and parton-origin checks. Sherpa index 11 was revalidated at
17:27 UTC and is part of the earlier baseline. Detail records are in
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1720UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1724UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1727UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1729UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1730UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1733UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1734UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1735UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1736UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1737UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1740UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1742UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1749UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1750UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1751UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1755UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1756UTC.csv,
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1758UTC.csv, and
results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1759UTC.csv. The passing pairs
contain 25,052,013 Powheg, 104,327,658 MadGraph, and 30,970,176 Sherpa raw
probes (160,349,847 total). The single-shard repair (Condor cluster 3572322)
completed normally. Its count parent passed against the weighted Powheg index
28 with 125,744 selected entries and 981 populated count cells. The validated
replacement is now the canonical count shard; the original failed file is
preserved under
/data/leet/FF/campaign_outputs/topology_qg_17_10/retries/powheg_count_shard28_repair/original_bad/.
The production merge remains gated.

### Open-source ttbar schema preflight

While the source containers are open, a bounded preflight used one exact
median-index file from each DSID/campaign cell. The config is
`configs/ttbar_qg_open_snapshot_preflight_20261017_1415UTC.yml`; the exact
source manifest is
`inputs/ttbar_open_snapshot_preflight_20261017_1415UTC.csv`. Per-cell
`NOSYS` sumweights were computed from those same one-file lists. FastFrames
completed for all twelve cells, and the existing ttbar adapter processed the
resulting ntuples. The external outputs are under
`/data/leet/FF/campaign_outputs/topology_qg_17_10/open_snapshot_preflight_20261017_1415UTC/`.

Each output opened as a `reco` TTree with the required q/g branches. First,
middle, and last entries in every ntuple had the expected `mcChannelNumber`,
aligned jet vectors, valid W-probe indices/mask, finite event weights, and
`weight_total_squared_NOSYS = weight_total_NOSYS²`. The adapter then checked
every selected event: 28,263 selected events produced 56,526 W-probe fills,
with zero out-of-axis probes and nonzero valid-rank light probes in every
source cell. The three weighted and unit-count parents are six-dimensional
`THnSparse` objects with nonzero finite contents. This establishes input
access, branch compatibility, and adapter operation; one file per cell is not
a generator-transfer or model-selection result.

The selected Qmul replica for Sherpa 700809 mc23e stalled during remote
reading. FastFrames completed that cell from the alternate FAX replica after
the copied source file passed its Rucio Adler32 check (`7a6e140f`). The earlier
121 KB partial ntuple and temporary source copy were removed. The completed
alternate-replica ntuple is the one referenced by the preflight manifest.

Full config generation refuses an open or incomplete chain. Once all
containers are closed, use the exact full filelist and `NOSYS` sumweights built
from those same twelve source families:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python3 2026-10-17-topology-qg/tools/catalog_ttbar_qg_inputs.py
```

This closed-source catalog step refreshes `ttbar_files.csv`, selects exact
available WAN PFNs, writes the four-field FastFrames filelist, and derives
nonzero `NOSYS` sumweights from those same files. It fails without replacing the
production catalog while any source container is open.

Then prepare the full configs:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python3 2026-10-17-topology-qg/tools/audit_ttbar_qg_sources.py
python3 2026-10-17-topology-qg/tools/prepare_ttbar_qg_fastframes.py \
  --mode full \
  --source-manifest /data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_files.csv \
  --source-status /data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_source_status.csv \
  --input-filelist /data/leet/FF/campaign_outputs/topology_qg_17_10/inputs/ttbar_filelist.txt \
  --sumweights /data/leet/FF/campaign_outputs/topology_qg_17_10/inputs/ttbar_sum_of_weights.txt
```

The resulting `batch_ttbar_qg_{pp8,herwig,sherpa}.yml` files are step-n
FastFrames jobs. Inspect the exact PFNs and generated split configs, then run
them through `/home/leet/FF/fastframes/python/batch_submit.py`. The isolated
ttbar PMG subset in `inputs/PMGxsecDB_mc23_ttbar_qg.txt` is copied from the
2026-10-16 CVMFS PMG database and contains the exact e8514/e8562 rows; it does
not replace the per-file `NOSYS` sumweights.
