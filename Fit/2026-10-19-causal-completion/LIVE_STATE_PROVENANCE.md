# Live state and provenance

## Repository state

- Repository: `/home/leet/FF/sim_cali_test`
- Branch: `refactor/p2-full-architecture`
- Fit environment was initialized with `cd Fit && source setup.sh` before the
  b ROOT validation scan.
- The branch already contained many unrelated modified and untracked paths.
  No reset, clean, or maintained analysis-model changes were made for this
  continuation. New scripts and result documents are under
  `Fit/2026-10-19-causal-completion/`.
- Existing campaign outputs and all `/data` inputs below were read-only.

## Source files used

### ttbar b truth chain

The exact input directory is
`/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e/`.
The full chain uses the MC23E Pythia, Herwig, and Sherpa `reco` TTrees with
49,607,739, 23,236,577, and 56,455,667 entries respectively. Source file
paths, schema, event counters, SumW/Sumw2 provenance, and the explicit
schema-3 match-unavailable sentinel definition are in
`b/full_production_scan_retry_20261019/TTBAR_B_TRUTH_CHAIN_PROVENANCE.json`.
The full direct unique-index bound validator reads the same exact trees,
including each event's `jet_pt` collection.

### ttbar W direct-M and W-quality source

The W source uses the same three MC23E `reco` trees and the exact existing
`MuonCalibrationTruthParent` selection. Hard-W daughters are the direct
after-FSR truth roles; two roles cannot share one reconstructed jet. The
`unknown` state remains separate from 0W/1W/2W. The full scan checks selected
parent event count, SumW, and Sumw2 against the independent source provenance.

### Zll V candidate

The corrected candidate is isolated under `z_v/validated_candidate/`; its
endpoint overlays and fit outputs are not written to a prior campaign. The
correctness log documents the seven HistoFiles per aggregate sample and the
candidate-local missing-histogram fail-fast check.

### q/g source

The q/g study reads the exact full-stat Zll q/g ROOT parents recorded in
`Fit/2026-10-19-flavour-origin/ZLL_SOURCE_MANIFEST.csv` and the completed
ttbar-W truth-transfer tables. The available Zll sparse histogram axes are
pT, |eta|, PCBT rank, truth flavour, parton label, and GN2 probability status.
No selected-probe Zll ntuples or equivalent CvsLight-child × SV-state source
product were available in the inspected campaign inputs.

## Live-process snapshot

At `2026-10-19 19:50 UTC`, the read-only scans below were still active and
showing increasing `rchar` in `/proc/<pid>/io`:

| PID | Work | State at snapshot | Output handling |
|---:|---|---|---|
| 1764781 | Full corrected-GeV W-HyPER-m_jj purity pass | Active, 25 min elapsed, about 3.73 TB `rchar`; reading the Pythia source. It validates the selected-parent partition and source SumW/Sumw2. | Writes only `w/W_CORRECTED_MJJ_PURITY.csv` and provenance after all three generators complete. |
| 1848816 | Independent b unique-match index-bounds scan | Active, 13 min elapsed, about 1.37 TB `rchar`; reading the Pythia source. | Writes only `b/full_production_scan_retry_20261019/MATCH_INDEX_BOUNDS.json` after all three generators complete. |

The full b truth-chain analyzer (PID 467504) exited successfully and wrote the
retry products in the dedicated new directory. The full W direct-M source
analyzer finished its three sources and selected-parent closure, but its
Sherpa duplicate-role rows remain invalid; Pythia and Herwig direct-state
counts validate against the independent table. A corrected Sherpa-only pass
is queued after the active mjj scan. The first W source file has the separate
state-label and mjj-unit issues recorded in `CORRECTNESS_LOG.md`; it is
retained only as raw provenance.

The earlier flavour-origin builder (PID 170848) exited on an invalid
Run-3 Pythia selected electron bLep index (`-1/4`) at entry 43140 and wrote no
final q/g joint table. The partial hard-role sidecar extraction also exited;
its output is unused. No TREx process is active. The corrected Zll V exact
fits and four injections are complete. No exact alpha_M or combined fit is
active or accepted.

## Reproduction commands

Run ROOT/Fit commands from `Fit/` after `source setup.sh`.

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
.venv/bin/python 2026-10-19-causal-completion/b/validate_b_truth_match_index_bounds.py \
  --output-dir 2026-10-19-causal-completion/b/full_production_scan_retry_20261019
.venv/bin/python 2026-10-19-causal-completion/b/validate_b_full_products.py \
  2026-10-19-causal-completion/b/full_production_scan_retry_20261019
```

The b analyzer command that produced the retry products was:

```bash
PYTHONUNBUFFERED=1 .venv/bin/python \
  2026-10-19-causal-completion/b/analyze_full_b_truth_chain_uproot.py \
  --input-dir /data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e \
  --output-dir 2026-10-19-causal-completion/b/full_production_scan_retry_20261019 \
  --step-size '150 MB' --workers 2
```

The active W-HyPER-m_jj command is:

```bash
.venv/bin/python 2026-10-19-causal-completion/w/analyze_w_mjj_purity_uproot.py \
  --step-size '100 MB' --output-stem W_CORRECTED_MJJ_PURITY
```

The completed full direct-M scan was invoked as:

```bash
PYTHONUNBUFFERED=1 .venv/bin/python \
  2026-10-19-causal-completion/w/analyze_w_all_pair_uproot.py \
  --step-size '200 MB'
```

Its initial full output is preserved as provenance; the corrected Sherpa-only
source pass and downstream table rebuild are required before final W source
closure is reported.
