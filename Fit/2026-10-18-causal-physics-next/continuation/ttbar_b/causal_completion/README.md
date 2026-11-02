# b truth-stage causal completion

## Full-production inputs and analysis status

The MC23E YAMLs point to `/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e/{PythiaSL,HerwigSL,SherpaSL}/ntuples`. Those exact paths contain completed ROOT files, each with a non-zombie `reco` TTree and 80 branches:

- Pythia: `ttbar_blep_stage_PythiaSL_601229_mc23e_fullsim.root`, 49,607,739 entries (12,957,129,916 bytes)
- Herwig: `ttbar_blep_stage_HerwigSL_601414_mc23e_fullsim.root`, 23,236,577 entries (6,097,368,842 bytes)
- Sherpa: `ttbar_blep_stage_SherpaSL_700809_mc23e_fullsim.root`, 56,455,667 entries (15,239,407,490 bytes)

These entry counts exactly match `TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json`, and its `/home/leet/FF/...` paths resolve to the same ROOT files/inodes. The full b-chain analysis is now running over these products and writes only to `results/production_scan/` and `plots/production_scan/`. At the last progress check it had processed Pythia entry 4,528,625 / 49,607,739; the loop was advancing at roughly 2.9k entries/s, with substantial PyROOT branch-lookup overhead. Do not use the representative-file stage tables below as final full-production conclusions.

The W provenance selected-parent counts and weighted totals are recorded for comparison by the full summary. They are not directly comparable to the b-chain stages: the W parent requires a selected muon plus bLep WP85 and bHad WP77, while the b pretag chain uses combined e/mu pretag selection and unique truth matching; its final stage also applies the existing bHad tag and truth-correct assignment. The selection distinction is retained in `TTBAR_B_W_PROVENANCE_CROSSCHECK.csv`.

## Representative-file results (superseded by the full scan)

The existing products in the `results/` and `plots/` directories at this level derive from one audited MC23E input file per source (Pythia 39,386 entries; Herwig 20,043; Sherpa 113,248). They are preserved as a diagnostic record only. Earlier they suggested an R-like Sherpa reconstruction difference and an m_lb wrong-assignment control, but those conclusions must be recomputed from the configured full-production inputs before use.

The representative-stage analyzer validates truth-side W-daughter identity, six-role match indices, and weight-squared consistency. Exact all-minus-one schema-3 matching sentinels are counted as unavailable matching, not zero candidates; a single candidate without a unique index remains non-unique. For full-source decisions, preserve these checks and the weighted effective support.

## Reproduction

From the repository root, after sourcing the Fit setup:

```bash
cd Fit
source setup.sh
MPLCONFIGDIR=/tmp/matplotlib python 2026-10-18-causal-physics-next/continuation/ttbar_b/causal_completion/scripts/analyze_full_truth_chain.py
```

This reads existing ROOT files only; it does not run FastFrames. The companion
`summary_full_b_truth_chain.py` derives first-stage, m_lb purity, provenance
cross-check, and plot products under `results/production_scan/decision/` and
`plots/production_scan/decision/` without overwriting the representative files
at `results/` or `plots/` in this directory.
