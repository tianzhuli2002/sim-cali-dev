# Full ttbar bLep truth-chain decision

## Live inputs and validation state

The authoritative scan is `full_production_scan_retry_20261019/`, read from
the three MC23E `reco` TTrees listed in
`TTBAR_B_TRUTH_CHAIN_PROVENANCE.json`. It covers 49,607,739 Pythia,
23,236,577 Herwig, and 56,455,667 Sherpa entries. The scanner wrote 180
generator × truth-pT × |eta| × stage cells, 120 alternative/Pythia transfer
rows, and 30 assignment × m_lb rows. The 50,000-entry-per-generator parity
check against the maintained PyROOT analyzer matched event counts exactly;
1,584 stage values and 90 m_lb values agreed within
`rel_tol=2e-10, abs_tol=2e-7`.

The independent full-file direct-index bounds pass is recorded in
`MATCH_INDEX_BOUNDS.json`: status `PASS`, with zero positive unique match
indices outside the per-event reco-jet collection in all three generators.
`validate_b_full_products.py` then passed the full output contract: 180 nested
stage cells, 120 generator-transfer rows, 30 m_lb rows, finite weights and
Sumw2, exact entry coverage, and zero bounds failures.

The schema table reports finite weights, consistent weight squares, and zero
side-, role-, or count-index mismatches for all three samples. Explicit
invalid-truth, sentinel/unavailable, and negative-weight counts are retained.
The schema-3 all-zero match-count / all-`-1` index sentinel is not interpreted
as a zero-efficiency physics state. Pythia has 3 fiducial truth events with
matching unavailable, Herwig 0, and Sherpa 0. Negative-weight event counts
are 183,814 Pythia, 86,771 Herwig, and 6,440,573 Sherpa; stage efficiencies
and transfer errors use the saved SumW and Sumw2, not raw event counts.

## Observation: first transfer differences

The nested chain is

```text
fiducial truth → matching available → reconstructed → unique match
→ pretag selected → correct assignment → final selected
```

Across the four fit-range truth-pT bins, the Sherpa/Pythia conditional
reconstruction-efficiency ratios span:

| truth pT [GeV] | ratio across the two |eta| bins |
|---|---:|
| 20–40 | 0.693–0.776 |
| 40–60 | 0.851–0.871 |
| 60–140 | 0.938–0.944 |
| 140–400 | 0.990–0.994 |

This is the first large, stable Sherpa source difference. Subsequent
unique-match ratios are 1.017–1.029 at 20–40 and approach unity at higher
pT; pretag-selection ratios are 1.001–1.040. Correct-assignment ratios are
lower, 0.819–0.969 over these bins. The final-selection ratios are
0.939–1.014. Thus the early Sherpa truth-to-reco loss is partly compensated
by later conditional selections, while assignment remains generator- and
pT-dependent.

Herwig has no comparable reconstruction loss: the Herwig/Pythia ratios are
0.981–0.987 at 20–40, 0.994–0.996 at 40–60, and within about 0.2% of unity
above 60 GeV. Unique-match transfer is within about 0.3% of unity. The first
broad, same-sign transfer beyond the descriptive 1% threshold is pretag
selection: 0.952–0.972 across the fit pT range. Correct-assignment transfer
is 0.964–0.999 and final-selection transfer is 0.939–0.947.

`TTBAR_B_FIRST_MATERIAL_TRANSFER.csv` applies an explicitly descriptive rule:
both eta-bin ratios must be on the same side of unity and at least 1% away.
It identifies Sherpa reconstruction as the first material difference in
20–140 GeV; for 140–400 GeV the first such difference is correct assignment.
For Herwig it identifies reconstruction at 20–40 and pretag selection in the
three higher fit bins. The full pT/eta detail remains in the transfer table;
the 1% rule is not an acceptance cut.

## Observation: m_lb assignment purity

The correct-assignment purity is calculated in the unique-match pretag sample
as `SumW(correct)/(SumW(correct)+SumW(wrong))`. Errors use the corresponding
Sumw2 terms. It rises through 100–150 GeV and falls sharply above 150 GeV:

| generator | 0–60 GeV | 60–100 GeV | 100–150 GeV | >150 GeV |
|---|---:|---:|---:|---:|
| Pythia | 0.5821 ± 0.0004 | 0.6549 ± 0.0002 | 0.6998 ± 0.0002 | 0.1924 ± 0.0005 |
| Herwig | 0.5619 ± 0.0006 | 0.6393 ± 0.0003 | 0.6888 ± 0.0003 | 0.1924 ± 0.0007 |
| Sherpa | 0.5011 ± 0.0017 | 0.6261 ± 0.0009 | 0.6800 ± 0.0008 | 0.1387 ± 0.0013 |

The fraction of correct assignments above 150 GeV is 1.60%, 1.63%, and
1.83% for Pythia, Herwig, and Sherpa, respectively. For wrong assignments it
is 11.95%, 11.52%, and 16.61%. This supplies a strong, physically interpretable
assignment-purity handle and supports retaining the existing m_lb split.

## Interpretation and decision

The full chain confirms two different patterns. Sherpa's dominant early
transfer difference is truth-to-reco response, with a second assignment
transfer difference. Herwig is much flatter at reconstruction but has a
small, broad pretag/final-selection deficit. The existing BNF3 pT-granular
bLep parent normalization is a reasonable common model for those source
transfers, while the measured m_lb split supplies the existing assignment
purity response.

**Decision:** retain common BNF3, the existing bLep c/l normalizations,
m_lb split, and AX0. The full chain gives no separate unexplained R/A effect
that warrants another free likelihood parameter. This is a model/uncertainty
interpretation, not a claim that the generators have identical b-jet
reconstruction or assignment efficiencies.

## Reproduction

From `Fit/` after `source setup.sh`:

```bash
.venv/bin/python 2026-10-19-causal-completion/b/validate_b_truth_match_index_bounds.py \
  --output-dir 2026-10-19-causal-completion/b/full_production_scan_retry_20261019
.venv/bin/python 2026-10-19-causal-completion/b/validate_b_full_products.py \
  2026-10-19-causal-completion/b/full_production_scan_retry_20261019
.venv/bin/python 2026-10-19-causal-completion/b/summarize_b_full_truth_decision.py \
  2026-10-19-causal-completion/b/full_production_scan_retry_20261019
MPLCONFIGDIR=/tmp/matplotlib .venv/bin/python 2026-10-19-causal-completion/b/plot_b_truth_decision.py \
  --input-dir 2026-10-19-causal-completion/b/full_production_scan_retry_20261019 \
  --output-dir 2026-10-19-causal-completion/b/plots
```

Key outputs: `TTBAR_B_TRUTH_CHAIN_SCHEMA.csv`,
`TTBAR_B_TRUTH_STAGE_COUNTS.csv`, `TTBAR_B_TRUTH_STAGE_TRANSFERS.csv`,
`TTBAR_B_TRUTH_STAGE_DECISION_SUMMARY.csv`,
`TTBAR_B_FIRST_MATERIAL_TRANSFER.csv`, `TTBAR_B_MLB_ASSIGNMENT_HANDLE.csv`,
and `plots/B_TRUTH_CHAIN_DECISION.png` / `.pdf`.
