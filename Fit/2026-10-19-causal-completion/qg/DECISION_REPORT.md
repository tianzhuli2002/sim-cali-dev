# q/g → CvsLight × SV source analysis

## Scope and live state

This branch consumes the completed full-stat Zll q/g products from
`Fit/2026-10-17-topology-qg/results/zll_full/` and the full ttbar W-probe
truth-transfer products at
`/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/results/`.
At 2026-10-19 16:23 UTC, the full flavour-origin builder (PID 170848,
12 workers) had exited after processing 480/480 ttbar-W shards and 240/480
ttbar electron bLep shards. Its log ends with an invalid selected electron
bLep index (`-1/4`) in the Run3 Pythia jobIndex 5 file at entry 43140. The
configured results directory remains empty; no final tables were written.
The hard-role sidecar extraction was active at that snapshot and has since
exited after reaching about 5,700/7,990 upstream files with a leaked-semaphore
warning. Its partial output is unused and does not produce the missing
selected-probe Zll C×V joint axes. The completed Zll count-recovery products
remain available and do not include those axes. No q/g ntuple production was
active.

## Observation: joint source state is unavailable

The old weighted and new count ROOT parents were opened and their object
schemas inspected. Both contain one six-dimensional `THnSparse` with axes:

```text
pT, |eta|, PCBT rank, TruthFlavour, PartonTruthLabelID,
GN2 probability status
```

The exact histograms are:

- `/data/leet/FF/campaign_outputs/topology_qg_17_10/histograms/Zll_QG_Sherpa.root`
  (`/NOSYS/ZllQGTruthSummary/hist_nd_qg_probe_pt_vs_qg_probe_abs_eta_vs_qg_raw_pcbt_rank_vs_qg_raw_truth_flavour_vs_qg_raw_parton_label_vs_qg_gn2_probability_status_ZllQGTruthSummary`)
- `/data/leet/FF/campaign_outputs/flavour_origin_19_10/histograms/zll_counts/Zll_QG_Sherpa.root`
  (same six axes; the MadGraph and Powheg count files have the same schema).

There is no CvsLight-child or SV-state axis. `Fit/2026-10-19-flavour-origin/ZLL_SOURCE_MANIFEST.csv`
records only the weighted q/g ROOT and count q/g ROOT paths for Sherpa,
MadGraph and Powheg. The flavour-origin ntuple directory contains the new
ttbar electron bLep shards, but no Zll ntuple sources; the old q/g campaign's
retained ntuples are smoke/preflight ttbar samples only. Thus there is no
existing input from which to make a direct Zll origin × PCBT × CvsLight × SV
pass. The exact needed input is a selected-probe Zll ntuple (or an equivalent
ROOT parent containing those joint axes) for each generator. No production was
restarted and no candidate input path was guessed.

## Observation: q/g rates and efficiency-weighted fractions

`results/OMEGA_G_BY_PT_RANK.csv` was calculated by summing over |eta|. It
retains origin-resolved SumW, Sumw2 and effective counts. The nominal-like
comparison at 60–140 GeV is:

| sample | parent f_g | ω_g, WP90 (90–85) | ω_g, WP85 (85–77) |
|---|---:|---:|---:|
| ttbar W, Run-3 Pythia | 0.0744 | 0.1067 | 0.1021 |
| Zll Sherpa | 0.2454 | 0.2942 ± 0.0010 | 0.2912 ± 0.0016 |
| Zll MadGraph | 0.2403 | 0.2972 ± 0.0020 | 0.2839 ± 0.0032 |
| Zll Powheg | 0.1699 | 0.2097 ± 0.0015 | 0.2066 ± 0.0024 |

The quoted Zll errors are Sumw2 delta-method errors treating disjoint truth
origins as independent. The ttbar output intentionally omits an omega error:
W1/W2 probes can share an event and cross-origin event-cluster covariance is
not in these tables. Powheg is about 7.55 percentage points more quark-rich
than Sherpa in this bin; MadGraph is only about 0.51 points more quark-rich.
The efficiency-weighted gluon fraction is lower than Sherpa by about 8.45 and
8.46 points in Powheg at WP90 and WP85, respectively. This is a real topology /
generator-composition difference, but it does not determine the auxiliary C×V
shape at fixed origin.

## Observation: existing PCBT-only counterfactual and likelihood scope

The full-stat origin-resolved PCBT tables already compare composition-only and
response-only predictions. In 20–400 GeV, for Powheg/Sherpa the median actual
inclusive transfers are about 0.900 (WP90) and 0.917 (WP85), while the
composition-only medians are about 0.990 and 0.997. The existing decomposition
classifies these bins as response-dominated: composition is closer in 0/16
valid WP90 cells and 0/16 WP85 cells. MadGraph also closes near 0.90–0.93 in
these WPs while its composition-only prediction is near unity. This rejects
q/g rate composition as a sufficient explanation of the inclusive PCBT
response. It does not test q/g composition → CvsLight × SV migration.

The available `ZLL_SF_INFLUENCE_BY_CELL.csv` and
`ZLL_RESPONSE_COORDINATE_SCOREBOARD.csv` are source-level diagonal-Sumw2
projections for existing fit-visible children/mass response candidates; they
are explicitly not exact TREx influences. There is no q/g-derived C×V template
response vector to project through them. Projecting the PCBT-only q/g transfer
as if it were an auxiliary C×V nuisance would change the calibrated
per-flavour PCBT probability and violate ε-neutrality. Therefore no fit-facing
SFl movement is claimed here.

## Interpretation and decision

- **Q1:** nominal per-origin `P(C,V|q/g,pT,PCBT)` cannot be built from retained
  products. No C×V source joint table exists.
- **Q2:** measured q/g composition differs substantially between ttbar W and
  Zll, and Powheg is distinctly more quark-rich than Sherpa. This establishes
  a plausible topology lever, not its SF transfer size.
- **Q3:** q/g → C×V migration and the corresponding SFl projection are
  **inconclusive**, not supported or rejected. The PCBT-only counterfactual
  rejects composition rates alone as sufficient; it does not rule out an
  auxiliary-shape pathway.
- **Likelihood choice:** no q/g nuisance or q/g-specific child NFs are
  justified by this source evidence. Keep the standalone Zll baseline as the
  current fit model. A final cross-topology shared-SFl decision cannot be
  strengthened by this branch; retain the existing shared-SFl proposal only
  as provisional until a joint source response is available and projected.

## Cross-topology PCBT transfer estimate

The follow-up source-only calculation in
`scripts/derive_qg_topology_pcbt_response.py` constructs exclusive PCBT
probabilities by origin, eta-integrated with SumW, and checks that the six-bin
`p_g-p_q` vector sums to zero. At 60–140 GeV, the parent gluon fractions are
7.44% for ttbar-W Run-3 Pythia and 24.54% for Zll Sherpa; conditional on the
taggable q/g pair these are 7.51% and 24.72%, a 17.21-point difference.

For Sherpa, `p_g-p_q` is +0.00414 in 90–85 and +0.00143 in 85–77. Reweighting
only the q/g composition from the ttbar mixture to the Zll mixture changes the
exclusive probabilities by +0.000713 and +0.000246 respectively. This is a
raw MC probability counterfactual, not an SF shift.

For the generator-envelope transfer, use the measured origin-resolved
generator response ratio `r_j = T_g(j)/T_q(j)` and the existing
efficiency-weighted `omega_g` values. The estimated Zll/ttbar effective
light-SF transfer at 60–140 GeV is:

| generator response envelope | interval | `r_g/q` | effective Zll/ttbar transfer | shift / standalone fit error |
|---|---|---:|---:|---:|
| MadGraph/Sherpa | 90–85 | 1.0444 ± 0.0112 | 1.00830 ± 0.00209 | 1.54σ |
| Powheg/Sherpa | 90–85 | 1.0139 ± 0.0102 | 1.00261 ± 0.00191 | 0.51σ |
| MadGraph/Sherpa | 85–77 | 0.9932 ± 0.0173 | 0.99871 ± 0.00329 | 0.12σ |
| Powheg/Sherpa | 85–77 | 1.0096 ± 0.0168 | 1.00182 ± 0.00318 | 0.18σ |

The statistical errors shown are MC Sumw2 propagation with independent
generator samples and disjoint truth origins; uncertainty on `omega_g` is not
included. The generator spread is a stress envelope, not a proposed prior.
At 60–140 GeV, the central transfer is 0.83% (1.54 standalone-fit errors) for
the MadGraph/Sherpa response at WP90 and 0.26% (0.51 errors) for the
Powheg/Sherpa response; both WP85 shifts are below 0.2 errors. Across all four
fitted pT bins, the MadGraph/Sherpa WP90 stress reaches 1.53% (2.29
standalone-fit errors) at 40–60 GeV. The Powheg/Sherpa envelope remains below
0.95 errors for WP90 and 0.60 errors for WP85. These are source-level
effective-SFl transfers from a q/g-only mixture equation, not exact TREx
projections. They use generator response ratios, MC Sumw2 errors only, and omit
uncertainty on the efficiency-weighted fractions. The envelope is therefore
too large in one MadGraph WP90 cell to call the topology effect negligible,
but it does not establish a data-constrainable q/g transfer mode or explain
Powheg's large SFl residual. No final cross-topology SFl choice is selected:
defer a shared-SFl combined fit; separate topology-effective SFl is the
conservative fallback if a combined result is required before the joint
source response becomes available.

## Reproduction

From the repository root:

```bash
python3 Fit/2026-10-19-causal-completion/qg/scripts/analyze_qg_source_limits.py
python3 Fit/2026-10-19-causal-completion/qg/scripts/derive_qg_topology_pcbt_response.py
python3 -m py_compile Fit/2026-10-19-causal-completion/qg/scripts/analyze_qg_source_limits.py
python3 -m py_compile Fit/2026-10-19-causal-completion/qg/scripts/derive_qg_topology_pcbt_response.py
```

The script writes:

- `results/OMEGA_G_BY_PT_RANK.csv`
- `results/OMEGA_G_60_140.csv`
- `results/EXISTING_QG_PCBT_COUNTERFACTUAL.csv`

Inputs are read-only and paths are frozen explicitly in the script. The direct
ROOT schema inspection used PyROOT 6.37.01 on the exact files listed above.
