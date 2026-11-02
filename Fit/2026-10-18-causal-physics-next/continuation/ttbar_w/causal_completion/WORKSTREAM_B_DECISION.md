# Workstream B: hard-W matching effect and fit-facing decision

## Evidence used

- Direct hard-W selected-parent state fractions and their validation provenance: `Fit/2026-10-18-causal-physics-next/results/TTBAR_W_TRUTH_MATCH_STATES_MC23E.csv` and `TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json`.
- Fit-support legacy match-count source oracle: `continuation/ttbar_w/W_MATCH_M_ORACLE_SUMMARY.csv` and `W_MATCH_M_SFC_COORDINATES.csv`.
- Exact baseline/conditional-mSV closure coordinates: `continuation/ttbar_w/HERWIG_SFC_EXACT_FIT_COORDINATES.csv`.
- The fullsim event-linked inputs remain present at the exact provenance paths. A selected-parent hard-W stage, W-quality, and target-coordinate source scan is active in `continuation/ttbar_w/causal_completion/analyze_hard_w_m_stages.py` at reduced priority alongside the b-chain scan. It writes after completing the three source files.

## Direct source observation

The weighted direct selected-parent states are Pythia 66.80% 2W, 26.85% 1W, 4.49% 0W, 1.86% unknown; Herwig 57.02%, 30.46%, 10.46%, 2.06%; Sherpa 65.78%, 28.66%, 5.23%, 0.33%. Thus Herwig−Pythia is −9.79 pp in 2W, +3.62 pp in 1W, +5.98 pp in 0W, and +0.20 pp unknown. Unknown is not a physical non-2W state.

These are selected-parent mixtures, before any truth-kinematic standardisation. The reduced event ntuples do not store truth W-daughter pT, eta, W pT, or daughter ΔR. The prepared stage table will resolve truth matching and selected-pair assignment, and evaluate selected-pair 2W purity versus stored reconstructed W-candidate mjj and HyPER score. Reconstructed matched-jet pT/eta conditioning is labelled as such; it cannot answer the truth-phase-space test in B2.

The existing fixed-2W, true-1c+1light, selected charm-leg table provides a
useful residual check at the two failing SFc coordinates (c-leg pT 20–40 GeV,
rank-1 partner). Herwig−Pythia usable-SV fraction changes are +0.45 pp at
WP85 and +0.26 pp at WP90; both-valid conditional fractions change by +0.49
pp and +0.19 pp. The selected c-leg truth-label fractions change by −0.27 pp
and −0.42 pp, respectively. Within the sparse both-valid state, the WP85
0–2/2–6 GeV pair-mass fractions shift by −3.04/+3.04 pp with Neff 295/120;
the corresponding WP90 shift is only +0.03/−0.03 pp with Neff 262/101.
These are source comparisons, not PCBT/tagging-response or fit-influence
tests. They support the existing conclusion that V is small at these targets
and that a true C response has not yet been tested.

The active direct M target-cell scan retains c+light selected W candidates with a selected truth-c jet at pT `[20,40)` GeV, WP85 or WP90, and a rank-1 partner. It retains `lc` and `cl` ordered legs and marks whether the selected truth-c jet is the hard-W c daughter. The recorded W-pair SV state comes from `ljets_SV_Mass_average_HyPER_NOSYS` / `W_HyPER_sv_state_NOSYS`. `Postprocess/ttbar_projection.py::_ttbar_w` fills the fit histogram named `jet_bLep_SV_mass` from `average_SV_mass_Wjets_HyPER`, binned with selected W1/W2 pT, ranks and ordered fit-flavour pair. The misleading histogram key therefore contains the W-pair average-SV observable. Inspection of the saved exact conditional-mSV ROOT templates confirms precisely three populated regular bins (no usable SV, both valid, one valid SV), with empty flow bins. The active three-state M scan is on the exact fit-visible SV categories; it does not need a 79-bin expansion. The exact SFc coordinate is attached to the selected W-leg flavour/WP/pT encoded in the `clenh_2B` sample identity, which agrees in meaning with the target selection. Unknown hard-W state remains separate from known non-2W, and target-state disagreements are validated in the scan output.

The saved fit-axis validation at `W_FIT_VISIBLE_SV_AXIS_VALIDATION.csv` reads
the exact Herwig conditional-mSV output file under
`/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/` and checks the nominal
`lc` and `cl` histograms for WP85/WP100 at W1/W2 pT 20–40. Both are `TH1D`
with regular-bin edges `[-1000,0,10000,26000]`, finite nonzero SumW/Sumw2 in
the three fit bins, and empty underflow/overflow. In order the nominal SumW
is `(36.226, 0.996, 14.937)` for `lc` and `(522.293, 8.751, 762.420)` for
`cl`. This is the concrete mapping used to interpret the direct-M three-state
projection as likelihood-facing.

## Fit-facing M evidence and decision

The fit-support source oracle is based on the legacy `wDaughterMatchCount` axis, not the direct after-FSR hard-W truth classification. Its unknown `-1` category is retained. Standardising known match states (2 versus 0/1) changes total diagonal source chi-square by only 0.386%; in c-labelled SFc support the reduction is 0.016%. At WP85/20–40 the proxy source chi-square moves 397.766→397.790 (a 0.006% increase); at WP90/20–40 it moves 1281.749→1280.965 (a 0.061% reduction). The known-state 2W fraction shifts by only −0.163 pp and −0.180 pp, respectively. The much larger apparent correction obtained by reclassifying `-1` as non-2W is invalid.

The direct hard-W 2W deficit is a real physical source difference. The direct target-cell M × W-pair-SV table uses the three categories present in the exact fitted templates. The retained old match-count proxy cannot stand in for direct M. Exact source-bin residual reduction, M-predicted ΔSFc, fraction of SF bias removed, and M-versus-conditional-mSV vector alignment remain pending the direct target-cell projection.

The exact conditional-mSV fit remains a strong empirical reference: SFc RMS 1.743→0.565, with WP85/20–40 pull +4.29→−0.36 and WP90/20–40 +4.01→−0.49; the fitted SF values move by −0.0616 and −0.0584, respectively. Its template coordinate is the conditional response in the same average W-pair-SV observable. A direct comparison becomes possible once M is projected into the same exact template bins. A data handle is reportable only if the new purity tables show clean separation and sufficient support; it would be reconstructed W candidate mjj or max HyPER score, not truth 2W.

## Gate decision

- **Source evidence:** direct Herwig M difference established at selected-parent level.
- **Substage:** the prepared selected W-pair truth matching/assignment decomposition will keep unknown/ambiguous vectors distinct. Truth-daughter kinematic conditioning is unavailable in the reduced schema.
- **Calibration leverage:** inconclusive for direct hard-W M pending the active target-cell projection. The retained legacy proxy has negligible known-only source leverage at SFc support. The three direct M×W-pair-SV cells are the exact fitted average-W-pair-SV states.
- **Data handle:** assessed with two stored W-quality quantities in the stage output; promote only if observed purity separation is stable with useful effective counts.
- **Nuisance decision:** do not promote M or replace BNF2. Keep the conditional-mSV fit as diagnostic and the accepted BNF2/shared-lcl baseline until direct hard-W M is projected into the exact average-W-SV template bins.

## Reproduction

From `Fit/` after `source setup.sh`:

```bash
PYTHONPATH=src:$PYTHONPATH MPLCONFIGDIR=/tmp/matplotlib python 2026-10-18-causal-physics-next/continuation/ttbar_w/causal_completion/analyze_hard_w_m_stages.py
python 2026-10-18-causal-physics-next/continuation/ttbar_w/causal_completion/validate_w_fit_sv_axis.py
python 2026-10-18-causal-physics-next/continuation/ttbar_w/causal_completion/finalize_w_stage_provenance.py
python 2026-10-18-causal-physics-next/continuation/ttbar_w/causal_completion/summarize_existing_w_evidence.py
```
