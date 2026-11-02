# Simultaneous Calibration Physics and Design Audit

Date: 2026-10-19. Branch `refactor/p2-full-architecture`.
Scope: read-only audit of the local tree, the October campaign products and the
live jobs. No fit, production or maintained file was changed.

Evidence labels used throughout:

- **[E] established**: measured with validated provenance;
- **[I] interpretation**: the most economical reading of established results;
- **[H] hypothesis**: testable, not yet tested;
- **[P] proposal**: a parameterisation or step I recommend;
- **[O] open**: needs information not yet available.

---

## 0. What changed relative to the handoff (read this first)

1. **Live state differs from the handoff snapshot.**
   - The b truth-chain analyser that is running now
     (`continuation/ttbar_b/causal_completion/scripts/analyze_full_truth_chain.py`,
     PID 1087180, started 04:2x) is **still on Pythia** after 4h20m. Its open file
     descriptor is the Pythia ROOT file. At the recorded ~2.9 k entries/s it needs
     roughly 8 more hours for Herwig and Sherpa. The handoff's "Pythia and Herwig
     complete" referred to an earlier analyser. The only b truth-chain tables
     available are one-file-per-generator *representative* tables.
   - Two other analyses are active: `analyze_hard_w_m_stages.py` (hard-W M stages
     plus mjj/HyPER-score purity) and `build_flavour_origin_tables.py`
     (q/g × flavour tables for ttbar e-bLep, muon W and Zll).
   - Three `codex` sessions are alive, so another agent is working in this tree.
     Do not restart, kill or write into `2026-10-18-causal-physics-next/continuation/*/causal_completion/`
     or `2026-10-19-flavour-origin/`.
2. **A causal_completion phase already ran this morning** (`continuation/causal_completion/DECISION_LOG.md`).
   It rejected a common Zll V-logit nuisance as "non-monotonic". **That rejection is
   invalid: it is a construction bug** (§0.4).
3. **Zll q/g full-statistics tables exist** (`2026-10-17-topology-qg/results/zll_full/`).
   The handoff's statement that q/g inputs are absent is stale for Zll. ttbar q/g
   exists only at smoke level until the flavour-origin builder finishes.
4. **New finding (bug).** In `run_v_logit_common_mode_exact.py` the V-logit Up/Down
   histograms are written only into `Zll_Z_jets_Sherpa_run3.root`. Each TREx flavour
   sample, however, sums **seven** HistoFiles (Z+jets plus VBS, W+jets, ttbar, ZZ,
   WZ, single-top). TREx logs `ERROR Cannot find histogram …__Zll_CV_VLogitCommonUp`
   for the six background files (`logs/v_logit_common_mode/closure_madgraph_h.log`).
   The job continues because `HistoChecks: NOCRASH` is set for **every** job in the
   maintained `Fit/src/config_tools/trex_model.py:34`. Both endpoints therefore lose
   the non-Z+jets contribution.
   - The symptom matches exactly. In `Zll_SCORE_90_85_C_low_t0p90_60_140` the ±1
     totals are identical to each other (105,638) and equal 0.973 × nominal
     (108,540) in all three SV bins.
   - A parent-preserving logit migration cannot lower no-SV and usable-SV together,
     so the "both signs lower both totals" behaviour is impossible without such a
     defect.
   - The earlier **raw-endpoint** C+V runs have zero missing-histogram errors. Their
     wrong-sign V injection (+1 → −0.828 ± 0.024) is genuine: MG and Powheg lie on the
     same side of Sherpa, as handoff §28 predicts.
5. **New finding (physics, ttbar W).** In the failing Herwig cells (c-leg 20–40 GeV,
   WP85/90), the fit-visible W-pair SV state is **almost independent of the hard-W
   state M** (§E.3). Within-cell M therefore cannot be what the conditional-mSV mode
   is correcting. However, **M changes the reconstructed W-pair flavour composition**:
   non-2W pairs are about half as charm-rich as 2W pairs. Using the measured direct M
   fractions, this predicts the Herwig free-1c factor (fitted 1.07–1.09) and
   predicts ≈1.00 for Sherpa, where free-1c instead drifts. This reconciles
   free-1c, R1c and the hard-W truth result (§E.3) and gives a one-parameter physical
   replacement for free-1c (§G).
6. **New finding (ttbar b).** BNF3 is not Sherpa-specific. The existing Herwig BNF3
   bridge fit has SFb RMS 1.026 → 0.934 with SFc unchanged, so **BNF3 can be the
   common b-side model** for all generators (§E.1).
7. **New finding (q/g, Zll).** At fixed light origin, Powheg's and MadGraph's mistag
   rates are nearly identical; both are about 10–13% below Sherpa at WP90–85 and
   60–140 GeV. MG closes and Powheg fails, so **the Powheg SFl bias is not a
   light-rate or q/g-rate effect.** Powheg is, however, the only generator with a
   different q/g composition (gluon 17% vs 25% at 60–140 GeV). It is also the only
   generator that the CvsLight-child oracle helps. This gives a sharp new hypothesis,
   **q/g composition → CvsLight-child migration**, which would explain why C is
   non-portable (§E.5, §F).

---

## A. Physics objective

### A.1 What is measured

For flavour $f\in\{b,c,l\}$, probe kinematics $x$ (pT bin, optionally $|\eta|$) and
exclusive PCBT interval $j$:

$$
SF_f(x,j)=\frac{P_{\rm data}(j\mid f,x)}{P_{\rm MC}(j\mid f,x)},\qquad \sum_j P_{\rm MC}(j\mid f,x)\,SF_f(x,j)=1 \ \text{(unitarity)}.
$$

A *simultaneous* calibration asserts **universality**: $SF_f$ depends only on
$(f,x)$, not on the topology $T$. Every jet population is a mixture of latent
sub-classes $k$ (q/g origin, hadron species, $|\eta|$ within the bin, local
environment). The topology-level ratio is therefore

$$
SF_f^T(x,j)=\sum_k w_k^T(x,j)\,SF_{f,k}(x,j),\qquad
w_k^T=\frac{f_k^T\,\epsilon_{f,k}^{T,\rm MC}(j)}{\sum_{k'}f_{k'}^T\epsilon_{f,k'}^{T,\rm MC}(j)} .
$$

Universality holds if (i) $SF_{f,k}$ is the same for all $k$, or (ii) the
efficiency-weighted sub-class weights $w_k^T$ agree between topologies. The weights
depend on the PCBT bin $j$ as well as on the fractions.

### A.2 Why generator stress tests bias SFs

In a closure test the target is $SF^{\rm gen}=\epsilon^{\rm alt}/\epsilon^{\rm nom}$
for the topology's own population. A difference in tag efficiency between
generators is therefore **the signal, not a bias**. A bias appears only when
something *other than* the per-flavour PCBT probabilities differs between the
pseudo-data and the templates, and the likelihood can trade it for an SF. That can
be:

- flavour composition within a cell;
- parent yields versus pT;
- assignment purity;
- auxiliary-observable shapes the fit uses to separate flavours (CvsLight child,
  SV state/mass).

This gives a sharp design criterion:

> **[P] ε-neutrality criterion.** A legitimate nuisance must change templates while
> holding $P(j\mid f,x)$ fixed for every flavour. A mode that changes the
> per-flavour PCBT fractions is degenerate with SF by construction. A mode that
> changes composition or auxiliary shapes is legitimate, but it needs either an
> observable that constrains it or a physical prior.

### A.3 Complementarity

- ttbar bLep (e+jets): b-pure, provides $SF_b$.
- ttbar W probes (μ+jets): quark-initiated c and light jets, providing $SF_c$ and a
  weak $SF_l$.
- Zll: high-statistics light jets with a gluon fraction of 24–47%, providing $SF_l$.

The c/light separation in W probes relies on tight-PCBT bins and on the SV/CvsLight
auxiliary axes. A wrong shared $SF_l$ therefore leaks into $SF_c$ through the c–l
anticorrelation inside W cells. **This is the main way a q/g mismatch can harm the
combined fit.**

---

## B. Current likelihood (accepted standalone baselines)

| block | parameters | physics purpose | status |
|---|---|---|---|
| $SF_b(p_T,j)$ | 4 pT × 5 WPs, bLep-driven | b response | POI |
| $SF_c(p_T,j)$ | 4 × 5, W-probe driven | c response | POI |
| $SF_l(p_T,j)$ | 4 × 5 (+ HIER3 65–0 union in Zll) | light response | POI |
| unitarity/AntiSF | Expression NFs (`normfactor_renderer.py`) | loosest bin closes $\sum_j=1$ | structural |
| BNF: `Norm_bLep_b_*` | Sherpa [20,60,140,400] (BNF3); Herwig [20,140,400] (BNF2) | bLep b parent yield vs pT | empirical; **[P] make BNF3 common** |
| `Norm_bLep_c/l_*` | per native pT | bLep non-b parent yields | keep |
| WMax/AX odds transfer (`blep_model.odds_correction_expression`) | AX0 = none | A90/X90 transfer | AX1 rejected |
| W composition | fixed/shared `lcl` | reconstructed ll/lc/cl mixture | keep until M-comp tested |
| D1c migration (`d1c_migration.py`) | odds μ, total-preserving | CvsLight low/high children in W | available, unused in baseline |
| `Norm_Zll_{b,c,l}_{pT}` | 12 | Zll parent rates | keep |
| Zll regions | normal-WP intervals × CvsLight {low,high} × SV {none,0–3,3–6 GeV}; HIER3 65–0 | flavour separation | keep |
| MC stat | gammas, threshold 0.02 | | keep |

pT scheme: **all accepted ttbar and Zll fits use 20–40/40–60/60–140/140–400 GeV**.
This was verified in the Zll causal configs, whose POIs are `SFl_pcbt90_60_140` and
similar. The Zll-native 20–50/… scheme exists in Postprocess but not in the
accepted closures, which resolves the stale-binning risk in handoff §6.

Accepted settings locations (both campaign-local, not in `Fit/settings/`):

- `Fit/2026-10-16-corrected-sherpa-closure/settings/matched_ttbar_ladder/ttbar_{sherpa_pythia_bnf3,herwig_pythia_bnf2}_lcl.ini`;
- Zll: `zll_sherpa_{madgraph,powheg}_cvslall_hier3_sf65_*.ini`;
- manifest: `Fit/2026-10-16-corrected-sherpa-closure/results/FIT_MANIFEST.csv`.

Herwig provenance caveat (from DECISION_LOG): its settings point at the 1_10
postprocessing tree.

---

## C. Repository architecture and where new physics belongs

```
FastFrames ntuples (MCMC reco tree)
  └─ Root/*CalibrationFrame.cc + Root/Variables.cc + Calibrator/*.h      [truth states, HyPER roles, SV state, probe defs]
       FastFramesConfig/{TtbarSingleLeptonCalibration,ZllCalibration}.yml [regions, THnSparse axes]
  └─ Postprocess/runPostprocessing.py JOB TOPOLOGY                      [projection to fit histograms]
       ttbar_projection.py (_ttbar_w fills W-pair SV axis under the misleading key "jet_bLep_SV_mass")
       zll_projection.py, zll_hier3_projection.py, b_enh_projection.py, compact_projection.py
  └─ Fit/src/config_tools/                                             [TREx config generation]
       fit_settings.py      typed settings (ParameterSetting, BlepNorm, WProbeNorm, D1cMigration, ZllNorm, ScoreSplit, ZllHier3)
       fit_model.py         nominal/alt source routing (SherpaSL+PPy8DL hybrid, Herwig, …)
       region_splits.py     ALL category definitions: W pair flavours (ll…bb), score states, mLB bins, Zll HIER3/raw-GN2 splits
       blep_model.py        BNF specs; odds-transfer weights (exact, parent-preserving)
       wprobe_model.py      W composition modes; total_preserving_weights (R1c)
       d1c_migration.py     exact odds migration between two sample sets (Expression NFs)
       parameter_policy.py  builds NF blocks (bLep, W, Zll)
       normfactor_renderer.py  SF/AntiSF expressions
       trex_model.py        Job block (sets HistoChecks: NOCRASH)
       generate_config.py   orchestration only
  └─ TRExFitter (h → w → f)
  └─ campaign tools: closure extraction, scoreboards, oracles
```

Answers to the §5 audit questions:

- **Physical truth states** are defined only in C++:
  - `TtbarSingleLeptonCalibrationFrame.cc`: `wDaughterMatchCount` (~l.1330),
    `W_HyPER_sv_state` (~l.965), `jet_bLep_top_origin` (~l.1274), six-role mask,
    after-FSR W-daughter PDGs;
  - `ZllCalibrationFrame.cc`: Zll probe `PartonTruthLabelID` (l.2144ff).
- **Reconstructed fit categories** are defined in `region_splits.py`, with matching
  FastFrames regions in the YAML. This is the main C++/YAML/Python duplication:
  region names are generated in Python and must match YAML region strings. It is
  enforced at run time rather than defined once.
- **Migrations** live in `d1c_migration.py` (CvsLight low/high in W),
  `wprobe_model.build_total_preserving_corrections` (R1c) and
  `blep_model.odds_*` (WMax transfer). All three use the same exact identity,
  $w_A=\mu/d,\ w_B=1/d,\ d=1-f+\mu f$, i.e. $\mathrm{logit}f\to\mathrm{logit}f+\ln\mu$.
  **This is the correct vehicle for every new binary mode (M, A, V).** It is
  monotonic, bounded and parent-preserving, and it bypasses HistoSys interpolation
  entirely. Both Zll V failures came from HistoSys endpoints.
- **Parent normalisations** are built in `parameter_policy.build_{blep,w_probe,zll_ptbin}_norm_factors`.
- **pT and PCBT bins** come from settings `pt_bins`, working points and
  `blep.rates.*_pt_bins`. Zll HIER3 is in `region_splits.zll_hier3_*`.
- **Hidden truth/fit coupling.** The fit's ordered `lc/cl` are reconstructed
  W1/W2 fit-flavour labels, not hard-W identities. Also, the "unknown" match state
  (−1) was historically easy to misread as non-2W.
- **Campaign logic that belongs in production:** only the exact odds-mode builder
  pattern, i.e. a future `wprobe_matching` mode modelled on `d1c_migration.py`.
  Oracle, scoreboard and truth-chain scripts should stay campaign-local.
- **Stale free-1c/BNF variants.** `Fit/settings/fullstat_run3/` contains more than
  20 `*one_charm*`, `*exact1c*` and `*d1c*migration*` settings, and the accepted
  baselines are absent from `Fit/settings/`. **[P]** Move superseded one-charm
  variants to `Fit/settings/legacy/`. Promote the four accepted baselines to a
  maintained location such as `Fit/settings/closure_baselines/`, as a separate
  mechanical change.
- **q/g truth** exists:
  - `jet_PartonTruthLabelID`, the highest-energy ghost-associated parton with tops
    skipped, is present in both topologies' MCMC trees and in the Zll frame;
  - **no reconstructed q/g observable exists** (no track multiplicity, width or
    constituent branches in the audited upstream trees);
  - **no hadron-species branches exist** (`HadronConeExclTruthLabelPdgId` absent).
- **Fit-facing histograms carry no q/g axis.** A relative q/g response parameter
  therefore needs light templates split by origin. That means one new THnSparse
  axis plus a Postprocess projection. The NF machinery itself handles a
  `SF_q`/`r_{g/q}` expression without change; see `normfactor_renderer` for
  `Expression` support.
- **Strictness gap.** `HistoChecks: NOCRASH` in `trex_model.py:34` contradicts
  AGENTS.md ("fail on missing histograms"). **[P]** Remove it, or fail the `h` step
  whenever its log contains `Cannot find histogram`. Present it as a separate
  correctness change.

Git:

- `HEAD = github/refactor/p2-full-architecture = fcfc009`, with no local commits ahead.
- About 109 modified or untracked paths, including **all October campaign directories
  (untracked)**. Their only backup is the weekly `/home` backup.
- Fit outputs on `/data` are not backed up.
- The remote named `origin` is GitLab, where authentication failed. GitHub is `github`.

---

## D. Historical experiment table

| test | motivation | result | interpretation | status |
|---|---|---|---|---|
| pure Sherpa-SL "nonallhad" | alt ttbar | SL vs SL+DL mismatch | confounded | **superseded** |
| corrected Sherpa SL+Pythia DL, BNF3/lcl/AX0 | b/c closure | SFb 1.12, SFc 1.09, comb 1.10 | acceptable | **keep (baseline)** |
| Sherpa BNF2 bridge | is BNF3 needed? | SFb 1.80 | Sherpa needs low-pT b-yield freedom | diagnostic |
| Herwig BNF2/lcl/AX0 | baseline | SFb 1.03, SFc 1.74, comb 1.43 | SFc failure | **keep (baseline)** |
| Herwig BNF3 bridge | portability of BNF3 | SFb **0.93**, SFc 1.75; median err ratio 1.00, max 1.52 (SFb65 20–40) | BNF3 harmless for Herwig | **[P] adopt as common** |
| free-1c (4 pT NFs) | W composition | Herwig comb 0.97 (NF1c 1.07–1.09, \|ρ\|≤0.85); Sherpa 1.10→1.23 (NF1c 0.87–0.97) | Herwig: M-driven composition (§E.3); Sherpa: degenerate drift | rejected as free model; **mechanism now explained** |
| R1c (inclusive, total-preserving) | same, fewer params | Herwig 1.011 (1.075±0.010); Sherpa 1.42 (0.878±0.009) | same | rejected |
| AX1 | A90/X90 transfer | overcorrects | | rejected |
| B1/B2 smooth BNF | replace BNF steps | fail closure/stability | | rejected |
| W conditional-mSV (3-state W-pair SV) | SV response | Herwig SFc 1.74→0.565, err ratio ≤1.023, ρ≈−0.40; Sherpa mild gain; Asimov α recovers | strong; acts on ll/lc/cl SV shapes | **diagnostic reference** |
| legacy match-count M oracle | M leverage | 0.016% SFc-support χ² | proxy's known 2W shift only −0.16 pp | superseded by direct M |
| direct hard-W M (MC23E) | M source | 2W: P 66.8, H 57.0, S 65.8% | real source difference | [E] |
| hard-W 1c within 2W | charm composition | 48.2/48.4/50.5%; selected c ≈99.5% pure | not a charm-fraction effect | [E] |
| direct M in failing cells, within-cell oracle | M via SV shape | ΔP2W −11.5…−13.4 pp; standardising M *raises* 3-bin SV χ² in 3/4 cells | SV state ⟂ M (§E.3) | [E] |
| Zll Z0 parent fractions | HF composition | −2.6% Powheg leverage | not the cause | rejected |
| Zll Z1 CvsLight child | C migration | Powheg +80%, MG −34% | powerful, non-portable | diagnostic |
| Zll Z2 conditional mSV | S shape | MG 67%, Powheg 26% | partial | diagnostic |
| Zll Z1+Z2, C+V fixed oracles | joint | MG 0.916→0.082, Powheg 2.878→0.045 | joint C×V carries it | [E] (oracle only) |
| Zll pT(Z)/Njets standardisation | environment | Powheg leverage −12%, WP90 bias unchanged | not the cause | rejected |
| Zll raw-endpoint C+V nuisance | profile C,V | closure MG 0.45, Powheg 0.81; V inj +1→−0.83 | same-side endpoints → sign-ambiguous V | rejected (geometry, genuine) |
| Zll C-only nuisance | | MG 0.916→0.925, Powheg 2.878→2.956 | no gain | rejected |
| Zll common C×V source mode | low-rank | Powheg 2.52→1.37, MG 1.56→1.87 (source screen) | non-portable | rejected |
| Zll common V-logit | bounded V | source screen modest (Powheg 2.52→2.26); exact scan "non-monotonic" | **bug: endpoints only in 1/7 HistoFiles** | **invalid test; redo** |
| `TWOSIDED` symmetrisation | | altered anchors | | superseded |

Pull RMS values are computed from `TTBAR_MODEL_COMPARISON.csv` with fit-only errors,
20 coordinates per flavour, as in the scoreboards.

---

## E. Current causal model

### E.1 ttbar b: R and A

**Source.**

- **[E]** BNF3 vs BNF2 differ only in whether bLep-b 20–60 floats separately from
  60–140.
- **[E] (representative, one file per generator)** At fixed truth b pT and
  $|\eta|<1.5$, Sherpa/Pythia $P(\text{reco}\mid\text{truth})$ is 0.77, 0.87, 0.95
  and 0.99 for 20–40, 40–60, 60–140 and 140–400 GeV. It deviates by 6–10σ in the
  first three bins.
- **[E]** Herwig has no >2σ stage difference except final-selected at 60–140
  (0.90, 2.1σ).
- **[E]** Representative m_lb purity, P(correct | m_lb bin) for
  0–60/60–100/100–150/>150 GeV:

  | generator | 0–60 | 60–100 | 100–150 | >150 | overall wrong-assignment |
  |---|---|---|---|---|---|
  | Pythia | 0.58 | 0.66 | 0.71 | 0.21 | 35.3% |
  | Herwig | 0.56 | 0.64 | 0.70 | 0.19 | 36.8% |
  | Sherpa | 0.50 | 0.63 | 0.68 | 0.16 | 39.9% |

**[I] Interpretation.** A 23% detector reconstruction difference at fixed truth
kinematics is not credible for an identical Geant4/reconstruction chain. "R" for
Sherpa is a **truth-to-jet response difference**: b-fragmentation, FSR off the b,
semileptonic-decay neutrinos and the generator's after-FSR record convention all
move b-jets across the 20 GeV threshold. That is exactly a pT-dependent bLep-b
yield shape, and exactly what splitting BNF at 60 GeV absorbs. Herwig's yield ratio
is flat, so BNF2 suffices there and BNF3 costs nothing. Sherpa also has about 4.6 pp
more wrong assignments (A-like), and the m_lb split is a strong purity lever
(≈3.4× purity contrast between 100–150 and >150).

**Fit leverage.** Known empirically: BNF3 vs BNF2 for Sherpa changes SFb RMS
1.80 → 1.12.

**Data handle.** BNF3 is itself data-constrained, because a parent yield versus pT
is measured by the total untagged-plus-tagged counts. The m_lb split (already in
`ELECTRON_MLB_STATES`) constrains A.

**Portability.** Shown by the Herwig bridge.

**Confidence.** High for "use BNF3 everywhere"; medium for the R/A labelling.

**Next test.** Consume the full truth-chain tables when they finish. They decide
only whether a *b-response/fragmentation* systematic (for example the existing
`JET_BJES_Response`) is the right uncertainty partner of BNF3. They do not change
the likelihood.

### E.2 ttbar W: what fails

Herwig SFc pulls at 20–40 GeV are +4.29σ (WP85) and +4.01σ (WP90). The
conditional-mSV mode moves them to −0.36/−0.49 (ΔSF −0.062/−0.058).

### E.3 ttbar W: M, and why free-1c worked

**[E] SV state is nearly independent of M in the failing cells.** For the
selected-truth-c leg at 20–40 GeV with a rank-1 partner, the table below gives
$P(\text{SV state}\mid M)$ as [no SV, both, one], in Pythia, computed here from
`W_DIRECT_M_FITVISIBLE_SV_TARGETS.csv`:

| cell | 2W | 1W | 0W |
|---|---|---|---|
| WP85 lc | [0.423, 0.015, 0.562] | [0.454, 0.018, 0.527] | [0.440, 0.018, 0.541] |
| WP90 lc | [0.549, 0.011, 0.440] | [0.601, 0.010, 0.389] | [0.615, 0.013, 0.372] |

Decomposing the Herwig−Pythia SV-state shift:

- M composition contributes ≤0.8 pp;
- the within-M-state (V|M) part contributes up to 2.9 pp;
- Sherpa's larger shifts (up to 3.3 pp) are entirely V|M.

**[I]** Conditional-mSV is **not** a proxy for within-cell M.

**[E] M changes the reconstructed pair-flavour composition.** In
`TTBAR_WPAIR_MATCHING_TRANSFER.csv` (legacy match proxy, ll/lc/cl only),
$P(lc{+}cl\mid 2W)$ is 0.476 (Pythia) and 0.472 (Herwig). For non-2W states it is
0.24–0.26 (unknown and 1W) and 0.07–0.09 (0W).

**[I] Prediction from the direct M fractions.** Take
$P(lc{+}cl)=P_{2W}a+(1-P_{2W})b$ with $a=0.476$, $b\approx0.25$:

- Pythia: 0.401. Herwig: 0.379.
- Fraction ratio 1.06, i.e. **odds ratio ≈1.10**.
- Fitted Herwig `Ratio_W_1c` (an odds/rate response): 1.094, 1.087, 1.067 and
  1.089 in the four pT bins; R1c gives 1.075 ± 0.010.
- Sherpa: predicted fraction ratio 1.006 (odds ≈1.01). Fitted free-1c is 0.87–0.97
  with |ρ(SFc)| up to 0.85.

So:

- **Herwig's free-1c gain is the composition image of the 10 pp 2W deficit.** It
  is not a hard-W charm-fraction effect, which is consistent with the 48% truth
  result.
- **Sherpa's free-1c is an unconstrained degenerate drift.** That is why it hurts.

**[H] Conditional-mSV as a composition proxy.** c-jets carry more SVs than light
jets. A composition deficit in the Herwig templates therefore shows up as a deficit
in SV-rich bins, and an SV-shape nuisance on ll/lc/cl templates (which is what the
mode acts on) can absorb it. If so, $d_{\rm mSV}$ and $d_{M\text{-comp}}$ should be
strongly aligned in SFc space.

**Data handle.** `W_HyPER_mjj` and `probe_W_max_HyPER_score` are in the reduced
trees, and their 2W purity is being measured now by the active stage scan.

**Caveats [O].**

- $b$ comes from the legacy proxy, whose non-2W category mixes "unknown" states.
- b-containing pairs (lb, bl, bb, …) are absent from that table.
- No per-pT test has been done yet.
- Truth-kinematic standardisation of M is impossible: the reduced trees lack
  W-daughter pT/η/ΔR, so the remaining question is phase space versus conditional
  response.

### E.4 ttbar W: C, V and S

- **[E]** True c identity of the selected c-leg is ≈99.5% in all generators.
- **[E]** At fixed 2W, the Herwig−Pythia usable-SV shift is +0.45/+0.26 pp at
  WP85/90.
- **[E]** The fit's W-SV axis has three bins: no SV, both valid, one valid. Edges
  are `[-1000,0,10000,26000]`, and the continuous both-valid mass is integrated into
  one bin. **There is no S degree of freedom in the W fit.**
- **[I]** Any W "mSV" effect in the fit is a V (SV-existence) or composition
  effect.
- **[O]** Light-jet V in W ll pairs has not been tabulated. A light-jet fake-SV
  rate driven by K⁰_S/Λ yield is a natural generator-dependent mechanism shared
  with Zll light jets [H].
- **Next tests:** ll-pair SV-state ratio at fixed pT, and the mSV mode restricted to
  ll vs lc/cl samples.

### E.5 Zll: C, V and q/g

**[E] Established.**

- Z1+Z2 and the C+V fixed oracle remove nearly all SFl leverage for both
  generators.
- C alone helps Powheg (+80% leverage) and hurts MG (−34%).
- Isolated V is portable: covariance cosine 0.87, one-mode share 93.5%, both
  amplitudes positive.
- The joint C×V first mode harms MG.

**[E] New q/g facts** (`zll_full`, light jets, η-integrated):

| quantity | Sherpa | MG | Powheg |
|---|---|---|---|
| gluon fraction, 20–40 / 40–60 / 60–140 / 140–400 GeV | 47 / 34 / 25 / 24% | 47 / 33 / 24 / 26% | 45 / 28 / **17 / 13%** |
| ε_g/ε_q, WP90–85, 60–140 GeV | 1.27 | 1.33 | 1.29 |

- ε_g/ε_q at WP65–0, 140–400 GeV is 0.31–0.44, and it **changes sign across WPs**.
- Per-origin mistag at WP90–85, 60–140 GeV, relative to Sherpa: Powheg q 0.898,
  g 0.911; MG q 0.872, g 0.911.
- The existing decomposition classifies every valid Zll generator contrast as
  `RESPONSE_DOMINATED`.

**[I] Interpretation.** MG and Powheg differ from Sherpa by the *same* amount in
per-origin light rates, yet only Powheg fails. Light rate and q/g composition of
the rate are therefore excluded as the Powheg cause, consistent with Z0. Powheg is
the **only** generator with a different q/g mixture and the **only** one C helps.

**[H] QG→C.** Light quark and gluon jets have different CvsLight-child (and
possibly SV-state) distributions. Powheg's 8–11 pp gluon deficit above 60 GeV
then induces the child migration that Z1 corrects. MG matches Sherpa's q/g
mixture, so the same oracle has nothing real to correct there. This explains the
non-portability.

**Required input.** The Zll q/g parents lack CvsLight-child and SV axes, so this
cannot be tested from existing tables [O].

**V geometry.**

- Raw-endpoint failure: genuine geometry (same-side endpoints).
- V-logit failure: bug (§0.4).
- **[P]** Rebuild V as an odds mode. Split each flavour sample into no-SV and
  usable-SV samples and apply $d$-type Expression NFs, with endpoints present in all
  HistoFiles, or no HistoSys at all.

### E.6 Causal summary table

| mode | evidence | topology | likely SF | data handle | fit leverage known? | portability | confidence | next discriminating test |
|---|---|---|---|---|---|---|---|---|
| R (b response/threshold) | Sherpa low-pT deficit (repr.) | ttbar e | SFb via BNF | BNF3 yields vs pT | yes (BNF3) | BNF3 harmless for Herwig | med–high | full truth chain (running) |
| A (bLep assignment) | Sherpa +4.6 pp wrong (repr.) | ttbar e | SFb | m_lb split | partly (BNF absorbs) | m_lb purity similar across gens | medium | full-chain m_lb purity |
| M (W 2W state) | −9.8 pp Herwig | ttbar μ | SFc via composition | mjj, HyPER score | free-1c ≈ its image | Sherpa ≈0 predicted | **med–high (new)** | C1–C2 below |
| C (true c tag response) | ≈0 at fixed 2W (identity) | ttbar μ | SFc | none | no | – | low need | only if residual after M |
| V (SV existence) | Zll portable; W small for c | both | SFl, SFc | SV-state bins | Zll yes (oracle) | Zll yes | medium | correct V-odds exact test; ll-pair W table |
| S (SV mass shape) | Zll Z2 partial; W none | Zll | SFl | SV mass bins | partial | weak | low | none until V/q/g done |
| q/g composition | Powheg −8 pp gluon; ttbar vs Zll Δf_g≈0.2 | Zll; combined | SFl (closure: via C/V shapes) | none reconstructed | **no** | MG≈Sherpa | med (new) | QG×C×V table (M1) |
| q/g response r_g/q | ε_g/ε_q 0.3–1.3, generator spread ≈±5% | combined | shared SFl | Zll vs ttbar mixture; n_trk if produced | no | – | low–med | C5 magnitude |

---

## F. q/g design study

### F.1 The mixture equations

For two light origins in topology $T$ and PCBT bin $j$:

$$
\epsilon_l^{T}=f_q^T\epsilon_q+f_g^T\epsilon_g,\qquad
SF_l^{T}=SF_q\,\big[1+(r-1)\,\omega_g^T\big],\quad
\omega_g^T=\frac{f_g^T\epsilon_g}{f_q^T\epsilon_q+f_g^T\epsilon_g},\ r=\frac{SF_g}{SF_q}.
$$

$$
SF_l^{\rm Zll}-SF_l^{t\bar t}=SF_q\,(r-1)\,(\omega_g^{\rm Zll}-\omega_g^{t\bar t}).
$$

Measured inputs:

- $\Delta f_g\approx0.17$–$0.24$ (ttbar W light, PP8 smoke: 25/10/8/10%; Zll
  Sherpa: 47/34/25/24%);
- $\epsilon_g/\epsilon_q\approx1.3$ at loose WPs, so $\Delta\omega_g\approx0.2$
  there.

If $|r-1|$ is about the MC generator spread (≈5%), the transfer is ≈1%, which is
larger than Zll's statistical SFl error at 60–140 GeV (≈0.5%). The sign and size of
$\Delta\omega_g$ also change with WP because $\epsilon_g/\epsilon_q$ crosses 1.

### F.2 Options

1. **Universal SFl + fixed MC transfer $K_{qg}$.**
   - If $SF_q=SF_g$ and MC fractions are right, $SF_l^T=\epsilon^{\rm data}/\epsilon^{\rm MC,T}$
     is already universal: each topology's MC carries its own mixture, so $K$ is
     unnecessary.
   - If MC mispredicts the fractions, or $SF_q\neq SF_g$, a fixed $K$ is wrong.
   - **Verdict: not a fit ingredient.** It is useful only to define the *reporting
     reference population* of a released $SF_l$.
2. **Universal SFl + q/g composition nuisance $\delta f_g^T$.**
   - The effect is $\partial\ln\epsilon/\partial f_g=(\epsilon_g-\epsilon_q)/\epsilon_l\approx+0.27$
     at WP90–85, 60–140.
   - Within one topology with free per-bin SFs it is **fully degenerate**: each
     bin's SF absorbs it.
   - It matters only when SFs are shared across topologies, and then only as a
     **prior-constrained** nuisance (width from generator spread of $f_g$, ≈±0.05–0.08).
   - It may also matter in closure if QG→C holds, because then $\delta f_g$ moves
     CvsLight-child and SV templates (ε-neutral, observable).
   - **Verdict: recommended form**, in two roles. In Zll standalone it is a
     composition nuisance with MC-derived C/V response, if M1 confirms QG→C. In the
     combined fit it is a constrained transfer nuisance.
3. **$SF_l^{\rm ref}+r_{g/q}$.**
   - Algebraically sound (the handoff's §33 inversion is correct).
   - Identifiability needs two populations with different $\omega_g$ at the same
     (pT, j). ttbar-W vs Zll gives $\Delta\omega_g\approx0.2$, so
     $\sigma(r)\approx\sigma(SF_l^{tt}-SF_l^{Z})/0.2$. With ttbar light precision of
     a few % per bin, per-bin $r$ is unconstrained. A single $r$, or one per WP
     group, pooled across bins may be weakly constrained.
   - A within-Zll q/g-enriched split (track multiplicity) would give
     $\Delta\omega_g\approx0.4$–$0.5$ at high statistics. It needs new upstream
     branches (not present).
   - **Verdict:** right parameterisation *if* C5 shows the effect matters. Start
     with one global $r$ with a Gaussian prior from generator spread, and let data
     pull it only if a handle exists.
4. **Independent $SF_q,SF_g$.** Equivalent to option 3 with per-bin $r$. Not
   identifiable without a q/g-enriched observable. **Reject for now.**
5. **Topology-specific effective SFl.**
   - Honest fallback: report Zll SFl as the light calibration and use ttbar light
     only as a nuisance-level consistency check.
   - In the combined fit, keep separate $SF_l^{tt}$ for W cells so that $SF_c$ is
     not contaminated. Cost: weaker $SF_c$.
   - **Verdict: default until C5/M1 say otherwise.**

### F.3 Truth-definition risk

`PartonTruthLabelID` is the highest-energy ghost-associated parton. Its meaning
depends on each generator's record:

- Sherpa's record differs structurally;
- cluster vs string hadronisation changes the parton content.

**[P]** Use generator differences in $f_g$ only together with a definition
variation, for example a ΔR-matched hard-process parton. Never use the label as an
observable. The ttbar hard-W daughter identity is a cleaner "quark" definition for
W jets than `PartonTruthLabelID`.

### F.4 Oracle sequence (QG0/QG1/QG2), status

- **QG0 (composition only), QG1 (response only), QG2:** done for Zll *rates*
  (`COMPOSITION_RESPONSE_DECOMPOSITION.csv`). Result: response dominates and
  composition-only transfer is ≈1.
- **Not done:** QG0 on the **CvsLight/SV shapes** (M1), and QG0 projected into the
  SFl likelihood. These are the ones that matter for bias.

---

## G. Fit architecture proposal (smallest plausible final model)

**[P]**, conditional on the gates in §I:

1. **POIs.**
   - $SF_b, SF_c$: common, 4 pT × 5 WPs.
   - $SF_l$: Zll-driven. W cells carry $SF_l^{tt}=SF_l\cdot(1+(r-1)\Delta\omega_g)$
     with one constrained $r$, or are kept separate (option 5) until C5 is settled.
2. **bLep.** BNF3 for **all** generators; c/l bLep norms unchanged; m_lb split
   retained; AX0. No new R/A parameter.
3. **W.** Replace fixed `lcl` with a **one-parameter M-composition mode** $\alpha_M$:

   $$
   N_k(\alpha)=N\big[P_{2W}(\alpha)\,a_k+(1-P_{2W}(\alpha))\,b_k\big],\quad
   \mathrm{logit}P_{2W}(\alpha)=\mathrm{logit}P_{2W}^{\rm MC}+\alpha .
   $$

   - $a_k=P(k\mid 2W,\text{cell})$ and $b_k=P(k\mid\text{non-}2W,\text{cell})$ are
     taken from nominal MC for every reconstructed pair flavour
     $k\in\{ll,lc,cl,lb,bl,cc,\dots\}$ and every (W1, W2) pT cell. The "unknown"
     state is held fixed.
   - Parent-preserving by construction ($\sum_k a_k=\sum_k b_k=1$), monotonic, and
     ε-neutral (the PCBT response at fixed flavour is untouched).
   - Implemented as Expression NFs on the existing pair-flavour samples, so **no new
     templates** are needed.
   - **A-priori prediction:** $\alpha_{\rm Herwig}\approx+0.42$ (templates→Pythia),
     $\alpha_{\rm Sherpa}\approx+0.05$.
   - Data handle: a binary W-quality split (mjj window or max HyPER score) of the
     muon region, if purity separation passes.
4. **Zll.** Keep CvsLight children + SV states + HIER3 65–0. Add at most:
   - a correctly built **V odds mode**, common to all flavours or per flavour, with
     one amplitude; and
   - if M1 confirms QG→C, a **q/g composition mode** whose CvsLight/SV response is
     MC-derived from per-origin templates.

   Two parameters, both ε-neutral.
5. **Do not add** free-1c, BNF4, eta axes, extra mSV bins, or extra CvsLight child
   NFs.

---

## H. Variables, regions and binning

| proposal | degeneracy it breaks | prerequisite |
|---|---|---|
| W-quality binary split (mjj or max HyPER score) | α_M ↔ SFc (α predicts different composition in high/low purity; SFc is common) | ΔP(2W\|Q) ≥ 20 pp, Neff adequate (stage scan running) |
| keep m_lb 4-bin split | A ↔ SFb / BNF | already present |
| keep 4 pT bins | – | finer pT only if sub-bin standardisation (Zll needs a finer pT axis) shows a residual |
| no eta fit axis | – | U2 test needs a probe-η axis in fit parents (absent) |
| Zll: discrete SV-state × CvsLight child (existing) | V/C ↔ SFl | already present; do not add continuous mSV bins |
| Zll q/g-enriched split (n_trk) | r_g/q ↔ SFl within Zll | new upstream branches; expensive; only if C5 says q/g matters |

Answers to Q31–33: the current pT bins are adequate. Eta is not warranted. New
control axes (W-quality, m_lb, discrete SV state) are worth more than more pT bins.

---

## I. Prioritised experiment plan

### Cheap (hours, existing inputs, no production)

| id | test | decision criterion |
|---|---|---|
| C1 | From the MC23E reduced W trees (RDataFrame, not PyROOT loop): $a_k,b_k$ for **all** pair flavours by (W1,W2) pT cell; P(2W\|mjj bin), P(2W\|max-score bin) | Predicted Herwig/Pythia lc+cl odds within ±30% of fitted 1.07–1.09 per pT **and** Sherpa ≈1 → proceed. Otherwise M-comp is not the free-1c mechanism; stop. |
| C2 | Linear/Fisher projection of the M-comp direction onto SFc (existing scoreboard derivative machinery), Herwig and Sherpa | ≥60% removal of Herwig 20–40 WP85/90 bias; Sherpa |Δpull| < 0.5 |
| C3 | Fix V-logit: write endpoints to all 7 HistoFiles (or use odds-NF construction); fail on `Cannot find histogram`; rerun the workspace θ scan only | Monotonic in all WP90/85 60–140 bins → schedule E2 |
| C4 | W light V: ll-pair SV-state Herwig/Pythia at fixed pT; cos(d_mSV, d_Mcomp) in SFc space (covariance-weighted) | cos > 0.8 → retire mSV as a composition proxy; cos < 0.5 with large ll V → V_light is a separate mode |
| C5 | q/g magnitude: ω_g per PCBT bin for ttbar W, bLep, Zll (from flavour-origin outputs when done); generator spread of ε_g/ε_q → predicted transfer δSF | δSF < 0.3 × expected total SFl uncertainty → q/g as constrained nuisance only; else plan the n_trk handle |
| C6 | Consume the full b truth chain when it finishes (do not restart) | label R vs A; choose BNF3's uncertainty partner |

### Medium (production or new code)

| id | work | criterion |
|---|---|---|
| M1 | Zll q/g parent with CvsLight-child and SV-state axes (FastFrames rerun of existing q/g job with two extra axes) → QG0 applied to C/V shapes, projected into SFl leverage | ≥50% Powheg leverage removed, MG not harmed → build q/g composition mode |
| M2 | Postprocess W-quality split | only if C1 passes |
| M3 | `wprobe_matching` Expression-NF builder, modelled on `d1c_migration.py`, with focused tests | C2 passes |
| M4 | Mechanical: legacy-move one-charm settings; promote baselines; NOCRASH removal | independent |

### Expensive (exact fits)

| id | fit | gate |
|---|---|---|
| E1 | Herwig + Sherpa: BNF3 + M-comp (± W-quality split); closure, ±1 injections, error ratios, ρ | Herwig SFc RMS ≤ 1.0; Sherpa comb ≤ 1.15; α within 2σ of source prediction for both; injection pulls < 1σ; max SF error ratio ≤ 1.2 |
| E2 | Zll V-odds (± q/g mode): MG, Powheg closure + injections | Powheg RMS ≤ 1.5, MG ≤ 1.0, V injection sign/amplitude recovered |
| E3 | Combined shared-SF fit with constrained r (or option 5) | only after E1 and E2 pass |

---

## J. Risks

- **Truth-definition dependence.** Both M ("after-FSR daughters", "unknown" state)
  and q/g (`PartonTruthLabelID`) are generator-record dependent. Keep "unknown"
  separate, and pair each truth-derived direction with a definition variation.
- **Circularity.** $a_k, b_k$ and the q/g response must come from the **nominal**
  model only. The alternative generator enters only as the stress test. Otherwise
  closure is manufactured.
- **Nuisance count.** The proposal adds at most one W parameter (replacing fixed
  lcl), one or two Zll parameters and one constrained $r$. Reject anything that
  needs per-cell freedom.
- **Hidden SF degeneracy.** Composition modes are degenerate with SFc unless the
  W-quality handle or pT-sharing constrains them, as free-1c's |ρ|≈0.85 shows.
  Require ρ and error-ratio gates.
- **Overfitting closure.** Require a-priori amplitude predictions (α_M from source)
  to match fitted values, not just RMS.
- **q/g model dependence.** Prior widths for $f_g$ and $r$ come from generator
  spread. That is a convention; document it as such.
- **No-harm.** Every change must be re-run on corrected Sherpa (ttbar) and MG (Zll).
- **Silent TREx failures.** `NOCRASH` already invalidated one decision. Treat any
  campaign result produced under `NOCRASH` with injected systematics as unverified
  until its `h` log is checked.
- **Data safety.** October campaigns are untracked and `/data` is not backed up.
  Consider committing the small campaign scripts and results tables.

---

## K. Answers to the 36 questions (short form)

1. $SF_f(x,j)=P_{\rm data}/P_{\rm MC}$ per flavour, pT and PCBT interval, with
   universality over topology (§A.1).
2. b and c: common (b from bLep, c from W). l: common only if q/g response is
   universal or its transfer is constrained (§F).
3. Parent yields vs pT (R), assignment (A), W-pair composition (M), auxiliary
   shapes (C-child, V), q/g composition.
4. §G: SFs + BNF3 + bLep c/l norms + one α_M + Zll norms + ≤2 Zll ε-neutral modes
   (+ constrained r).
5. Sherpa's bLep-b yield ratio is strongly pT-dependent below 60 GeV, while
   Herwig's is flat. **BNF3 works for both.**
6. Representative chain: Sherpa R-like (truth→jet response) plus A (+4.6 pp
   wrong); Herwig neither. Full scan pending.
7. Yes: purity 0.68–0.71 at 100–150 GeV vs 0.16–0.21 above 150 GeV.
8. BNF3 itself (yields vs pT). m_lb shape and b-JES are secondary.
9. Yes: keep BNF3 as a data-constrained parent-yield model.
10–11. Unknown between kinematics and conditional response: the truth kinematics
    are not stored. The deficit is present at fixed reconstructed cell. The stage
    decomposition is running.
12. Within-cell M: no (SV state ⟂ M). Via composition: likely yes (free-1c ≈ the
    M image, §E.3). Test with C1/C2.
13. Not for within-cell M. Plausibly yes as a composition proxy [H] (C4).
14. mjj or max HyPER score (purity being measured).
15. No evidence of a need. Test only after M-comp.
16. V on c-legs is small at fixed M. Light-jet V in ll pairs is untested.
17. The joint C×V oracle is a counterfactual of *template auxiliary shapes at fixed
    efficiency*. [H] its Powheg-specific part is q/g composition.
18. No for C×V as a single mode (harms MG). Possibly yes for V alone (portable).
19. Raw endpoints: MG and Powheg on the same side of Sherpa, so the likelihood is
    even in θ. The V-logit failure is a bug.
20. Yes: odds-NF construction (§C).
21. One portable V mode plus, if QG→C holds, a q/g mode that induces the C
    migration. Not independent free C and V.
22. `PartonTruthLabelID` (ghost, highest energy) for light. Hard-W identity for W
    jets.
23. Δf_g ≈ 0.17–0.24 (W light 8–25% gluon; Zll 24–47%).
24. Not for the Zll generator contrast (response-dominated). The topology question
    is open (C5).
25. Yes: about 10–13% per-origin generator differences.
26–27. Unknown. r is weakly constrainable from the topology mixture alone; a q/g
    observable is needed for a real measurement.
28. Nuisance, not a fixed correction (§F.2).
29. Gaussian prior from generator spread plus a definition variation.
30. Weakly (Δω_g ≈ 0.2). Not enough for per-bin r.
31–33. Keep pT bins; no eta; prefer control axes (§H).
34. Shared: α_M across pT cells (start global), V across flavours, r global.
    Local: SFs, BNF3, Zll norms.
35. Yes, but seed them with physics (M, V, q/g) rather than a generator SVD. The
    generator SVD's second mode was anti-portable.
36. §G, subject to the gates in §I.
