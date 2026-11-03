# Identifiability campaign — 2 November 2026

**Status: partially complete; externally blocked on Z production.** The central W/charm question is
answered. The production likelihood is reproduced outside TREx, validated against a real TREx fit,
and its all-SF information geometry is measured. Final freeze, coverage and the full combined closure
estimand are not done. The blocker is listed in §20.

Labels: **OBS** = verified here; **INT** = interpretation; **HYP** = hypothesis; **DEC** = decision.

## 1. Repository state and reproducibility (E0)

- OBS: the checkout was `refactor/p2-full-architecture` @ `fcfc009` with 207 dirty paths
  (103 M, 26 D, 78 untracked).
- OBS: snapshot branch **`snapshot/2026-11-02-local-science` @ `fac4d07`**, pushed to `github`.
  It contains 7075 files: all tracked changes plus untracked source, settings, tests, docs and campaign
  text artefacts. It excludes ROOT/NPZ/images, text files over 100 kB and any file over 1 MB.
- This campaign directory is not in that commit (see §19).

## 2. In-flight production

- OBS: Condor clusters **4059853** (705 Z joint-parent jobs) and **4059854** (27 signed W+jets jobs)
  have never executed. The user logs show only submit (000) followed by repeated
  disconnect (022) → reconnect failed "Job not found at execution machine" (024) → evicted (004).
  That is 1,202,640 cycles for 4059853 and 16,371 for 4059854, with zero outputs.
  `z_joint_production/logs/condor.log` is 1.6 GB and still growing.
- `condor_q`/`condor_rm` are denied in this session.
- DEC: no Z production, no signed W+jets diagnosis (§21), no published master bundle.

## 3. Tools built (all under `tools/`)

| tool | purpose | validation |
|---|---|---|
| `trex_like.py` | exact TREx likelihood from `.config`/`model.json`: wildcard attachments, Expression AntiSF, Constant, Tau, Gaussian MC-stat gammas profiled analytically, virtual MG×Sherpa hybrid, parent-conserving θ_A mode | vs historical TREx ttbar Herwig fit (86 free NFs): Hesse σ ratio median **1.001** (5–95% 0.991–1.014); independent best fit agrees, median **0.05σ**, max 0.38σ. `Tau` means σ=1/τ (verified). |
| `wprobe_identifiability.py` | exact multilinear W model on the full-stat pre-tag truth parent, with W SV-presence state | reproduces the 10-31 screen exactly; non-unity injections recovered to 1e-15 |
| `project_w_tag_states_sv.py` | Run-3 W parents keeping the SV-presence state (decoded from `averageLightJetsSVMass` offsets, `Root/Variables.cc`) | 90/90 shards per sample |
| `project_bpair.py`, `analyse_bpair.py` | electron b-pair parent, E5 | 3 generators |
| `run_combined_fisher.py`, `run_forward_stress.py` | E2/E4/E8 and forward stresses on the real combined model | — |

The combined model comes from `settings_combined_identifiability.ini`, rendered by
`render_combined_config.py` with the maintained `build_model` and structural audit. It has
508 regions, 245 NFs, 120 free + θ_A. Inputs: explicit symlink directory
`/data/leet/FFTutorial/identifiability_2026_11_02/splitByPt` (1_10 ttbar + 16_10 Z).

The Z nominal is built **virtually** using the `Postprocess/mapped_templates.py` contract: MG parent
yield and SumW2, Sherpa conditional shape, SumW2 allocated proportional to mapped yield. That gives
156 children; 45 signed child bins totalling −13.0 events are kept, not clipped. The HIER3 children's
raw provenance is unverified, as recorded on 10-22.

## 4. Likelihood used (the "starting candidate")

Shared SF_{b,c,l} at 5 explicit PCBT bins × 4 pT; AntiSF per response population
(blep, w1, w2, zll); BNF3 + per-pT bLep c (20% Gaussian) and l rates; m_lb; A90/X90 + AX0;
Norm_W_lcl/lb/bl per W pT pair; Z per-flavour/pT rates; HIER3 + CvsLight + SV.
SFl65 has `Tau=5`, i.e. a **Gaussian on SF, σ=0.20** (not log-normal). C×V/bCV65 are absent.
θ_A is added as an option.

## 5. H-SV (E3) — answered

- OBS (Fisher, Run-3, G0, everything free, no external info): **σ(θ_A) = 0.018** with the
  production SV-presence binning, versus **0.75** with that state collapsed (totals preserved).
  Collapsed, R²(θ_A ~ all SFc) = **0.995** and floating θ_A inflates SFc σ by up to 7.5×.
- INT: θ_A is constrained almost entirely by the SV-presence state of untagged (100–90) W jets.
  That state is a secondary charm counter: P(SV | c, rank 1) is 9–35% versus 1–7% for light.
  Without it, θ_A is structurally degenerate with SFc.
- OBS portability: P(SV | flavour, rank 1, pT) generator ratios are Herwig/Py8 0.95–0.99 (c) and
  1.02–1.05 (l); Sherpa/Py8 1.00–1.03 (c) and 0.99–1.04 (l).
- OBS closure: θ_A free with production SV recovers the truth shift.
  Herwig −0.055 → fit −0.071…−0.075; Sherpa (nonallhad) +0.197 → +0.212…+0.215.
  That is a stable offset of about +0.015–0.02, consistent with the few-% SV dependence.
  With SV collapsed the fit gives +0.32 (Herwig) and +0.51/−0.06 (Sherpa), which is the historical
  wrong-sign pathology.
- DEC: never collapse the W rank-1 SV state. The SV-presence generator dependence becomes θ_A's
  modelling uncertainty (~0.02).

## 6. θ_A fixed/free (E4) — Outcome A

- OBS (real combined model, Asimov): σ(θ_A) = **0.0090 (ttbar-only)**, **0.0072 (combined)**.
  Floating θ_A inflates SFc σ by at most 3.7% (median 0.2%); max |ρ(θ_A, SFc)| = 0.27.
- OBS (W model, charm pinned at 10%): with θ_A fixed at nominal, the worst Sherpa SFc pull is
  3.8σ (G0) and 5.6σ (G012); with θ_A free it is 1.1σ and 2.0σ.
- OBS (combined forward stress, Herwig): θ_A free fits −0.049, χ² improves 398→368, and the
  low-pT SFc90/85 shifts fall from −2.0/−2.5σ to −0.7/−1.0σ.
- INT: the historical "θ_A ∥ SFc" finding is SUPERSEDED for the current likelihood. Z only adds
  about 20% in σ(θ_A); the identifying information is W-internal (SV).
- HYP tested and rejected: the pooled-AntiSF bug caused the historical pathology. Historical pooled
  coefficients change the fitted θ_A by < 0.001. The historical cause stays unexplained.
- DEC: **float θ_A in the central model.** Assign ±0.02 (SV-presence portability) as its modelling
  term. Stop all other W-response nuisance development.

## 7. W tag-state categories (E6)

- OBS: the 10-31 screen's G0 σ(θ_A)=0.12 came mostly from holding cb/bc/cc pair rates fixed;
  freeing them gives 0.51. It also had no SV axis. SUPERSEDED.
- OBS (with SV): G1/G2 improve σ(θ_A) 1.9× (0.018 → 0.0094) but leave SFc risk unchanged
  (Herwig 0.060→0.058, Sherpa 0.068→0.072).
- DEC: **drop** exact W tag-state regions.

## 8. Reciprocal b (E5)

- OBS: reciprocal category (bHad 100–65, bLep 65–0): bb purity 21–24% in all generators.
  The failing bHad is light in 63–66% of events.
- OBS: true-bb κ = 0.997–1.002 (generator-stable).
- OBS: the double-tag estimator R·C/n₆₆ overestimates N_bb by 3–6×, and its generator ratios do not
  track the true N_bb ratios (Herwig true 0.90–0.94 vs DT 0.93–1.05; Sherpa 0.79–0.95 vs 0.74–0.86).
- INT: the category measures bHad-side mis-assignment, not the bLep-side composition behind the
  b-parent-oracle gain.
- DEC: **drop** reciprocal and ordered-pair development; **keep BNF3**.

## 9. All-SF information geometry (E2)

All 60 SFs float with no oracle fixing.

- OBS: the SF correlation matrix has condition number **14**; there is no structural SF degeneracy.
- OBS: the weakest modes (eigenvalues 0.18–0.25) are flavour-coherent adjacent-bin migrations at
  20–40 GeV (90↔85, 77↔65). INT: statistics-limited.
- OBS σ(SF) ranges:

| | σ range |
|---|---|
| SFb | 0.3–2.4% |
| SFc 90–77 | 0.5–3.2% |
| SFc70 | 3–7% |
| SFc65 | 5–11% |
| SFl 90–77 | 0.6–5% |
| SFl70 | 9–23% |
| SFl65 | 13–18% |

- OBS leave-one-topology-out σ inflation:

| | removing bLep | removing Z | removing W untagged | removing W tagged |
|---|---|---|---|---|
| SFb | 3.4–17× | — | — | — |
| SFc | 1.6–2.5× (none at 65) | **1.7–3.3×** | 1.15–1.66× | ≈1.00 |
| SFl | — | **4.8–11×** | — | ≈1.00 |

  W *tagged* cells carry no SF information; they constrain rates and θ_A.
- Answers:
  - Z (HIER3+CvsL+SV) is the leading charm handle.
  - Z breaks the c/light degeneracy.
  - The mid-pT loose-charm direction is not structurally weak.
- OBS rate audit: all 10 Norm_W_lcl and the high-pT lb/bl rates have < 0.5% effect on every SF σ.
  Norm_Zll_b and Norm_bLep_b cost up to 50% / 43% on some SFb σ.
- DEC: no compression is needed for precision. W rates are inert, so their freedom costs nothing.
  Compress only for robustness.

## 10. SFl65 (AC)

- OBS: the prior carries 77–81% of the SFl65 variance at 20–60 GeV and 40–47% at 60–400 GeV.
  Without the prior, σ = 37–41% (low pT) and 16–19% (high pT).
- DEC (requires your choice): low-pT SFl65 is prior-dominated and should be **reported as such**.
  Alternatives are an external light-calibration anchor (this changes the "fully simultaneous" claim)
  or tying SFl65 across 20–60 GeV. The width must not be tuned. Also note SFl70 is weak with no prior.

## 11. AntiSF support (E8)

- OBS: the nearest physical boundary at the nominal combined Asimov is **26σ**
  (AntiSFb_zll/blep 40–60).
- DEC: keep linear SF + derived complement.

## 12. Forward stresses (combined model, Z nominal), SF−1 in units of σ_stat

- Herwig (θ_A free): SFb65 −1.4…−3.0% (**−3.7 to −4.7σ**, every pT); SFb 85–90 at 60–400 GeV
  +2…+5% (2–2.5σ); SFc77/70 −3…−19% (−1.3 to −2.4σ); light within 1.1σ. χ² 368/1019.
- Corrected Sherpa (θ_A free): SFb 85–77 −2…−4% (≤2.4σ); SFc77 20–40 −12% (−3.3σ);
  SFc65 20–40 −17% (−1.5σ); light ≤1.2σ. χ² 888/1022.
- Full shift vectors are in `results/FORWARD_STRESS.json` and should be retained as vectors,
  not envelopes.
- Caveat: these are shifts from SF=1, **not** from the per-topology direct responses r_t. They are
  generator response vectors, not demonstrated fit biases.
- OBS, **unresolved**: the combined fit gives θ_A = +0.023 for corrected Sherpa, but the full-stat
  W source (`ttbar_nonallhad_Sherpa`, tagSide_2_10) gives a truth shift of +0.197.
  HYP: the 1_10/16_10 "SherpaSL" splits and the 2_10 tag-side Sherpa are different sample
  generations. **Verify DSIDs before using any Sherpa stress.**

## 13. Closure estimand (E1) — partial

- Done in the exact W model: oracle (non-SF parameters at truth) vs profiled fits, scored against
  the direct pooled W response r_W.
- OBS: with θ_A free the profiled fit beats the pre-tag oracle (Sherpa χ² 313 vs 433).
  INT: pre-tag rates are not the right oracle for selected samples, because b-leg tagging and pair
  composition are not factorised.
- OBS: including the alternative sample's own MC variance cuts Sherpa's χ² from ~780 to 313/577.
  Much of the historical "Sherpa non-closure" is Sherpa MC noise.
- Not done: per-topology r_t (bLep, W, Z) and the shared-SF oracle in the **combined** model.
  This is the next step (`effmc_utils.response_population_yields` with alternative sources).

## 14. Not done / not established

- q/g (E7): not started.
- C×V/bCV65 rederivation: not started; they remain off.
- Hybrid MC-stat covariance: the mapper's statistics are diagonal per child (σ_P² p_i). A
  deterministic Sherpa shape implies rank-1 σ_P² p pᵀ, so the per-bin errors overstate shape noise.
  The impact has not been quantified.
- Z yield/shape four-corner stresses, toy coverage, GOF and a frozen final model: not done.
- Data fit: not done.

## 15. Central architecture (provisional)

Current candidate (§4) **plus θ_A free**. W rank-1 SV state retained. BNF3 kept. No W tag-state
regions. No reciprocal region. C×V/bCV65 off. Linear AntiSF. SFl65 decision pending (§10).
Freezing requires: validated Z inputs (§2), combined-model r_t estimand, Sherpa sample provenance
(§12), and coverage.

## 16. Directions killed

- Reciprocal b and ordered b-pair likelihood (§8).
- Exact W tag-state regions (§7).
- Further W response/composition nuisances; independent Norm_ll/lc/cl; free1c/R1c/D1c (§6).
- AntiSF simplex coordinates (§11).
- Pooled-AntiSF explanation of the historical θ_A pathology (§6).

## 17. Paper story supported so far

Story 1+4: a simultaneous PCBT likelihood in which the one-charm W composition is measurable
**because** of an orthogonal secondary-vertex count in untagged jets. Z supplies the light and loose-charm
scale, and bLep supplies b. Most historical closure failures trace to non-identifying parameterisations
and MC-noise-dominated pseudo-data rather than to missing nuisances.

## 18. Key paths

- Campaign: `Fit/2026-11-02-identifiability/`. Results JSON: `W_FISHER_GRID.json`, `W_CLOSURE*.json`,
  `TREX_LIKE_VALIDATION.json`, `COMBINED_FISHER.json`, `FORWARD_STRESS.json`, `BPAIR_PRETEST.json`.
- W source NPZs: `results/W_SV_*_run3.npz`. B-pair NPZs: `results/BPAIR_*_run3.npz`.

## 19–21. Blocker and smallest external actions

1. `condor_rm 4059853 4059854`, then find out why execute nodes drop the starter
   (submit from a login session, check the shadow logs) and resubmit `z_joint_production/submit.sub`.
   This blocks the validated HIER3 Z parents, the master bundle, and the Z source stresses.
2. Run `signed_submit.sub` successfully to diagnose the negative Z W+jets parent
   (ΣW = −2.70, N_eff ≈ 1). It is unchanged; nothing was clipped.
3. Decide SFl65 (§10).
4. Confirm the DSIDs of the Sherpa samples behind the `ttbar_nonallhad_Sherpa` tag-side 2_10 and the
   1_10/16_10 SherpaSL splits.
