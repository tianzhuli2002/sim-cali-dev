# Simultaneous PCBT calibration — first-principles audit and research programme

31 October 2026. Read-only audit of `refactor/p2-full-architecture` at `fcfc009`
plus one new cheap source study (§8.1, `tools/`, `results/`). No settings,
production code, ROOT inputs or earlier campaigns were changed. A concurrent
Codex session was active in this repository during the audit and was not touched.

Evidence labels used throughout:

* **VERIFIED** — read from live code, generated config, ROOT input or fit output in this audit.
* **REPORTED** — stated in a dated campaign report; numbers not re-derived here.
* **HYPOTHESIS** — proposed mechanism awaiting a discriminating test.
* **SUPERSEDED** — retained only as history.
* **UNVERIFIED** — handoff statement I could not locate in the repository.

---

## 1. Executive scientific assessment

**The fit is not primarily stuck on physics. It is stuck because the
intended final likelihood has never been built from consistent inputs.** The
last eight campaigns optimised standalone or RooFit-product proxies, each
oracle-conditioned or generator-incoherent in a different way. The
production path (canonical settings → TREx combined config) currently encodes
a *different* likelihood from the one those campaigns validated.

| Class | Statement |
|---|---|
| **Known** | The live canonical ttbar/combined settings do not encode the validated BNF3 model: `blep_bottom_bins = 20,140,400` (two groups), `blep_complement = false` (no A90/X90), `tagging_reference = parent`, charm prior 5% instead of 20%, no CvsB-A90 split (VERIFIED, §2.3). |
| **Known** | In a TREx combined config the 100–90 AntiSF uses one ε vector pooled over ttbar **and** Zll MC (`effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc`). The complement is topology-specific by construction, so per-topology probability conservation fails for SF≠1. The validated product-NLL fits did not have this defect, because they combined separate workspaces (VERIFIED, §3.5). |
| **Known** | The Z C×V and BottomCV65 responses exist only as RooFit-native campaign code (`2026-10-22-final-mcmc-closure/tools/zmods.py`). The maintained generator implements `light_65=constrain` as a *linear* TREx `Tau` Gaussian, not the validated log-normal (VERIFIED). |
| **Known** | The MG-yield/Sherpa-shape Zll bundle cannot be produced. The HIER3 joint parent exists only for Powheg, and the Zll W+jets parent has a negative integrated yield. The master release is unpublished and nominal-only (VERIFIED, `Postprocess/MASTER_INPUT_VALIDATION.md`). |
| **Known** | No final all-SF combined Asimov, Fisher decomposition, forward Py8→alt closure or toy has ever been run on the intended model (VERIFIED, `2026-10-22-final-simultaneous-validation`). |
| **Known** | Generator-*incoherent* stresses (C1–C5) cannot close a shared SF, by arithmetic. Under coherent stresses (C6/C7) the shared architecture nearly closes (REPORTED, architecture audit; the BLUE identity is reproducible from its CSVs). |
| **Likely** | The ttbar W/charm Herwig failure is the image of a selected one-charm-pair *retention* difference (mode A). The likelihood cannot separate it from SFc with any GN2-derived observable now in use: fixing mode A at its true amplitude closes both Herwig and Sherpa (1.05/1.19), while floating it fails (REPORTED, final MC→MC closure §9). It is an **identifiability** problem, not a missing-parameter problem. |
| **Likely** | The b-side residual bias is a b/non-b *composition* degeneracy in the loose bLep states. The parent-rate oracle halves the median SFb bias (1.49%→0.81%) at no precision cost (REPORTED, STAGE0 decision). The one-sided bHad-tag selection discards the data-visible double-tag counting that could constrain this (§7, §8.1). |
| **Possible** | q/g composition is a minor contributor to the loose low-pT light topology transfer (8–15% of the actual calibration-pair discrepancy, REPORTED). |
| **Unsupported** | That more nuisance freedom in the W likelihood can fix Herwig charm portably. That q/g is the leading light-tension mechanism. That "conditional-parent/multinomial" factorisation is new information (it is already the BNF/`Norm_W_lcl` structure; §8.3). |

**Bottom line.** Before any new physics model, the programme must
1. make the production likelihood equal to the validated one;
2. produce one consistent input bundle;
3. run the oracle-free all-SF combined fit with an information decomposition.

The only new likelihood idea with a genuine new-information argument is the
**reciprocal b category** (double-tag counting). The only new W idea worth a
cheap test is **tag-state-categorised recovery of the ~80% of pre-tag W
events** now cut. It must be judged by whether it identifies the mode-A
direction, not by SFc statistical error.

---

## 2. Verified code/project state

### 2.1 Repository

* Branch `refactor/p2-full-architecture`, HEAD `fcfc009defc73df2b805d4967b76243665acec38`; 203 modified/untracked entries (all October campaigns untracked). Nothing reset or cleaned.
* After 22 Oct, only Postprocess master-input work changed (`mapped_templates.py`, `zll_shape_binning.py`, `prepare_master_release.py`, `publish_master_inputs.py`; 23 Oct). No new fits.
* A Codex session was running concurrently on the login node.

### 2.2 Selections (VERIFIED: `Root/TtbarSingleLeptonCalibrationFrame.cc`, `FastFramesConfig/TtbarSingleLeptonCalibration.yml`)

| Topology | Channel | Event selection | Probe(s) | Tag |
|---|---|---|---|---|
| b-enhanced | e+jets | basic (4–5 jets), m_T, MET, e p_T, valid HyPER, `Electron_pass_bhadtag_HyPER` = bHad passes `FixedCutBEff_65` | `bLep_indexHyPER` | bHad 65–0 |
| b-enh partition | — | A90: max W GN2 < WP90; X90: complement | same | — |
| W-probe | μ+jets | same baseline, bLep 85, bHad 77 | W1, W2 (p_T ordered) | bLep 85, bHad 77 |
| Zll | ee/μμ | Z window, boosted Z, ≥1 jet | leading probe | — |

PCBT ranks 1–6 map to 100–90, 90–85, 85–77, 77–70, 70–65, 65–0 (`selection_catalogue.py`).
Observable everywhere: SV mass in 3 bins (`-1000,0,2000,6000` MeV, i.e. no-SV / <2 GeV / 2–6 GeV).

**Information discarded by design (H5):**

| Variable | Use now |
|---|---|
| bHad PCBT (electron) | cut (65–0 only) |
| bLep, bHad PCBT (muon) | cut (85 / 77) |
| W1/W2 PCBT | fit category (ordered pair) |
| bLep PCBT | fit category |
| m_lb | fit category in bLep 100–90 (4 bins) |
| CvsB | bLep 90–85 A90 split at 0.70 |
| raw GN2 | W 65×100, 100×65 children at 6 |
| SV mass | 3-bin observable |
| Njets | selection only (4 or 5) |
| HyPER score, m_jj | validation only (tested and dropped) |
| CvsLight (Z) | children at 0.90 |
| lepton channel | e → b only, μ → W only (half of each channel unused for the other topology) |

### 2.3 Live settings versus validated reference (VERIFIED, `diff`)

| Key | `settings_ttbar_sl.ini` / `settings_combined.ini` (23 Oct) | Validated BNF3 (`settings/ttbar_{herwig,sherpa}_validation.ini`, 2026-10-16 ladder) |
|---|---|---|
| bLep bottom rate groups | `20, 140, 400` (**2 groups, BNF2-like**) | `20, 60, 140, 400` (BNF3) |
| A90/X90 complement | `false` | `true`, odds-ratio transfer, AX0 groupings |
| tagging reference | `parent` | `selected` |
| bLep charm rate | `gaussian:5%` | `gaussian:20%` |
| bLep CvsB at 90 | absent | A90, threshold 0.70 |
| W raw-GN2 parents | 65×100, 100×65, 65×90, 90×65 | 65×100, 100×65 |
| Z (combined) | CvsLight 0.90, HIER3, `light_65=constrain(0.20)` but no C×V, no bCV65 | AZBG = C×V + bCV65 + log SFl65~N(0,0.2) |

`settings_combined_alt.ini` uses yet another Z model (Sherpa yields, CvsLight 0.88, `light_65=inherit`).
**Any fit generated from the canonical settings today is not the model that the October evidence supports.**

### 2.4 Inputs

* `postprocess_root = /data/leet/FF/sim_cali_inputs/master` in all canonical settings; **the directory does not exist**.
* The latest valid ttbar merged inputs are `/data/leet/FFTutorial/sim_cali_postprocess_1_10/all` (verified to contain the electron `BQualityDiagnostics{Reco,Truth}` parents and all muon parents).
* Zll: `sim_cali_postprocess_16_10` split files. The mapped hybrid is a stale symlink to 1_10 (1,856 vs 1,520 objects, no HIER3).
* The muon pre-tag study (`Postprocess/diagnostics/muon_tag_side_2_10`) has full-stat Run-3 signal shards at `/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat` (25 GB). The merged directory symlink `/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10 → /home/leet/FF/campaign_outputs/…` **dangles**, and no data/background pass exists.
* Infrastructure on 31 Oct: transient CVMFS/`/data` stalls left processes in uninterruptible I/O (also an unrelated `git status` on `/data`). Long PyROOT jobs need timeouts.

### 2.5 Campaign map (decision chain only)

| Date | Directory | Role | Status |
|---|---|---|---|
| 1–5 Oct | `final_model/`, `2026-10-04/05-*` | K1/Z3 standalone references, C65 SFc studies | SUPERSEDED as references; C65 lessons kept |
| 16 Oct | `2026-10-16-corrected-sherpa-closure` | corrected Sherpa SL + fixed Py8 DL, BNF2/3 ladder, free1c/R1c exact, BNF oracle | REFERENCE |
| 17–19 Oct | `topology-qg`, `flavour-origin`, `causal-completion`, `calibration-design-audit` | q/g, hard-role, V-logit (invalid), q/g→C×V (inconclusive) | mechanism history |
| 18 Oct | `causal-likelihood-design`, `causal-physics-next` | Z HIER3 cvsl_all models | Z references |
| 20 Oct | `causal-integration`, `reference/2026-10-20` | product-NLL stress C0–C5, exact C×V, W-B (dead), tt_hw_sv INVALID | REFERENCE |
| 22 Oct | `architecture-audit` | coherence diagnosis, C6/C7, AZT | REFERENCE |
| 22 Oct | `final-mcmc-closure` | AZBG Z freeze; ttbar modes A/B rejected; W-quality dropped | REFERENCE |
| 22 Oct | `ttbar-final-factorised-response` | C1/C2 factorisation; no portable W mode | REFERENCE |
| 22 Oct | `final-simultaneous-validation` | blocked at input Gate A | BLOCKER |
| 23 Oct | `Postprocess/MASTER_INPUT*.md` | master bundle route; blocked | BLOCKER |

---

## 3. Exact likelihood reconstruction

Source: generated BNF3 config
`/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_bnf3_lcl_bridge/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_bnf3_lcl_bridge.config`
(456 regions, 893 floating parameters in K1-family fits), plus `antisf_policy.py`
and `wprobe_model.py`. Product of Poisson bins with Barlow–Beeston-lite γ
(`MCstatThreshold 0.02`), `SPLUSB`.

### 3.1 PCBT response and complement

For flavour f, p_T bin k, rank s∈{2..6}: R_f(s,k) = SF_f(s,k), with

  R_f(1,k) = AntiSF_f(k) = [1 − Σ_{s≥2} ε^{MC}_{f}(s,k) SF_f(s,k)] / ε^{MC}_f(1,k),

so Σ_s ε_s R_s = 1 exactly, given the ε used. Example (VERIFIED): AntiSFb_20_40 = (1 − 0.0657 SF90 − 0.1072 SF85 − 0.0894 SF77 − 0.0579 SF70 − 0.5452 SF65)/0.1347.
For b the 100–90 coefficient 1/ε₁ ≈ 7.4 makes the complement an amplifier of every pass-SF error.

### 3.2 b-enhanced (electron), per bLep p_T bin k, partition P∈{A90,X90}, region r, SV bin x

  μ_{P,r,k,x} = Σ_{f∈b,c,l} T^{MC}_{f,P,r,k,x} · ν_f(g(k)) · R_f(s(r),k) · M_f^P(k),

* regions r: pass 90–85 (A90 split CvsB<0.70 / ≥0.70), 85–77, 77–70, 70–65, 65–0, and 100–90 split into m_lb ∈ {0–60, 60–100, 100–150, 150–∞} (0–60 merged with 60–100 at low p_T);
* ν_b = `Norm_bLep_b` in **3 groups** (20–60, 60–140, 140–400) = BNF3; ν_c = `Norm_bLep_c` per p_T with a 20% Gaussian; ν_l = `Norm_bLep_l` per p_T, free;
* M^A_f = m_f/(1−a_f+m_f a_f), M^X_f = 1/(1−a_f+m_f a_f) with a_f the nominal A fraction (e.g. a_b(20–40)=0.802). It conserves A+X per flavour. m_b is global, m_c is per p_T in 20–40 only, m_l is per p_T;
* the bHad-tag efficiency and the W-jet anti-tag response carry **no SF**. They are absorbed into ν and m.

### 3.3 W-probe (muon), ordered p_T cell (p₁≥p₂), ordered ranks (i,j), raw-GN2 child, SV bin x

  μ_{ij,p₁p₂,x} = Σ_{k∈pairs} T^{MC}_{k,ij,p₁p₂,x} · ν_k(p₁p₂) · R_{f₁(k)}(i,p₁) · R_{f₂(k)}(j,p₂),

* ν_{ll}=ν_{lc}=ν_{cl}= `Norm_W_lcl_<p₁p₂>` (10 cells), ν_{lb}=`Norm_W_lb_<cell>`, ν_{bl}=`Norm_W_bl_<cell>`; cc, bb, cb, bc and non-ttbar fixed to MC;
* one entry per event (pair cell), so W1/W2 from one event are never double counted; ordered lc≠cl is preserved;
* 65×100 and 100×65 cells are split at raw GN2 = 6.

### 3.4 Zll, per flavour, p_T bin, rank s, child c (CvsLight 0.90 or HIER3 in 65–0), SV bin x

  μ = Σ_f N^{MG}_{f,k,s} · P^{Sherpa}(c,x | f,k,s) · ν^Z_f(k) · R_f(s,k) · [1 + α_CV δ^{CV}_{f=c}(c,x) + β_bCV δ^{bCV}_{f=b,s=6}(c,x)],

with ν^Z free per flavour × p_T, C×V and bCV65 parent-preserving (Σ_{c,x} δ = 0 per parent), log SFl65 ~ N(0, 0.2). This is the **intended** form. The maintained TREx path lacks the bracket and uses a linear 0.2 Gaussian.

### 3.5 Combined

SF_{f,s,k} is shared. Parent rates ν are topology-specific. **AntiSF must be topology-specific**:

  AntiSF^T_f(k) = [1 − Σ_s ε^T_{f}(s,k) SF_f(s,k)] / ε^T_f(1,k).

The live combined generation builds one `AntiSF{f}_{k}` from ε pooled over all nominal MC of both topologies (VERIFIED in `effmc_utils.py:737` and in `20-9-Presentation/fits/alt_mc/combined/.../combined_alt_mc_floatSFl_g10.config`, where `AntiSFl_20_40` multiplies both `light_jets_fail_*` (ttbar) and `Zll_light_jets_pass_pcbt100_*` samples). The induced error is

  δ_T = Σ_s (SF_s − 1)[ε^T_s − ε^T_1 ε^{pool}_s / ε^{pool}_1].

It vanishes in Asimov at SF=1, so closure tests at SF=1 cannot see it. Under alternative-MC truths (SFc 0.9–1.4) it is a percent-level shape error in Z charm/b. Within ttbar the same pooling mixes bLep and W-probe b populations.

### 3.6 Parameter ownership: where MC parent predictions enter the SF estimator (H4)

| Entry point | Fixed MC assumption | Absorbed by if wrong |
|---|---|---|
| bLep b rate within 20–60 | 20–40 : 40–60 b ratio | SFb(20–40) vs SFb(40–60) via the 100–90 bin |
| bLep charm rate | 20% prior | SFb loose (c lives in 100–90…85–77) |
| bHad flavour composition inside each bLep class | fixed | ν, and SF via the non-b 65–0 tag component |
| ll:lc:cl inside `Norm_W_lcl` | fixed | **SFc** (mode A) |
| cc, bb, cb, bc, non-ttbar in W | fixed | SFc/SFb at 65–0 |
| A/X fraction a_f | fixed shape, free odds m_f | — |
| ε in AntiSF | pooled (combined) | shape error ∝ (SF−1) |
| Z: MG parents × Sherpa conditional | conditional shape | C×V, bCV65, SFc65_60_140 |

There is no place where a free *total* rate leaks into SFs. The leaks are all **internal compositions fixed to MC**. This is why "conditional-parent factorisation" (F3) adds nothing new (§8.3).

---

## 4. Historical experiment audit

| # | Question | Experiment (location) | Result | Lesson | Status |
|---|---|---|---|---|---|
| 1 | b parent rate | BNF2 → BNF3 (`2026-10-16…/settings/matched_ttbar_ladder`) | Herwig SFb RMS 1.03→0.93, SFc unchanged 1.74; Sherpa 1.12/1.08 | p_T structure of the bLep b rate matters | VERIFIED (FITS.csv) — accepted |
| 2 | b parent rate oracle | BNF fixed at true alt/nom ratios 1.050/1.111/1.265 (STAGE0 decision) | median SFb bias 1.49%→0.81%, \|pull\| 0.92→0.50, σ 0.0226→0.0220 | b-side information is missing, not freedom | REPORTED |
| 3 | smooth BNF | various | unstable | — | REPORTED, dropped |
| 4 | m_lb split | K1 family | assignment purity handle (0.58–0.70 below 150 GeV) | keep | accepted |
| 5 | WAnti / complement | A90/X90 with odds-ratio, AX0 vs AX1 | early catastrophic versions SUPERSEDED; AX1 overcorrects | keep A90/X90 + AX0 | accepted |
| 6 | bHad/bLep shell controls | `final_model/PHYSICS_STATUS` | fail 1.5 enrichment gate | shells ≠ pair likelihood | NOT_INFORMATIVE |
| 7 | C65 SFc | A1 mSV shape, CvsLight-0.90 split, active-b migration (Oct 4–5) | no C65 pull fixed; error ratio ~1 | true closure failure, not inflation | rejected |
| 8 | one-charm freedom | free1c / R1c exact (BNF2) | Herwig SFc 0.79/0.95; Sherpa 1.42/1.74; error ×1.82, \|ρ\|0.85 | non-portable; free1c inflates errors | rejected |
| 9 | exact1c / D1c | 28 settings audited (`ttbar-final-factorised-response/ttbar/ONE_CHARM_HISTORY_AUDIT.csv`) | no corrected-Sherpa success; score splits = observation splits | no unexplored loophole | closed |
| 10 | W conditional SV | `tt_hw_sv` | SFc 0.565 was an endpoint artefact (single HistoFile) | audit Down==nominal | INVALID |
| 11 | W-B corrected | projector only (α=0.87±0.08, Herwig SFc 0.58) | exact TREx jobs died | Herwig-only direction | non-portable |
| 12 | modes A (c-retention) / B (association) | exact RooFit refits (final-mcmc-closure §10) | A: H 0.98, S 1.74, over-pull 1.8–2.9×; B: amplitude 7σ off, wrong sign for Sherpa | **A fixed at its true amplitude closes both (1.05/1.19)** | rejected as NPs |
| 13 | C1+C2 factorised response | projector (ttbar-final-factorised-response §7) | common sum/difference fail Sherpa; own-generator oracle closes both | factorisation right, direction generator-specific | rejected |
| 14 | W quality | HyPER max ≥0.5, m_jj window | shifts not concentrated; Sherpa −13 pp score difference | not a discriminator | dropped |
| 15 | free ll/lc/cl | historical | strongly degenerate with SFc | never again without new handle | dropped |
| 16 | residual SVD | Sherpa→Py8 whitened residual, 104 directions (`20-9-Presentation/…/sherpa_closure_mechanism_campaign_28_9`) | 86.80% explained; largest residuals untagged W cells and electron PCBT65 | generator difference is mostly rate/composition, not SF | VERIFIED number; component split REPORTED |
| 17 | Z flavour separation | CvsLight, HIER3, raw-GN2 3.5 | Z3 70–65 frozen; 65–0 needs design | — | history |
| 18 | Z charm C×V | exact, parent-preserving | Powheg SFl 2.88→0.46 (oracle b/c); MG 0.92→0.99 | one mode; standalone is oracle-conditioned | accepted |
| 19 | Z V-logit | causal-completion | endpoints in one HistoFile; NOCRASH hid errors | — | INVALID |
| 20 | Z SFc65_60_140 | bCV65 (b child×SV in 65–0) | moves +0.28 (4.4σ) is b-template shape | genuine new mode | accepted (Powheg-derived) |
| 21 | Z SFl65 | free/fixed/tied/logN | logN 0.2 closes both; free hits bound for MG | prior width from generator spread | accepted |
| 22 | combined C1–C5 | product NLL | fail = BLUE of incompatible truths (slope 1.01) | incoherent stress ≠ model defect | reinterpreted |
| 23 | combined C6/C7 | coherent, AZ/AZBG | TT SFc 1.07 / 1.33, Z SFl 0.54 / 1.13 (AZBG) | shared SF viable | REFERENCE |
| 24 | topology-local SF | AZS/AZC | ttbar tight light σ 0.5–1.9; Z c/l ρ 0.996 | not identifiable | rejected |
| 25 | AZT | one c/l transfer mode, LOO | TT SFl 1.17/1.22, max error ×2.84 on one coordinate | candidate external systematic | open |
| 26 | q/g | composition standardisation, exclusive-PCBT counterfactual | 35–40% of clean same-generator gap, 8–15% of calibration pairing; Zll Powheg failure not q/g | contributor only | REPORTED |
| 27 | muon tag-side | T0–T5 tightening (`muon_tag_side_2_10`) | tightening loses 10–36% stats, small purity gain; **T0 keeps 17–19% of pre-tag** | loosening never tested | open (§8.4) |

The handoff's q/g numbers (b-enh/Z +4.96±1.74% → +2.74±1.79%, p 0.0024→0.098) are **UNVERIFIED**: I did not find them in any campaign document. The closest verified products are `2026-10-20-causal-integration/light/results/QG_COMPOSITION_STANDARDISATION.csv` and `2026-10-19-causal-completion/qg/*`.

---

## 5. "Already tried" blacklist

Do not propose these again without **materially different mathematics or a new data-visible handle**:

1. BNF4/BNF5 or smooth BNF scans; AX1/AX2.
2. free1c, R1c, global c-retention mode A as a free NP; exact1c/D1c/max-D1c threshold scans; ordered CvsLight thresholds on W.
3. Free `Norm_ll`, `Norm_lc`, `Norm_cl`.
4. HyPER max-score or m_jj W-quality splits; W-quality transfer.
5. Association mode B; M/2W assignment states; conditional W-SV morphs (C2 common sum/difference); W-B transport.
6. Raw-GN2 W children beyond the existing 6-threshold parents.
7. Second Z C×V mode; b C×V on all intervals; charm C×V on HIER3; Z V-logit; SFl65 free/fixed/tied.
8. Fully topology-local SF vectors (AZS/AZC/AZCS).
9. Independent SF_q, SF_g; broad q/g or u/d/s scans; q/g → C×V without the joint Z source table.
10. bHad/bLep shell control regions (enrichment-gate failure).
11. A/X complement redesigns.

What is **not** on the list, and why:

* **The reciprocal b category.** Earlier tag-side studies changed the *cut*. This retains a disjoint category in the likelihood and creates a double-tag counting identity (§8.1).
* **Tag-state-categorised W recovery.** T0–T5 only *tightened*. Loosening with the b-pair state as a fit category has never been built (§8.4).

---

## 6. Critical assessment of the current interpretation

1. **"BNF3 + m_lb + AX0 solves much of the b side."** Too strong. It is the best *tested* structure, but the oracle shows half the SFb bias is a missing-information effect. And the live production settings are not even BNF3.
2. **"Zll removes enough c/l degeneracy that ttbar charm needs no more complexity."** Supported only in RooFit product fits with separate workspaces, oracle-free and coherent (C6/C7). Never shown with the final source model, topology-specific AntiSF and TREx-native Z responses. Plausible, not established.
3. **"No universal W nuisance passes portability" ⇒ "Herwig/Sherpa are modelling alternatives."** Correct as a decision. The stronger reading is: *the A direction is physical and data-unidentified* (fixed true amplitude closes both). That turns the question into "which data handle measures c-retention?" rather than "which NP?".
4. **"q/g is a plausible missing mechanism for the shared light calibration."** The repository evidence is weaker than the handoff implies. Composition-only PCBT counterfactuals are small (transfers ≲1.5%, mostly <1σ). The Zll Powheg failure is charm C×V, not q/g. And in an MC→MC test the q/g mixture is already inside each topology's MC templates. A "q/g correction" is therefore really a model of how the *data/MC* response differs between q and g, which MC cannot supply. Keep q/g as a mechanism for the AZT direction, nothing more.
5. **Closure direction.** All ttbar closures fit the *alternative* model to Py8 pseudo-data. The final configuration is Py8 model → alternative nature. "First-order equivalent" has not been verified. One forward refit per generator is needed before the systematic prescription.
6. **Truth definitions.** The ttbar light truth uses full Sherpa non-allhad, not the corrected SL+DL split. Zll SFl65 truth uses the 70+65 union in the combined scorer. Both are minor but must be fixed in the canonical scorer.
7. **Pull metrics.** The SFc RMS is dominated by one cell (`SFc_pcbt65_60_140`). Use worst-cell lists and independent-error pulls, never only RMS.

---

## 7. Information/identifiability diagnosis

| SF block | Measured by | Statistical σ (approx.) | Dominant limitation |
|---|---|---|---|
| SFb 90…65 | ttbar b-enh (e) | 0.3–1% (65), 2–3% (loose) | b/non-b composition in loose bLep states (modelling); oracle-sensitive |
| SFb in Z | used as background | — | Z b production ME-dependent (Powheg vs MG χ²=144/20) |
| SFc 90/85/77 | ttbar W (μ) + Z charm | 5–6% (77), 4–10% (90/85) | **mode A degeneracy** (modelling) |
| SFc 70/65 | W 65×100/100×65 + Z HIER3 | 15–40% | statistics + Z b-template shape (bCV65) |
| SFl 90/85/77 | Z (and ttbar W loose) | 1–3% | small coherent transfer at low p_T (AZT) |
| SFl 70/65 | Z only | 15–34% (65) | statistics; prior |

Weak directions:
* **W1** SFc(loose) ∥ ll:lc:cl retention: modelling-driven, data-unidentified with GN2 observables.
* **W2** SFb(loose bLep) ∥ non-b bLep composition / ν_b: partially statistical, oracle shows a recoverable part.
* **W3** Z c/l (ρ≈0.996 locally): removed by ttbar SFc in the combined fit.
* **W4** SFl65 Z: statistical, prior-dominated.
* **W5** loose low-p_T light topology transfer: modelling (AZT).

The 87% explained-residual result (#16) says generator differences live mostly in rate/composition directions the model already has. What remains is concentrated in untagged W cells and electron PCBT65 bins. Those are exactly W1 and W2.

---

## 8. Critical evaluation of candidate ideas

### 8.1 Reciprocal b category (HIGH VALUE, P1)

**Mathematics.** For correctly assigned true-bb events in a p_T cell, the full b-pair table is n_{ij} ≈ N_{bb} ε^h_i ε^ℓ_j SF_i(p_h) SF_j(p_ℓ) (+ non-bb). The current likelihood uses only the row i=6. Its total R = N_{bb} ε^h_6 SF_6(p_h) is absorbed by ν_b, and only the bLep *shape* is measured. Adding the disjoint column j=6, i≤5 gives the column total C = N_{bb} ε^ℓ_6 SF_6(p_ℓ) and the shared corner n_{66}. Then N_{bb} ≈ R·C/n_{66}: the classic double-tag counting identity. **The true-bb parent becomes a data-measured quantity**, separating it from the non-b bLep components that sit in the same loose states. That is precisely the information the parent-rate oracle injected by hand. It also adds bHad-leg measurements of SF_{1..5}(p_h).

**Risks.** The bHad leg has more W-jet mis-assignment when it fails the tag (c/l contamination). Leg-to-leg tag correlation (the ATLAS dilepton PDF method carries a correlation factor). Generator dependence of bHad wrong assignment. Both legs share the same SF (that is the universal-SF assumption, already made).

**Cheap pre-test (run here).** `tools/project_bpair.py` collapses the existing merged 1_10 `Electron_basic_final_HyPER_BQualityDiagnostics{Truth,Reco}` parents (no bHad cut; bLep/bHad p_T, PCBT, Njets, W GN2, four truth flavours). `tools/analyse_bpair.py` builds a PCBT-only likelihood with the live rate structure (BNF3 ν_b, ν_c 20%, ν_l free; AntiSF per leg) for A = current row and B = row + reciprocal column, with shared ν. It reports the profiled σ(SFb) and the linearised Py8-model→Herwig/Sherpa-data bias against direct truth. Results: §8.1a (filled from `results/`).

**Caveat.** The pre-test omits m_lb, SV and the X90 partition, which also separate b from non-b. It measures the *relative* information gain; a positive result must be confirmed with an exact fit.

### 8.2 Ordered b-pair PCBT likelihood (CONDITIONAL on 8.1)

This is the ATLAS dilepton "PDF" method transplanted to l+jets with HyPER roles. It is not novel in the field; it is novel here because of the explicit wrong-assignment modelling. A full 6×6 is wasteful: loose×loose cells are dominated by mis-assignment and non-ttbar, and carry little SF information while importing assignment modelling. The minimum useful set is the **L-shape (row 6 ∪ column 6)**; extend to row/column 5 (70–65) only if the Fisher gain of the L-shape is large and the next shell adds >10% more. Every event appears in exactly one cell. The selection is defined by reconstructed ranks only (no circularity: SFs act on templates, not on the selection).

### 8.3 Conditional-parent / Poisson×multinomial (DROP as an experiment; keep as a lens)

For any component whose total rate floats freely and whose state probabilities are normalised (AntiSF), Poisson(n_s | ν p_s) ≡ Poisson(N | ν) × Multinomial(n | N, p) (Baker & Cousins 1984). The SF estimator is unchanged. ν_b, ν_c, ν_l and `Norm_W_lcl` already implement this, except for the 20–60 grouping, and BNF4 is blacklisted. The parameter span is identical, so no information or robustness gain is possible. The real leaks are the **fixed internal compositions** (§3.6), and those need data handles, not reparameterisation.

One parameterisation question survives as PARK: the AntiSF amplifier 1/ε₁(b) ≈ 7–10. A stick-breaking/logit parameterisation of p_s, reporting standard SFs as functions, could improve Minuit conditioning. Do it only if the final combined fit shows Hesse problems.

### 8.4 Looser W-side b requirements with tag state as category (CONDITIONAL, P1-b)

**Verified numbers** (`muon_tag_side_2_10/TAG_SELECTION_SCAN.csv`, inclusive Run 3):

| sample | T0 / pre-tag | b-containing W pairs T0 → pre-tag | lc+cl fraction T0 → pre-tag |
|---|---:|---:|---:|
| Py8 | 0.186 | 4.9% → 49.3% | 36.7% → 18.2% |
| Herwig | 0.171 | 5.2% → 50.8% | 35.3% → 16.9% |
| Sherpa | 0.194 | 4.2% → 46.7% | 41.5% → 21.5% |

The pre-tag sample holds ~2.7× (Py8) more lc+cl pairs than T0, so a factor up to ~1.6 in σ(SFc) is statistically available. Half the added pairs contain a b, though, so only pairs where the b sits in a tight W rank are cleanly separable. **The decisive metric is not σ(SFc)**: SFc is already modelling-limited by mode A. The test is whether the new categories (bLep/bHad rank × W pair) have a *different A-mode/SFc mixture*, so that the profiled Fisher matrix with θ_A floating becomes non-singular. Expected outcome: probably negative. Loosening changes b leakage, not charm retention. That is why this is a cheap Fisher test only, after 8.1.

### 8.5 q/g-conditioned common light response (PARK as fit model; P3 mechanism)

`SF_{ℓ,a} = SF_ℓ · C_{a}^{MC}` with C taken from an MC/MC ratio models a *generator* difference, not a data/MC difference. Applied to data, it is a tuning to the chosen generator pair. A multiplicative shell correction also breaks Σ p_s = 1 unless every shell and the AntiSF are rebuilt per q/g class, i.e. with two complements per topology. If q/g is used at all, the physically correct form is a **GN2 score shift (logit migration) per q/g class**, which conserves probability automatically. It should enter only as the *direction* of the single AZT topology-transfer mode, with prior width from the generator spread. The cheap test is: cosine between the q/g-predicted transfer vector and the LOO AZT vector v₁.
* cos > 0.8: adopt q/g as the physical interpretation and prior of AZT.
* cos < 0.5: q/g stays a documented minor systematic.

A/B/C/D exact fits are not needed.

### 8.6 Njets (PARK; zero-cost add-on to 8.1)

The `BQualityDiagnostics` parent books `nJets` (4, 5). Selection is 4 or 5 jets only, so it is a 2-category split. It is useful only if the generator shift in the bLep non-b fraction differs between 4 and 5 jets *and* data can see it. The pre-test reports the composition by Njets. A split without a composition contrast adds parameters, not information.

### 8.7 Orthogonal charm handle (P5, CONDITIONAL)

The quantity to constrain is the selected one-charm fraction (mode A, a ±4% effect between generators), **independently of GN2**.
* **Soft muon in W jet** (cf. the CMS charm-tagger calibration with W+c soft-muon OS−SS; ATLAS W+c / W+D measurements). Estimate: ε_SMT(c) ≈ 4–5%, ε(l) ≈ 0.3–0.5%, ε(b) ≈ 20% → c purity ~50% in W jets. The absolute rate depends on charm-hadron species fractions and semileptonic BRs (D⁺ 16%, D⁰ 6.5%), whose generator dependence is itself ~5–10%. That is larger than the 4% signal, so **expected information on θ_A is marginal**. Soft-muon candidates are not in the current compact parents, so this needs new production.
* **Exclusive D\*→D⁰π, D⁰→Kπ** inside W jets: ~0.2% of charm jets, O(10³) candidates, statistically marginal.

Neither beats the cost until the combined fit proves W1 is the leading residual after the P0 fixes. Treat Herwig/Sherpa charm as a modelling systematic.

### 8.8 Lepton-channel split (P5 note)

e → b and μ → W each discard half the lepton-flavour statistics of the other topology. A disjoint partition by *tag state* instead of lepton flavour (e.g. bHad 65 ∧ WAnti90 → b-probe; bLep 85 ∧ bHad 77 ∧ ¬WAnti90 → W-probe, with the overlap assigned to one) could give up to √2 in σ(SFc). It needs new parents and is useful only if SFc becomes statistics-limited after W1 is handled as a systematic.

---

## 9. Literature/novelty map (from memory; no web access in this session — verify references before citing)

| Work | Problem solved | Mapping here | Novelty of our use |
|---|---|---|---|
| ATLAS b-tag ttbar dilepton PDF calibration, EPJC 79 (2019) 970, arXiv:1907.05120; later PCBT updates | two-jet combinatorial likelihood over joint tag states | **is** the b-pair likelihood (8.2) | l+jets with HyPER roles and explicit wrong-assignment components; reciprocal L-shape |
| ATLAS c-jet mistag in ttbar l+jets via W→cs, EPJC 82 (2022) 95, arXiv:2109.10627 | SFc from W jets with kinematic fit | our W probe | ordered pair + Zll joint |
| ATLAS light-jet mistag with Z+jets (negative tag / flip), EPJC 83 (2023) 728 | SFl | our Zll; the flip-tagger route is the external cross-check | — |
| CMS JINST 13 (2018) P05011; CMS charm-tagger calibration JINST 17 (2022) P03014 | iterative/shape calibration, W+c soft muon | SMT handle (8.7) | — |
| Baker & Cousins, NIM 221 (1984) 437 | Poisson ≡ multinomial with free total | 8.3: proves no gain | none |
| Cowan, Cranmer, Gross, Vitells, EPJC 71 (2011) 1554 | profile likelihood | evaluation | — |

Publishable content: a coherent-reference simultaneous b/c/light PCBT calibration across two topologies with an identifiability map and an explicit separation of process-coherent from process-specific generator effects (Story C). The reciprocal-category result is an ATLAS-internal methodology improvement, not a stand-alone paper.

---

## 10. Prioritised roadmap

| ID | Priority | Label | Item |
|---|---|---|---|
| P0.1 | P0 | MUST | Reconcile `settings_ttbar_sl.ini`, `settings_combined.ini`, `settings_combined_alt.ini` with the validated BNF3 + A90/X90 + AX0 + CvsB-A90 + 20% charm + 2 raw-GN2 parents (copy the `[ttbar]` block of `settings/ttbar_herwig_validation.ini`). Add a test that the resolved combined model's ttbar block equals the validation one. |
| P0.2 | P0 | MUST | Topology-specific AntiSF in combined generation (`antisf_policy.py`, `effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc`): names `AntiSF{f}_{ttbar|zll}_{pT}`, sharing SF parameters. Within ttbar, decide explicitly whether bLep and W-probe populations share ε (they should not). Test: Σ_s ε^T_s R_s = 1 per topology for random SF vectors. |
| P0.3 | P0 | MUST | Z input bundle: HIER3 joint parent for MG, Sherpa, backgrounds and data, or a documented physics decision to replace HIER3 by an available 65–0 child; resolve the negative Zll W+jets parent by sample/selection review; publish the master release. |
| P0.4 | P0 | MUST | Port C×V and bCV65 into TREx (`Systematic` with `HistoPathUp` per HistoFile, all seven Z HistoFiles, no pruning on them), or declare the RooFit product NLL the production path. Re-derive bCV65 around the MG-yield/Sherpa-shape reference. Make the SFl65 prior form match the validated log-normal, or re-validate linear. |
| P0.5 | P0 | MUST | Canonical truth scorer: corrected Sherpa SL+DL light truth; exclusive 65–0 Zll truth; one scorer for all fits. |
| P0.6 | P0 | MUST | Baseline: oracle-free all-SF combined Asimov + per-topology Fisher decomposition + weak eigenmodes; then forward Py8-model → Herwig / corrected-Sherpa (coherent) closure. |
| P1.1 | P1 | HIGH VALUE | Reciprocal b column: pre-test (done, §8.1a) → exact standalone ttbar fit → combined. |
| P1.2 | P1 | HIGH VALUE | θ_A identifiability Fisher test of tag-state-categorised W recovery (pre-tag muon parents; re-merge shards). |
| P1.3 | P1 | CONDITIONAL | q/g vs AZT direction cosine (source-only). |
| P2.1 | P2 | CONDITIONAL | Final architecture M2 = shared SF + C×V + bCV65 + SFl65 logN + (reciprocal if P1.1 passes) + AZT external mode; Herwig/Sherpa refit envelopes. |
| P3 | P3 | CONDITIONAL | Why the reciprocal works (truth-class decomposition of the gain); why AZT is q/g or not. |
| P4 | P4 | MUST (later) | Third generator for the W1 rank question; systematic endpoints (the FastFrames `automatic_systematics=false` today); toys/coverage. |
| P5 | P5 | PARK | Soft-muon/D\* charm handle; lepton-channel repartition; L-shape extension to rank 5. |
| P6 | P6 | PARK | Logit/stick-breaking PCBT parameterisation; full 4-jet joint tag-state likelihood. |
| — | — | DROP | Conditional-parent reformulation as a new model; q/g multiplicative shells; Njets NF; everything in §5. |

---

## 11. Exact implementation plan

### P0.1 Settings reconciliation
* Files: `Fit/settings_ttbar_sl.ini`, `Fit/settings_combined.ini`, `Fit/settings_combined_alt.ini`.
* Copy the BNF3 keys from `Fit/settings/ttbar_herwig_validation.ini`: `blep_complement = true`, `blep_tagging_reference = selected`, `blep_bottom_bins = 20, 60, 140, 400`, `blep_charm_rate = gaussian:20%`, the transfer keys, `blep_cvsb_*`, the region omissions, `wprobe_raw_gn2_parents = 65x100, 100x65`.
* Test: extend `tests/test_canonical_configuration.py` to assert that the resolved ttbar block of `settings_combined.ini` equals that of the validation settings, apart from samples/target.
* Re-generate the configs with the existing generator; compare against the 2026-10-20 reference config with `config_tools/config_audit.py`.

### P0.2 Topology-specific AntiSF
* `Fit/src/config_tools/antisf_policy.py::antisf_coefficients` already accepts `sample_blocks`. Pass the per-topology sample inventory from `normfactor_renderer`/`sample_renderer` and emit one NormFactor per (flavour, topology, p_T).
* `effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc` gains a required `topology` argument. There is no default (hard failure, per AGENTS.md).
* Tests: a new `tests/test_antisf_topology.py` evaluates both expressions on random SF vectors and asserts per-topology Σ = 1 to 1e-12. Also check that the generated combined config contains no AntiSF whose `Samples` span both `Zll_*` and ttbar samples.
* Cost: ~1 day. Changes nothing at SF=1 Asimov; must change alt-MC combined closures.

### P0.3–P0.4 Z bundle and responses
* Postprocess route already documented in `Postprocess/MASTER_INPUTS.md`. The blocker is upstream: a FastFrames histogram pass booking `ZllCalibrationGN2NominalPtJointTruth` (and the reco joint for data) for MG, Sherpa, all Zll backgrounds and data, at native and common p_T edges.
* C×V/bCV65: move `2026-10-22-final-mcmc-closure/tools/zmods.py` logic into `Postprocess` as endpoint-template producers (one Up file per HistoFile; Down = nominal). Add `[zll] charm_cv_response = powheg_logit`, `[zll] bottom_cv65_response = <reference>` keys in `arguments_utils.py` (explicit, no defaults). Validate parent conservation after TREx pruning, using the endpoint-audit pattern from `2026-10-20-causal-integration/w/prepare_wb_bnf3_candidate.py`.

### P1.1 Reciprocal b category — exact implementation
* Input: the existing compact parent `Electron_basic_final_HyPER_BQualityDiagnostics{Reco,Truth}` has no SV mass or m_lb axis, so it **cannot** supply fit templates. The fit-level templates need a new compact parent `ElectronCalibrationReciprocalParent{,Truth}` with selection `Electron_pass_basic && mT && MET && pt && hyper && !Electron_pass_bhadtag_HyPER && Electron_pass_blep65tag_HyPER`. Axes: `jet_bHad_HyPER_SV_mass`, `jet_bHad_HyPER_pt`, `jet_bHad_HyPER_PCBT_rank`, `jet_bLep_HyPER_pt`, `max_W_HyPER_GN2_WP_rank` (A/X), `probe_HyPER_m_lb` (or the bHad analogue m_bjj), `jet_bHad_HyPER_fit_flavour`, `jet_bLep_HyPER_fit_flavour`. The `defineIndexedTag` helper (`TtbarSingleLeptonCalibrationFrame.cc:1545`) already provides the 65 tag on any index; add `Electron_pass_blep65tag_HyPER_NOSYS` the same way.
* Disjointness rule: bHad rank 6 → existing regions; bHad rank 1–5 ∧ bLep rank 6 → reciprocal; otherwise unused. Unit test on the compact parent: the sum over the union equals the `BQualityDiagnostics` total in those cells.
* Postprocess: one new projection family in `Postprocess/ttbar_projection.py` (`B_RECIPROCAL_PASSPCBT{90..70}` plus 100–90 split, per bHad p_T, A/X), registered in `Postprocess/configs/postprocess.yml`.
* Fit: new settings key `[ttbar] blep_reciprocal = true|false` (explicit). New regions `B_RECIPROCAL_*`. Samples carry R_f(s_had, p_had) on the bHad leg and SF_b(65, p_ℓ) on the bLep tag leg. In the reciprocal category, ν multiplies explicitly with the bLep 65 SF; in the current category bHad SF_6 stays absorbed into ν. **The parent ν_b must be shared**, attached to the same bLep-flavour class and p_T grouping. Any extra NF in the reciprocal category is not allowed. bHad-flavour non-b rate: one `Norm_bHad_nonb` per p_T group with the same priors as bLep c/l.
* Correlation: estimate C_bb = P(both 65)/(P(had 65)P(lep 65)) for true bb in each MC. If |C_bb−1| > 1% or it differs between generators by >0.5%, include it as a fixed template factor with a generator-envelope systematic.
* Evaluation: exact standalone ttbar Py8→Herwig and Py8→Sherpa (coherent direction) closures, BNF3 baseline versus +reciprocal, with the §13 metrics.
* Cost: FastFrames pass on the electron ttbar inputs (~1 condor day), Postprocess ~0.5 day, Fit ~1–2 days, fits ~1 h each.

### P1.2 W recovery Fisher test
* Re-merge `output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat` signal shards with the existing `postprocess_fullstat.yml` into a new explicit output root. Do not repair the dangling symlink in place.
* Extend `Postprocess/diagnostics/muon_tag_side_2_10/scan_tag_side.py` with a Fisher module. Cells are ordered W ranks × W p_T pair × (bLep rank, bHad rank) groups G0 = current T0, G1 = bHad 77–… fail, G2 = bLep 85 fail. Parameters: SFc (20), SFl (fixed from Z, ±Z σ), SFb, `Norm_W_*` per group, **θ_A** (global R1c log-odds, free).
* Metric: profiled σ(θ_A) and ρ(θ_A, SFc) for T0 versus T0∪G1∪G2. Pass if σ(θ_A) < 0.02 (half the generator spread 0.041/0.044) and max |ρ(θ_A, SFc)| < 0.5.
* Cost: ~1 day (no fits).

### P1.3 q/g vs AZT
* Inputs: `2026-10-20-causal-integration/light/results/QG_COMPOSITION_STANDARDISATION.csv`, `2026-10-19-causal-completion/qg/results/QG_EXCLUSIVE_PCBT_RESPONSE.csv`, `2026-10-22-architecture-audit/results/TRANSFER_TEMPLATE_from_*.csv`.
* Compute the q/g-predicted Z/ttbar transfer vector on the AZT coordinates and its cosine with v₁ in the C6 Fisher metric. ~0.5 day.

---

## 12. Compact experiment matrix

| ID | Pri | Hypothesis | Intervention | Baseline | New info | New params | Inputs | Reuse | Cheap pre-test | Exact? | Success | Failure means | Cost | Decision |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E0 | P0 | production = validated model | P0.1–P0.5 | — | — | 0 | existing | config generator | config equivalence vs 2026-10-20 | Asimov | Asimov closes to 1e-4, AntiSF Σ=1 | stop; debug | 3–5 d | MUST |
| E1 | P0 | combined is identifiable | all-SF combined Asimov + Fisher by topology | — | — | — | master bundle | roo_joint_exact_stress | — | yes | covQual 3, no bounds, info map | redesign priors | 1 d | MUST |
| E2 | P1 | one-sided tag discards b information | reciprocal L-shape | BNF3 | double-tag counting | 1–4 non-b NFs | new e parent | b_enh projection | §8.1a (done) | yes | ≥15% lower median σ(SFb) **or** ≥30% lower median \|bias\| on both generators, no SFc harm | b side information-saturated; stop b-pair | 3–4 d | HIGH VALUE |
| E3 | P1 | tag-state categories identify θ_A | Fisher on pre-tag μ parents | T0 | composition contrast | 2–3 group NFs + θ_A | shards (re-merge) | scan_tag_side | yes (it is the test) | only if pass | σ(θ_A)<0.02, \|ρ\|<0.5 | W1 is a generator systematic; stop W work | 1–2 d | CONDITIONAL |
| E4 | P1 | AZT direction is q/g | cosine test | AZT LOO | — | 0 | existing CSVs | — | yes | no | cos>0.8 | q/g minor systematic | 0.5 d | CONDITIONAL |
| E5 | P2 | final M2 closes coherently | E0+E1+(E2) + C6/C7-equivalent forward closures | AZBG product fits | — | — | — | — | — | yes | §15 gates | fallback M1 | 2 d | MUST |

---

## 13. Canonical evaluation protocol

For every candidate, one scorer, on one truth table:

* **Truth.** Direct per-flavour exclusive-PCBT efficiency ratio in the *same* probe population and p_T grid. ttbar Sherpa = SL Sherpa + fixed Py8 DL. Zll 65–0 exclusive. Errors from Sumw2.
* **Generator directions.** Forward Py8 model → {Herwig, corrected Sherpa} data for ttbar; MG/Sherpa-hybrid model → {Powheg, MG pure} for Z; coherent combined C6/C7-equivalents. Never score a closure on its own template source.
* **SF metrics.** Bias, independent pull (fit ⊕ truth), σ, by flavour; worst five coordinates; median σ ratio vs baseline. *A candidate whose pull gain comes with median σ ratio > 1.10 is error inflation.*
* **Fit health.** Status, Hesse, covQual, EDM, bound hits, Hessian condition number.
* **Identifiability.** SF correlation matrix; nuisance–SF max \|ρ\|; three weakest eigenvectors with flavour content; per-topology Fisher fraction for each SF.
* **Region GOF.** Poisson deviance per region family (b-enh A/X, W-probe, Z score, Z HIER3).
* **Mechanism.** Fitted versus source-predicted amplitude for every response NP; parent conservation after TREx.
* **Integrity.** Every Systematic covers all HistoFiles; Down==nominal where one-sided; AntiSF Σ=1 per topology.

---

## 14. Headline plots/tables (minimum)

1. Identifiability map: per-SF topology Fisher fractions and σ (heatmap flavour × interval × p_T).
2. Weak-eigenmode composition bar chart for the final combined fit.
3. E2: σ(SFb) and \|bias\| per coordinate, BNF3 vs +reciprocal, Herwig and Sherpa panels.
4. E3: (σ(θ_A), ρ(θ_A, SFc)) for T0 vs recovered categories.
5. Final closure scoreboard: independent pulls by topology × flavour for coherent stresses, with the worst cell annotated.
6. Generator-systematic vectors ΔSF (Herwig, Sherpa, Z yield, Z shape) with correlations.

---

## 15. Dependency graph

```text
P0.1 settings ─┐
P0.2 AntiSF ───┼─> E0 config equivalence ─> E1 combined Asimov + Fisher ─> E5 final M2 closure ─> P4 systematics/toys
P0.3 Z inputs ─┤                               ^                ^
P0.4 Z resp. ──┤                               |                |
P0.5 scorer ───┘                               |                |
E2 pre-test (done) ─> new e parent ─> exact ttbar E2 ──────────┘  (merge into E5 if pass)
shard re-merge ─> E3 Fisher ─(pass)─> exact W categories ─> E5
                          └(fail)─> W1 = generator systematic (stop)
E4 cosine ─> AZT prior/interpretation ─> E5
```

E2/E3/E4 pre-tests do not depend on P0. Their exact fits do (P0.1, P0.2).

---

## 16. Immediate execution sequence (next ~2 weeks)

1. **Day 1.** P0.1 settings reconciliation + equivalence test against the 2026-10-20 reference config.
2. **Day 1–2.** P0.2 topology-specific AntiSF + test. Quantify δ_T on the C6 product-fit truths to report how much earlier TREx-combined numbers moved.
3. **Day 2.** Read §8.1a; if the E2 pre-test passes, write the `ElectronCalibrationReciprocalParent` FastFrames block and submit (user-side condor).
4. **Day 2–3.** Re-merge the tag-side shards to a new explicit root; run E3 Fisher.
5. **Day 3.** E4 cosine.
6. **Day 3–6.** P0.3 decision on HIER3 (joint-parent FastFrames pass versus raw-GN2-only 65–0) and the negative W+jets parent; produce and publish the master release.
7. **Day 6–8.** P0.4 TREx-native C×V/bCV65 (re-derived on the hybrid); P0.5 scorer.
8. **Day 8–9.** E1 combined Asimov + Fisher map + eigenmodes.
9. **Day 9–12.** Exact E2 (if passed) standalone, then forward coherent closures of E5.
10. **Day 12–14.** Decision on final architecture; generator-refit vectors.

---

## 17. Decision gates

* **E0.** If the regenerated configs differ from the reference beyond the intended edits → stop and fix generation before any physics.
* **E1.** If covQual < 3 or any SF hits a bound → inspect weakest eigenmode. If it is SFl65 or tight-SFc, tighten the prior *only* with external justification; otherwise stop.
* **E2 (pre-test).** If B/A median σ(SFb) ≤ 0.85 **or** median \|bias\| falls ≥30% for both generators with no generator worsening → build the exact category. If gain < 5% and bias unchanged → the b side is information-saturated for PCBT observables; stop b-pair work; keep BNF3; b-generator differences become systematics.
* **E2 (exact).** Promote if the exact fit confirms ≥ half the pre-test gain, SFc unchanged within 0.2σ, no new bound or covQual loss.
* **E3.** If σ(θ_A) < 0.02 and max \|ρ(θ_A,SFc)\| < 0.5 → build exact W categories with θ_A as a data-constrained NP. Otherwise → declare W1 a generator systematic, stop all W-response work, keep `Norm_W_lcl`.
* **E4.** If cos > 0.8 → AZT direction = q/g logit migration, prior from generator spread. If cos < 0.5 → AZT keeps its LOO direction; q/g documented as a minor systematic.
* **E5.** Select M2 per the architecture-audit gates (independent RMS ≤ 1.3 for every topology × flavour excluding at most one documented cell; median σ ratio ≤ 1.05; θ̂ within 2σ_prior). Otherwise M1 plus envelope.

---

## 18. Final recommended fit architecture (current best, with uncertainty)

* **SFs:** one shared SF_{b,c,l} vector on 20–40/40–60/60–140/140–400 with **topology-specific AntiSF** complements.
* **ttbar b:** BNF3 + m_lb + A90/X90 (AX0) + CvsB-A90 + bLep c(20%)/l(free) rates; **+ reciprocal L-shape if E2 passes** (likely, but unproven at exact level).
* **ttbar W:** ordered pair, `Norm_W_lcl/lb/bl` per cell, raw-GN2 65×100/100×65. No W response NP. Herwig and corrected Sherpa as correlated refit envelopes.
* **Zll:** MG parents/ε/Sumw2 × Sherpa conditional shapes; CvsLight 0.90; 65–0 child (HIER3 if inputs exist); one C×V; one bCV65 re-derived on the hybrid; log SFl65 ~ N(0, 0.2).
* **Transfer:** one AZT c/l mode as a constrained NP or envelope (E4 decides its interpretation).
* **Reference coherence:** central data fit uses Py8-showered parents in both topologies (Powheg+Py8 ttbar, MG+Py8 Z), as the hybrid ownership already intends.

Confidence: high for the structure; medium that it passes E5 without AZT; unknown for the reciprocal gain at exact level.

---

## 19. What to stop doing

* Producing new standalone closure numbers before P0.1/P0.2: they score a model the production path does not build.
* Oracle-conditioned standalone fits (fixed SFb/SFc in Z, fixed SFl in ttbar) as evidence for final choices.
* Scoring generator-incoherent combined stresses as closure failures.
* Searching for a W response NP. The direction is known (A); the missing piece is data information, or acceptance that it is a systematic.
* RooFit-native-only physics modes that the production generator cannot reproduce.
* New campaign directories that duplicate workspace-patch variants (`2026-10-20…/z/` has five).
* Using RMS without the worst-cell list and the σ ratio.

---

## 20. Likely scientific story

Only **Story C** is supported now, and it is conditional on E1/E5:

> A two-topology simultaneous PCBT calibration is identifiable once the generator reference is coherent and complements are topology-specific. Zll light information removes the ttbar c/light degeneracy. The residual W/charm generator dependence is a single physical but data-unidentified c-retention direction, propagated as a modelling uncertainty rather than fitted away.

**Story A** (pair-state information) becomes part of it if E2 passes exactly. It is a methodology section, not a separate result. **Story B** (q/g) is not supported beyond a minor contribution.

---

## Reproduction of the new study

```bash
cd /home/leet/FF/sim_cali_test/Fit && source setup.sh
A=2026-10-31-research-audit
D=/data/leet/FFTutorial/sim_cali_postprocess_1_10/all
OUT=/data/leet/FF/campaign_outputs/research_audit_31_10/bpair   # or any scratch dir
for s in ttbar_nonallhad_run3 ttbar_nonallhad_Herwig_run3 ttbar_nonallhad_Sherpa_run3 \
         single_top_run3 W_jets_Sherpa_run3 Z_jets_Sherpa_run3 diboson_run3; do
  timeout 3000 python3 $A/tools/project_bpair.py $D/$s.root truth $OUT/$s.truth.npz
done
python3 $A/tools/analyse_bpair.py $OUT > $A/results/BPAIR_PRETEST.txt
```
