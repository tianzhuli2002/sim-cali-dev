# Simultaneous-calibration architecture audit, 22 October 2026

Continuation of `2026-10-20-causal-integration/`. Nothing in earlier campaigns or
`reference/current/` was changed except three additive options in
`2026-10-20-causal-integration/combined/roo_joint_exact_stress.py` (scenarios C6/C7,
architectures AZT and AZSL; the original A0/AZ/AZS/... paths are untouched).
Use `results/PRODUCT_FIT_SCORES_*.csv` for scores. The runner's own per-fit
`*_SF_SUMMARY.csv` omits ttbar SFl for Sherpa truth and, for AZT, scores the
shared μ rather than the effective Zll SF μ·exp(θv).
All new exact fits are under `coherent/`; run index:
`results/EXACT_RUN_INDEX_2026_10_22.csv`. Every new fit has status/Hesse/covQual 0/0/3.

Evidence classes: `EXACT` (RooFit product NLL), `TRUTH` (direct generator
efficiency ratios, Sumw2 errors), `ARITHMETIC` (BLUE/eigen calculations on the
above). Direct-truth errors are combined independently; fit–truth covariance is
not available.

---

## 1. Executive assessment

**The main blocker was the definition of the target, not the likelihood.**

1. **The C1–C5 combined stresses are generator-incoherent.** In each one, one
   topology's data equal its model exactly and the other topology's data come from
   a different generator. The direct truth targets of the shared SF then differ by
   construction. In C3 the truth gap is χ²=2323/20 for light and 548/20 for charm,
   in MC-stat units. The shared-SF fit can only return their inverse-variance
   average. Across all 80 C3/C5 c,l coordinates, the BLUE average of the
   topology-only measurements predicts the observed shared-fit ttbar pulls with
   correlation 0.987–0.999 and slope 0.94–1.17. SFl: predicted RMS 6.77, observed
   6.86. **The "transfer of residual tension into shared SFs" is therefore the truth gap
   itself, not a model defect.**

2. **Under a coherent generator swap the fully shared architecture nearly closes.**
   C6/C7 use Sherpa models and Py8-showered data in *both* topologies. With only
   the existing C×V mode (AZ): ttbar SFl RMS 6.86→**1.59/1.54** and ttbar SFc
   3.93→**1.62/1.94** (independent-error RMS, C3→C6/C7). One cell,
   `SFc_pcbt65_60_140`, carries 20% of the C6 χ².

3. **The real-data production configuration is incoherent.** It uses ttbar nominal
   `ttbar_nonallhad` (Powheg+Py8) and Zll nominal `Zll_Z_jets_Sherpa`
   (`settings/fullstat_run3/*`). A shared data/MC SF then mixes N/Py8 with
   N/Sherpa. For any single "nature", the Z/ttbar SF ratio is about the Z MC/MC ratio:
   light ≈0.89 at 90–85, 60–140 GeV, and charm +4–6%. **C3/C5 are exactly the
   pseudo-experiment of the production configuration under a Py8-like nature.**
   Before any shared fit, the SFs must refer to one generator, using MC/MC or a
   common-shower nominal. This is standard CDI practice and is currently missing here.

4. **The nominal Hesse failure of topology-local SFl is physical and fully
   identified.** ttbar alone does not measure light SFs in tight intervals. Its own
   σ(SFl) is 0.5–1.9 at pcbt70/65 (C3/AZS), and those coordinates run to the 0.5
   range bound in C3 (5 cells) and C5 (7 cells). Making only the loose intervals
   (90/85/77) local (AZSL) gives 0/0/3 at both C0 and C2, where AZS failed.
   The earlier conditional profiles probed a Z-local direction that is well
   constrained, not the flat ttbar-only directions.

5. **Coherent topology transfer exists, is small, low-dimensional and mixed c/l.**
   It is concentrated in loose low-pT light (90–85 and 85–77, 20–60 GeV: −4 to −8%,
   z≈3–4) plus 77 low-pT charm. Charm transfer elsewhere is consistent with zero.
   One prior-constrained mode, built leave-one-generator-out (AZT), improves C6/C7
   ttbar SFl to 1.17/1.22 and SFc to 1.30/1.60. It gives θ=0.69±0.20 and 1.47±0.25
   against an N(0,1) prior, passes C0 covariance and costs a median SF error ratio
   of 1.005. The largest single inflation is ×2.84, on `SFl_pcbt90_40_60`.

6. **Each standalone reference is oracle-conditioned.** Standalone ttbar fixes all
   20 SFl at Py8/Sherpa truth. Standalone Zll fixes all 20 SFb and 20 SFc at the
   Powheg (or MG) truth. The headline Zll result "Powheg RMS_l 2.878→0.462" therefore
   assumes the exact Powheg charm tagging efficiency. Only the combined fit is
   oracle-free.

**Deepest remaining problem:** the simultaneous calibration is really
*cross-topology background calibration*. ttbar supplies SFb/SFc, which Zll needs for
its heavy-flavour background. Zll supplies SFl, which ttbar needs for its W-probe
light background. Its validity depends on one physical assumption: that data/MC
for W-daughter jets equals data/MC for Z+jets jets of the same flavour, pT and PCBT
interval. Generator pseudo-data can test only the *coherent* version of this
assumption. A process-dependent mismodelling (the incoherent scenario) cannot be
constrained by the data. It must be an external choice: an uncertainty model, or a
refit envelope.

## 2. Verified project state

| Item | State |
|---|---|
| Branch / base | `refactor/p2-full-architecture` at `fcfc009`; 59 modified tracked files and all October campaign directories untracked. No resets or cleans were done. |
| W-B exact TREx jobs (`causal_integration_20_10/tt_hw_bnf3_wb{,_noprune,_unpruned}`, `tt_hw_bnf3_r1c_wb`) | **Dead, not running.** No `Fits/*.root`; last write 2026-10-20 16:38. No result exists. Not relaunched: portability already rejects a universal W mode. |
| Canonical product fits | 25 exact rows in `2026-10-20-causal-integration/combined/EXACT_PRODUCT_RUN_INDEX.csv`, re-scored with one truth source in `results/PRODUCT_FIT_SCORES_*.csv`. |
| Invalid rows | First-pass C1/C4 (wrong PDF/data route) are isolated in `*_INVALIDATED_DATA_ROUTE.csv`; their PDF/data routing in `run_point` was checked and is correct for the corrected rows. `tt_hw_sv` remains invalid. |
| Truth sources | ttbar b,c: `2026-10-16…/TTBAR_GENERATOR_TRUTH.csv` (corrected Sherpa SL + fixed PPDL). ttbar l: `light_topology_u0_gn2flip*/tagger_process_sf_points.csv`, W probe — **full Sherpa nonallhad, not the SL/PPDL-corrected split** (caveat). Zll: `2026-10-18…/ZLL_DIRECT_TRUTH_CROSSCHECK.csv`. |
| Systematics in models | **None** in the ttbar reference config. Zll has only `Zll_CharmCV_PowhegLogit`. No broad generator systematic exists yet, so there is no double counting yet, and there is no production systematic model either. |
| Truth-definition caveat | The Zll light pcbt65 truth uses the 70+65 union while the NormFactor acts on 65–0 samples only (unitarity coefficient 0.000235 = 65–0). This affects one coordinate per pT bin with tiny weight. |
| Duplicated implementations | `2026-10-20…/z/` has five near-identical workspace clone/patch variants (`*_root636*`, `*_root637_copy*`, `*_rate_linear*`). Only `exact_*_rate_linear_root637_copy2` feeds the product fits. The others are build history; archive after the next model decision. |

Concept → code → product map for the decision chain:

| Concept | Script | Inputs | Output |
|---|---|---|---|
| Truth compatibility (T0) | `t0/truth_compatibility.py` | the three truth tables + `COMBINED_STRESS_MATRIX.csv` | `results/T0_*.csv` |
| BLUE prediction | `t0/blue_prediction.py` | `COMBINED_STRESS_MATRIX.csv` (AZ, AZS, AZCS) | `results/T0_BLUE_SHARED_PREDICTION.csv` |
| Exact product fits | `2026-10-20…/combined/roo_joint_exact_stress.py` | `tt_sh_bnf3`, `tt_hw_bnf3`, exact Z `*_rate_linear_root637_copy2` workspaces | `coherent/*/` RooFitResults |
| Uniform scoring | `t0/score_product_fits.py` | RooFitResults + T0 truth loaders | `results/PRODUCT_FIT_SCORES_*.csv` |
| Transfer rank / LOO | `t0/transfer_rank.py`, `t0/build_transfer_templates.py` | truth tables, C6 errors | `results/M0_TRANSFER_RANK_SUMMARY.csv`, `results/TRANSFER_TEMPLATE_from_*.csv` |
| Plots | `plots/make_audit_plots.py` | results CSVs | `plots/*.png` |

## 3. Critique of the existing interpretation

| Claim (20 Oct) | Verdict | Reason |
|---|---|---|
| Exact C×V mode fixes the Powheg Z auxiliary-response problem | **Strong, with a caveat** | Exact, parent-preserving, portable to MG (C7/AZ α=−0.14±0.10; C6 α=0.69±0.10). But the standalone closure assumed oracle SFb/SFc. |
| Shared SFs fail generator stress, so residual model tension moves into SFs | **Wrong as stated** | The C3/C5 failure equals the BLUE average of incompatible truths (corr 0.999, slope 1.01). There is no residual model tension to explain. |
| Need parent-rate + C×V (N1) / charm-efficiency transfer (AZE) | **Unsupported** | The Z charm parent-rate gap is the incoherent stress. Under a coherent swap, ttbar and Z charm Py8/Sherpa ratios agree (90/85: \|z\|<1.5), and shared SFc carries them. C6/AZ Z SFc is 1.22 without AZE, excluding one cell. |
| Fully free local SFl is not approved because of conditioning | **Right decision, wrong diagnosis** | It is non-identifiability of ttbar tight-interval light (σ 0.5–1.9), not numerical conditioning. |
| Conditional profiles show local directions are not flat | **Correct but irrelevant** | They probed `Zll_SFl_pcbt65_20_40`, which Z measures well. |
| \|ρ(θ_L,SF_l)\|=0.962 makes L1 non-identifiable | **Overly strong** | This structure is generic: Z measures μ·e^{θv} precisely and ttbar measures μ, so θ inherits ttbar's error and correlates with μ. AZT shows the same (0.93) with a healthy fit. For an externally constrained systematic this is propagation, not failure. |
| W universal nuisance rejected (Sherpa non-portability) | **Strong** | Unchanged. |
| q/g subdominant; no SFq/SFg | **Plausible** | Unchanged. The low-pT loose light transfer is the natural place where q/g could act (P4). |
| SFb transfer "not certified" | **Plausible** | Z b truths are ME-dependent: Powheg vs MG χ²=144/20 within Zll. That is a Z b-production issue, not a BNF3 issue. |
| Pull RMS summaries | **Partly misleading** | One Z-driven cell, `SFc_pcbt65_60_140`, fits 1.26–1.36 whenever the Z data are Py8 (truths 0.92–1.08) and dominates charm RMS. Excluding it: C6 ttbar SFc 1.62→1.10, Z SFc 1.65→1.22. |

## 4. Literature and novelty map

Literature is from prior knowledge; it was not re-checked online in this session.

* **Standard practice.**
  * ATLAS calibrates b in ttbar (PDF/likelihood), c in ttbar W→cs (single lepton) and
    light with Z+jets (negative-tag / flipped tagger). Each calibration fixes or
    constrains the other flavours from the others, i.e. the "oracle" structure found
    here.
  * CMS calibrates c-tagger shapes *simultaneously* in W+c, DY+jets and semileptonic
    ttbar selections (the 2022 charm-calibration method). Multi-topology
    simultaneous flavour calibration therefore has prior art.
  * Generator dependence of tagging efficiencies is handled with MC/MC scale factors
    relative to a reference shower (Powheg+Py8 in CDI). Shower/hadronisation
    uncertainties are handled as alternative-sample (two-point) refits.
  * CDI already reduces SF covariances to eigenvector NPs.
* **Template machinery.** HistFactory interpolation/morphing and Gaussian-constrained
  shape NPs are standard; probability-preserving (parent-sum-conserving) shape NPs
  are uncommon.
* **Two-point systematics.** The critique of two-point generator comparisons, and
  parametrised theory NPs (e.g. Tackmann's theory-nuisance-parameter programme), are
  directly relevant to replacing "Powheg vs Sherpa" with a constrained, interpretable
  mode.
* **Partial pooling.** Hierarchical models with a contrast prior are standard in
  statistics. In HEP the analogue is the BLUE/correlation-assumption literature
  (Lyons–Gibaut–Clifford, Valassi) and "uncorrelated vs correlated" scheme choices
  in combinations.
* **Heavy-hadron species and SV response.** Charm-hadron fractions (D⁺/D⁰/Ds/Λc;
  baryon enhancement in pp versus e⁺e⁻-tuned Pythia/Herwig) change lifetime and
  multiplicity, hence SV reconstructability at fixed flavour label. This is a
  physical candidate for the Z charm C×V response.

**What is new here:**
1. Separating coherent from incoherent generator stresses as a diagnostic of SF
   universality, and the BLUE identity showing that incoherent stresses can only test
   the truth gap.
2. The identifiability map of which topology measures which flavour/interval, and the
   resulting cross-topology background-calibration interpretation.
3. A parent-preserving auxiliary-response NP.
4. A leave-one-generator-out low-rank transfer prior.

Items 1, 3 and 4 are plausible material for an ATLAS PUB/internal methodology note.
The product-NLL machinery itself is implementation.

## 5. Refined research questions

* **Q1 (reference).** Which single generator reference defines the shared SF, and how
  are the other topology's MC efficiencies mapped onto it (MC/MC, or a Py8-showered
  nominal Zll)?
* **Q2 (coherent universality).** With a coherent reference, does a shared SF set plus
  C×V plus at most one constrained transfer mode close C6/C7-type stresses, with
  healthy covariance?
* **Q3 (process-dependent residual).** How large an incoherent, process-dependent
  modelling uncertainty is assigned, and is it a refit envelope or a constrained NP?
* **Q4 (residual cells).** What drives the Z-driven `SFc_pcbt65_60_140` bias (HIER3
  65–0 charm template)?

## 6. Competing hypotheses and verdicts

| Question | H | Alternative | Test done | Verdict |
|---|---|---|---|---|
| Shared detector SF vs topology transfer | Shared SF holds; differences are generator-incoherence | Genuine per-topology data/MC | T0 coherent vs incoherent; C6/C7 exact | Coherent gap is ~40× smaller in χ² for light (60 vs 2323). Shared SF is nearly sufficient; a small low-pT loose light transfer remains. |
| Parent-rate vs C×V | Z SFl bias needs a parent-rate mode on top of C×V | C×V suffices once SFc is right | C6 vs C3/AZE | The parent-rate need came from the incoherent stress. Under coherence, C×V plus shared SFc suffices, except one HIER3 cell. |
| Low-rank vs high-dimensional | One mode | Many independent local SFs | Noise-subtracted eigen (2 generators), AZT exact | One mode carries 96–98% (weak evidence with two generators). It is 82% light / 18% charm, i.e. mixed. AZT improves closure. |
| Degeneracy vs conditioning | Physical non-identifiability | Numerical conditioning | ttbar-only errors, AZSL exact | Physical: ttbar has no tight-interval light information. AZSL passes Hesse. |

## 7. Prioritised roadmap

**P0**
* **MUST DO: decide the SF generator reference** (physics decision, Q1). Recommended:
  Powheg+Py8 (CDI convention). Then either (a) map the Zll Sherpa model's flavour-pass
  efficiencies to Py8 with a per-(f, pT, PCBT) MC/MC factor from the existing
  `ZLL_DIRECT_TRUTH_CROSSCHECK` efficiencies (Powheg+Py8 or MG+Py8), or (b) use a
  Py8-showered Zll sample as nominal. Option (a) keeps the validated Sherpa templates
  and the exact C×V mode. It then needs the C×V re-derived as Sherpa-vs-Py8 around the
  new reference: same builder, opposite reference.
* **MUST DO: the Z HIER3 65–0 charm cell.** Use the existing linear projector
  (`2026-10-20…/tools/linear_projection.py`) on the Powheg exact Z workspace. Free
  `SFc_pcbt65_60_140` (and neighbours) against Powheg `obsData` to find which HIER3
  child drives +0.3, and check whether the C×V parent for (c, 65, 60–140) is
  materialised after TREx processing.
* **MUST DO: make the canonical evaluation oracle-free** (§10). Report the standalone
  numbers as "conditional on oracle non-POI SFs".
* **DONE:** W-B job status; T0; route audit; coherent C6/C7; transfer AZT; AZSL mechanism.

**P1**
* **HIGH VALUE: transfer prior width.** Replace the ad-hoc "Wiener template, N(0,1)"
  with τ estimated from the generator ensemble. Report coverage of C6/C7 for template
  sources {Pw, MG, mean} (6 exact fits, ~6 min each).
* **HIGH VALUE: decide the reported quantity.** Choose a ttbar-referenced, Z-referenced
  or symmetric common μ with transfer uncertainty ±|v|σ_θ propagated. This is
  reporting, not new physics.
* **CONDITIONAL:** a full Schur-complement eigen-analysis (N3). Only needed if a
  local-loose (AZSL) variant is ever preferred over AZT. The mechanism is already
  established.

**P2**
* **HIGH VALUE:** a process-dependent (incoherent) modelling uncertainty, evaluated as
  an **alternative-model refit envelope** using the existing C3/C5 fits: shared-SF
  shift in AZT. It should not be a floated NP, because the data cannot constrain it.
* **CONDITIONAL:** a second transfer mode, only if a third coherent generator pair
  shows a residual orthogonal to v₁.

**P3: exact validation of the survivor** (M2 below) at C0, C6, C7 under the chosen
reference, then the Herwig ttbar stress paired with its closest coherent Z
alternative. Note that no Herwig Zll exists, so C1/C4 remain incoherent-coverage tests.

**P4: PARK.** Mechanism of the loose low-pT light transfer (q/g first: it is the
obvious candidate and tables exist). Charm-hadron species for C×V. Only after P0–P2.

**P5:** SFb transfer. The Zll b truths are ME-dependent (Powheg vs MG χ² 144/20), so
treat Zll b as a background with a b-transfer prior from the same ensemble. BNF3 stays
frozen.

**P6:** native combined TREx configuration, full systematics, data.

**DROP:** AZS/AZC/AZCS (free local SFs); AZE and a new "parent-rate" mode (N1);
AZL; free1c/R1c as candidates (keep as diagnostics); a W-B relaunch; any further C×V
modes; stop-list items unchanged.

## 8. Implementation plan

Repository: `/home/leet/FF/sim_cali_test`, `refactor/p2-full-architecture`, local
tree. All new campaign code goes in `Fit/2026-10-22-architecture-audit/`.

**P0-a: Py8-referenced Zll MC/MC (option a)**
* Reuse: `t0/truth_compatibility.load_z` (efficiencies and errors);
  `2026-10-20…/z/prepare_charm_cv_powheg_logit.py` and
  `clone_charm_cv_workspace_fullfile.py` (workspace cloning that already passed the
  endpoint/parent audits).
* Math: for each Zll flavour-pass sample (f, pT, PCBT interval j), multiply the
  template by r_fj = ε_Py8(j|f,pT)/ε_Sh(j|f,pT) and renormalise the complement so that
  Σ_j ε is preserved. This is the same unitarity bookkeeping as the existing
  `Expression:` complement.
* Config: a new Zll settings variant with an explicit `mcmc_reference = PowhegPy8`
  table path. Fail if any (f, pT, j) is missing or non-finite.
* Validation: per-parent sum closure after TREx (as for C×V); C0 Asimov SF=1;
  C6-equivalent (data Sherpa in both, models Py8 in both) needs a ttbar workspace with
  Py8 model and Sherpa data. Build it from the `tt_sh_bnf3` config by swapping
  nominal/alternative (~1 TREx job).
* Cost: medium (one ttbar and one Zll TREx workspace).
* Gate: ttbar SFl/SFc independent RMS ≤1.3 and Z SFl ≤1.1 in the coherent stress, with
  healthy C0.

**P0-b: HIER3 cell**
* `LinearFit(workspace=<Powheg exact Z>, fit=<its RooFitResult>)`; profile with
  `SFc_pcbt65_60_140` released.
* Inspect the TREx histogram for the C×V systematic in the
  `Zll_HIER3_RAW_*_60_140` regions.
* Cost: very low. Gate: identify the child region whose residual moves the cell; if it
  is outside C×V support, extend the existing C×V parent definition rather than adding
  a new mode.

**P1: τ and coverage**
* Extend `t0/build_transfer_templates.py` with `--source mean`.
* Run `roo_joint_exact_stress.py --scenarios C6,C7,C0 --architectures AZT --transfer-template …`
  for each source.
* Report θ̂/σ_prior, pulls with the prior propagated, and error ratios against C0/A0.

## 9. Compact experiment matrix

| ID | Hypothesis | Alternative | Intervention | Metric | Gate | Cost | Status |
|---|---|---|---|---|---|---|---|
| T0 | ttbar/Z truth targets compatible | incompatible | truth χ² | χ²/ndf, \|z\| | coherent vs incoherent | ~0 | **done**: incoherent incompatible (χ² 2323/20 l); coherent mild (60/20 l, 28/20 c) |
| T0b | shared failure = truth gap | extra model defect | BLUE | slope/corr | slope≈1 | ~0 | **done**: 1.01 / 0.999 |
| F0 | shared SF + C×V closes coherent stress | needs transfer | C6/C7 AZ | indep RMS | ≤1.3 | low | **done**: TT l 1.59/1.54, c 1.62/1.94; one cell dominates |
| M1 | one LOO transfer mode generalises | not portable | C6/C7 AZT | RMS, θ̂ | improves, θ̂ within prior | low | **done**: improves; θ̂ 0.69, 1.47 |
| C0g | AZT nominal covariance healthy | ill-conditioned | C0 AZT | covQual, inflation | 3, median ≈1 | low | **done**: 3; median 1.005, max 2.84 |
| H0 | local-SF Hesse failure = ttbar tight light | conditioning | C0/C2 AZSL | Hesse | pass | low | **done**: pass |
| R0 | Py8 reference removes production incoherence | — | P0-a | coherent-stress RMS | ≤1.3 | medium | **next** |
| X0 | HIER3 cell source | genuine charm transfer | projector | localisation | identified | very low | **next** |
| W0 | coverage of incoherent scenarios | — | refit envelope C3/C5 | shift/σ | documented | ~0 | P2 |
| B0 | shared SFb | Z b transfer | same as T0 for b | χ² | — | low | P5 |

## 10. Canonical evaluation protocol

Every candidate is run and reported identically:
1. **Correctness:** endpoint completeness in every HistoFile; Down=Nominal where
   intended; parent/efficiency preservation *after* TREx; no range-limit parameters
   (`n_at_limit` in `score_product_fits.py`).
2. **Oracle-free:** all 60 SFs float in the combined fit; standalone numbers are
   labelled oracle-conditioned.
3. **Nominal:** C0 Asimov closure, covQual 3, SF error ratios against A0 (median, max,
   worst coordinate).
4. **Coherent closure gate:** C6, C7 (and the Py8-referenced equivalents after P0-a).
   Score with `t0/score_product_fits.py`: fit-only and independent RMS per (topology,
   flavour), worst cell, and RMS excluding the single worst cell.
5. **Portability:** templates are never scored on their source generator (LOO).
6. **Incoherent coverage:** C1–C5 are reported as coverage/systematic-size tests,
   **not** closure gates. Report the shared-SF shift relative to the assigned
   process-dependent uncertainty.
7. **Nuisances:** value ± error against prior, max \|ρ\| with SFs, and their class
   (data-constrained control vs external systematic).

## 11. Headline plots

* `plots/blue_prediction_c3_c5.png`: incoherent shared-fit pulls equal the truth-gap BLUE.
* `plots/truth_gap_coherent_vs_incoherent.png`: the truth gap per coordinate.
* `plots/scoreboard_coherent.png`: exact closure, incoherent vs coherent, with and without AZT.

No further plot campaign is needed for the next decision.

## 12. Dependency graph

```
Q1 reference decision ──> P0-a MC/MC or Py8 Zll ──> Py8-referenced C0/C6/C7 ──> P1 τ/coverage ──> P3 exact matrix ──> P6
P0-b HIER3 cell (independent, before P3)
P2 incoherent envelope (needs P1 survivor)    P5 SFb transfer (after P3)    P4 mechanisms (parked)
```

## 13. Immediate execution sequence

```bash
cd /home/leet/FF/sim_cali_test/Fit && source setup.sh
# reproduce this audit's tables (seconds)
python 2026-10-22-architecture-audit/t0/truth_compatibility.py
python 2026-10-22-architecture-audit/t0/blue_prediction.py
(cd 2026-10-22-architecture-audit/t0 && python transfer_rank.py && python build_transfer_templates.py)
# exact fits (≈6 min each, ≤3 in parallel on the login node)
python 2026-10-20-causal-integration/combined/roo_joint_exact_stress.py --scenarios C6,C7 --architectures AZ \
  --output-dir 2026-10-22-architecture-audit/coherent/<new_dir>
python 2026-10-20-causal-integration/combined/roo_joint_exact_stress.py --scenarios C6 --architectures AZT \
  --transfer-template 2026-10-22-architecture-audit/results/TRANSFER_TEMPLATE_from_madgraph.csv \
  --output-dir 2026-10-22-architecture-audit/coherent/<new_dir>
python 2026-10-22-architecture-audit/t0/score_product_fits.py <RooFitResult.root> ...
MPLCONFIGDIR=/tmp/matplotlib python 2026-10-22-architecture-audit/plots/make_audit_plots.py
```

Next session:
1. Take the Q1 decision.
2. P0-b projector on the HIER3 cell.
3. Build the P0-a MC/MC Zll variant and the swapped ttbar workspace.
4. Run C0/C6/C7 under the new reference with AZ and AZT.

## 14. Final model options, ranked by evidence

1. **M2: shared μ (coherent reference) + exact C×V + one constrained c/l transfer
   mode (external systematic) + refit envelope for process dependence.**
   * Best evidence: C6/C7 closure, healthy C0, small price.
   * Open: the reference must be made coherent in production, and τ must be justified.
2. **M1: shared μ + C×V only.** Nearly as good. It fails mainly on loose low-pT light
   (ttbar SFl 1.6) and one HIER3 cell. It is the fallback if the transfer prior cannot
   be justified, with the transfer then moved into the envelope.
3. **M3: partial pooling, local loose SFl with a contrast prior (AZSL + prior).**
   Equivalent to M2 in spirit but with 12 contrast parameters instead of 1. It is
   identifiable only where ttbar has information (pcbt90 20–40 at 2%, others 5–40%).
   It is unnecessary unless M2's single mode fails a third generator.
4. **M0: fully shared SFs in the current incoherent production reference.** It cannot
   work (C3/C5 = production under a Py8 nature).
5. **M4: topology-local SFs (AZS/AZCS).** Not identifiable: ttbar has no tight light,
   and Zll c and l are degenerate (ρ 0.996).

## 15. Decision gates

* **Select M2** if, under the chosen coherent reference:
  * C6/C7-equivalent independent RMS ≤1.3 for every (topology, flavour), excluding at
    most one documented cell;
  * C0 covQual 3 with median SF error ratio ≤1.05;
  * θ̂ within 2σ_prior for both LOO sources;
  * C×V remains parent-preserving after TREx.
* **Fall back to M1** if θ̂ falls outside the prior for either LOO source, or if τ cannot
  be derived from the ensemble.
* **Revisit M3** only if a third coherent generator shows a residual orthogonal to v₁
  that exceeds 2σ_fit RMS.
* **Reject any candidate** with parameters at range limits, oracle-fixed non-POI SFs, or
  a closure claim scored on its own template source.

## 16. Likely paper story

* **Headline:** in simultaneous multi-topology flavour calibration, SF universality is
  testable only against generator-coherent pseudo-data. Once the reference is coherent,
  shared detector SFs plus one parent-preserving auxiliary-response NP and one
  constrained topology-transfer mode close, with healthy covariance. Topology-local
  SFs are not identifiable.
* **Main figures:**
  * the coherent vs incoherent truth gap;
  * the BLUE identity;
  * the exact scoreboard;
  * the identifiability map (topology-only σ per flavour × interval);
  * C×V closure.
* **Supporting studies:** W→c generator non-portability (free1c/R1c/W-B diagnostics);
  q/g counterfactual (8–15%); C×V exactness audits.
* **Appendix:** product-NLL validation, oracle-conditioning of standalone references,
  endpoint/pruning lessons (`tt_hw_sv`).
* **Separate projects:** charm-hadron-species origin of C×V; Zll b-production generator
  dependence.
