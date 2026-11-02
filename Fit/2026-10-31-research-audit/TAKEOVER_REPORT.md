# Takeover evidence report — 31 October 2026

**Status: partial P0 repair validated; research programme externally input-blocked,
not complete. No final simultaneous result or data fit is claimed.**

## 1. Scientific objective interpreted

Measure shared exclusive PCBT pass-SFs for b/c/light using bLep, ordered W pairs
and Z leading jets, separating tagging response from parent rates and conditional
shape modelling. The 100–90 response is population dependent, derived by
probability conservation. No continuous calibration, ML model, new composition
freedom or generator-specific central tuning was introduced.

## 2. Repository/input state actually verified

VERIFIED branch `refactor/p2-full-architecture`, HEAD
`fcfc009defc73df2b805d4967b76243665acec38`. Initial extensive changes are recorded
in `results/TAKEOVER_GIT_STATE.txt` and preserved. No commit, reset or cleanup.
The root README, Fit README, full RESEARCH_PROGRAMME.md and installed FTAG skill
were read. `/data/leet/FF/sim_cali_inputs/master` does not exist.

The initial audit directory contained only RESEARCH_PROGRAMME.md. Its claimed
`tools/project_bpair.py`, `tools/analyse_bpair.py`, `results/BPAIR_PRETEST.txt`
and `/data/leet/FF/campaign_outputs/research_audit_31_10` were absent. A broader
search did not recover them. Claimed reciprocal completion is UNVERIFIED.

Live Z metadata confirms no joint parent in the current Sherpa, MG, background
or data source files checked (`results/Z_INPUT_AUDIT.json`). Archived HIER3 split
children do exist, but their availability is not proof of compact-source provenance.

## 3. Exact current likelihood, and what is not final

No exact **final intended combined likelihood** has been constructed. The new
successfully generated ttbar reference is the model in
`generated_ttbar/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sl_WAnti90/model.json`, with its
exact config under `generated_ttbar/configs/`. It has 456 regions, 4,332 sample
blocks, 221 NormFactors, zero systematic blocks; generation validated 18,696
ROOT histogram references. This is generation/input validation, not minimisation.

For response population d in {bLep, ordered W1, ordered W2, Z},

    R(d,f,s,k) = SF(f,s,k), s = 90,85,77,70,65
    R(d,f,100,k) = [1 - sum_s epsilon(d,f,s,k) SF(f,s,k)] / epsilon(d,f,100,k).

The fitted pass-SF variable names remain shared. bLep retains the explicit
accepted **selected A90 tagging reference**; no silent change to the parent
reference or A/X scientific convention was made. Conservation demonstrated for
that bLep vector is not a separate proof of probability conservation for the
X90 conditional population or for the full correlated W joint distribution.

Electron means are sums of exact templates times BNF3 bottom rates, per-pT charm
rates with 20% Gaussian constraints, per-pT free light rates, PCBT response and
the existing AX0 odds weights. m_lb and A90 CvsB(0.70) children remain. W means
are exact ordered pair templates times the two corresponding response factors;
ll/lc/cl share one per-pT-pair parent rate, lb and bl have separate rates;
other pairs retain their existing fixed-rate policy. Raw-GN2 children are only
65x100 and 100x65. Double-fail W samples receive W1 AntiSF × W2 AntiSF; identical
pass-SF factors still use a square. No event replication was introduced.

The intended Z central mean remains MG parent yields × Sherpa conditional
shape × Z flavour rate × shared tagging response. Production still lacks
validated C×V/bCV65 endpoints and the intended logarithmic SFl65 constraint.
The current maintained INI constraint remains Gaussian **on SF**, not log SF.
It must not be described as the final AZBG likelihood.

## 4. Validity bugs found/fixed

VERIFIED and repaired:

- Canonical ttbar, combined and combined-alt `[ttbar]` sections now match the
  accepted Herwig-validation BNF3+AX0 section exactly. The new regression checks
  raw choices and resolved bLep/W rate and score models.
- Generation no longer pools bLep/W1/W2/Z AntiSF coefficients. A required explicit
  population reader resolves exact sources and each ordered W-role marginal.
- In corrected-Sherpa generation, AntiSF now reads the explicit calibrated SL
  owner, excluding fixed DL events that receive no SF. This additional defect
  follows directly from `source_model.apply_source_roles` and is unit tested.
- Z response coefficients use MG yields plus configured Z backgrounds, never
  the Sherpa shape owner. Source isolation is unit tested.
- Negative exclusive response yields now fail rather than becoming negative MC
  probabilities. Expressions retain 17 significant digits instead of 12.

Not fixed/claimed: complete combined inputs, Z response/prior equivalence,
canonical historical scorer migration, full non-unity TREx fit closure.
The old pooled helper still serves historical/global-reference callers;
production AntiSF rendering uses the new explicit population reader.

## 5. Historical results retained/rejected

REPORTED historical BNF3, m_lb and AX0 remain the evidence-supported baseline.
W mode-A portability failures, parent-rate oracle gains and q/g fractions were
not rerun and remain REPORTED. Invalid endpoint implementations and generator-
incoherent shared-SF stresses are not rehabilitation evidence. No historical
pull score was used as validation of the repaired production model.

## 6–7. Experiments executed and key numerical results

| Experiment | Evidence/result |
|---|---|
| Canonical settings equivalence | VERIFIED 17 tests pass, including accepted-model equivalence |
| Population AntiSF synthetic checks | VERIFIED 6 tests pass: non-unity conservation, attachments, three deterministic synthetic injections, signed-probability rejection, corrected-SL ownership, MG ownership |
| Live ttbar population audit | VERIFIED 36 vectors; 100 random SF vectors each, ±10%; maximum conservation residual 2.22e-16; no negative complement in this scan |
| Actual generated-expression audit | VERIFIED 36 expressions; independent random non-unity evaluation against live vectors, maximum residual 3.33e-16 |
| Configured bounds | VERIFIED upper-bound corner permits negative complements in 17/36 vectors; not evidence that realistic posterior support reaches that corner |
| Full ttbar generation | VERIFIED 456 regions / 4,332 samples / 221 NFs; 18,696 references pass |
| HIER3 source ablation | VERIFIED numerical result on archived inputs; scope/limitations below |
| Signed Z W parent | VERIFIED SumW -2.7019204554635885, SumW2 7.300374147652565, Neff 1 |
| Reciprocal source read | VERIFIED region/key exists; payload read did not complete in three attempts, including timeout 180 s |
| W full-stat source | VERIFIED symlink chain ends in absent `/tmp/tagSide_fullstat_stage_recovered_3246647` |

The synthetic injections recover shared SFs within 1e-10 using rendered algebra.
They do **not** include actual TREx fitting, auxiliary nuisance profiling or all
production pT inputs. Mandatory production injection acceptance is still open.

## 8. Information/eigenmode diagnosis

The HIER3 screen floats all 60 SFs, 12 flavour/pT rates, one unit-Gaussian charm
conditional mode and one bCV65 mode. It uses 156 vs 144 bins and a Poisson Fisher
with diagonal MC-template variance, not exact gamma profiling. It compares three
HIER3 children with the two raw-GN2 children obtained by merging the two RAW_LOW
CvsLight children; it is not a CvsLight-only ablation.

Around archived Powheg yields/shapes, full/simple sigma ratios for SFc65 are
0.973, 0.954, 0.917, 0.879 in increasing common pT bins; SFl65 ratios are 0.941,
0.896, 0.789, 0.832. bCV65 sigma ratio is 0.989; charm-mode ratio is 0.994.
The condition number remains about 1.51e7. The weakest eigenvector remains
predominantly high-pT SFb90 (coefficient magnitude 0.988). This screen establishes
some loose c/l information gain, not cure of the weakest global Z mode.

The full matrices, eigenvalues/eigenvector and source assumptions are in
`results/HIER3_ABLATION.json`. There is no final simultaneous per-topology
information decomposition, Hessian or coverage result.

## 9. Reciprocal-b decision

OBSERVATION: pre-test result and scripts are missing; live 12-axis truth parent
exists but its payload read blocked in `folio_wait_bit_common` filesystem I/O.
DECISION: do not promote an unrun pre-test. Precision, bias, expected risk,
C_bb and assignment effects remain unmeasured. The recorded axes contain role
truth flavours but do not by themselves identify correct decay-origin assignment;
true-bb flavour is not proof of correct assignment.

## 10. W mode-A decision

OBSERVATION: the advertised full-stat source chain dangles, not just the merged
output. Existing low-stat pilots cannot establish the required full-stat Fisher
rotation. DECISION: no new W nuisance; retain the historical modelling-systematic
interpretation provisionally. E3 is unresolved, not a negative Fisher result.

## 11. HIER3 decision

INTERPRETATION: 8–12% loose-charm and 17–21% loose-light gains in upper bins are
larger than a negligible few-percent gain; mode-amplitude precision scarcely
changes. DECISION: do not drop HIER3 solely to bypass missing production. Retain
it as a candidate pending fresh-source reproduction and the final source model.
The archived Sherpa/HIER3 provenance limitation means this screen alone cannot
approve missing production or freeze a central architecture.

## 12. q/g/AZT decision

No compatible final-model Fisher metric exists yet for E4. No new cosine was
calculated; no central q/g or AZT correction was implemented. q/g remains a
REPORTED partial mechanism, AZT an undecided candidate external direction.

## 13. Z yield-vs-shape modelling result

VERIFIED code/test ownership: MG supplies parent yields/efficiencies; Sherpa
supplies conditional shapes. The live source bundle remains incomplete. No
four-corner source stress or portable C×V/bCV65 rederivation was completed.
The negative W parent has zero positive-bin sum and -2.7019204555 negative-bin
sum. These are **bin** sums, not positive/negative **event** contributions.
Neff=1 is compatible with an isolated negative event but does not prove it;
individual event signs/subprocess origins cannot be recovered from SumW/SumW2.
No clipping, zeroing, sample removal or arbitrary background merging occurred.

## 14–15. Forward closures and correlated modelling uncertainty

Not run on a final model. No SF shift vector, covariance or toy-coverage result
was fabricated. Historical reverse or oracle-conditioned closures do not fill
these gates.

## 16–18. Central architecture and limits of the evidence

DECISION: retain repaired BNF3+AX0 as the ttbar reference. Shared pass-SFs with
population-specific complements are the supported implementation correction.
Z MG-yield/Sherpa-shape remains the intended source contract; its complete
production response is not selected or validated. ML adds no demonstrated new
information at this stage. There is no defensible final scientific narrative
claim about all-SF identifiability, coherent closure or final uncertainties yet.

Primary references were checked, including the directly relevant July 2026
GN2 b-only and simultaneous b/c papers, not only the older Run-2 references.
See `LITERATURE.md`. Joint-tag calibration and simultaneous b/c calibration
are established methods; no novelty claim is made for them here.

## 19. Code/config/output paths and reproduction

Changed in this turn (many already had unrelated uncommitted edits):

- `Fit/settings_{ttbar_sl,combined,combined_alt}.ini`: accepted ttbar section.
- `Fit/src/config_tools/{effmc_utils,normfactor_renderer,sf_samples,antisf_policy}.py`:
  explicit response reader, role attachments, fixed-source exclusion, numerical
  precision and negative-probability check.
- `tests/test_canonical_configuration.py`, `tests/test_wprobe_physical_attachments.py`;
  new `tests/test_antisf_populations.py`.
- `Fit/README.md`: short operating-state update.
- This campaign: tools, exact diagnostic settings, generated ttbar config/model,
  results, execution graph, input inventory and reports. No files removed.

Initial git state and exact input paths/stat information are under `results/`.
The campaign diagnostic settings explicitly override the input root to 1_10;
canonical settings still point to master. This override is not a production
fallback or a published master bundle.

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/tmp/matplotlib
python ../tests/test_canonical_configuration.py
python ../tests/test_antisf_populations.py
python ../tests/test_wprobe_physical_attachments.py
python 2026-10-31-research-audit/tools/audit_response_populations.py
python 2026-10-31-research-audit/tools/audit_generated_antisf.py
python 2026-10-31-research-audit/tools/hier3_ablation.py
python 2026-10-31-research-audit/tools/audit_z_inputs.py
genconfig --settings 2026-10-31-research-audit/settings_ttbar_validity.ini
```

`FOCUSED_REGRESSION.log`: eight files, 65 tests passed before the final added Z
ownership test; the final six-test AntiSF suite subsequently passed separately.
Five physical-truth-reference tests also passed. Changed Python modules/scripts
passed py_compile with bytecode outside the source tree. git diff --check passed.
The broad historical suite was not certified.

## 20. Genuine external limitations and smallest unblock

1. Recover filesystem access to the live b-pair sparse payload. Three bounded
   ROOT attempts failed to finish, one observed in uninterruptible filesystem
   I/O. The 180-second attempt exited 124. Small fit-template reads do work.
   Do not replace joint information by products of marginal histograms.
2. Restore the actual W full-stat shards to an explicit durable location; the
   documented source points through a deleted temporary directory. No symlink
   was repaired in place and no arbitrary alternate source was selected.
3. Supply reproducible joint Z compact parents for MG, Sherpa, all required
   backgrounds and data, or establish a justified simpler model with fresh
   source evidence. Metadata cannot reconstruct missing score correlations.
4. Diagnose the signed W parent using sign/subprocess-resolved upstream events.
   Aggregate histograms cannot supply that missing information. Upstream input
   directories are listed, but payload/regeneration availability was not proven;
   the programme is not declared impossible to regenerate permanently.

These block the requested source experiments and validated production bundle.
Once access/inputs are restored, rerun the exact tools above, then resume E0 Z
response equivalence and production injections before E1/E6. Routine config
work or minimiser tuning is not being called an external blocker. There is no
safe *histogram-only* substitute for the missing joint and sign information.

## 21. Directions to stop pursuing

Do not optimise closure while E0 is open. Do not promote reciprocal b without
risk/assignment evidence, call W recovery rejected without E3, or drop HIER3
merely because inputs are missing. Do not restart BNF4/5, arbitrary W composition
or GN2-quality nuisance scans, local-SF vectors, central q/g SFs, broad q/g scans,
or ML/continuous-calibration substitutions. Do not fit data before the model is
frozen and its injections/coverage pass.
