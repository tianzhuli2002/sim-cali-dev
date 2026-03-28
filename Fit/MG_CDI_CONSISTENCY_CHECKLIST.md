# MG+CDI Efficiency Consistency Verification Checklist

## Objective
Prove that your mapping preserves the MG+CDI efficiency definition across all (flavour, WP, pT) combinations, ensuring that:
- Fitted light SFs are truly defined wrt MG+Py8 (not Sherpa)
- Mapped pass/fail yields exactly reproduce MG+CDI(+bkg) yields

## Formal Definition

For each (flavour x, WP w, pT bin [lo, hi]):

**Reference (MG+CDI):**
1. Start from unscaled MG (+ backgrounds if included)
2. Apply CDI SFs to b and c only
3. Compute: ε_MG+CDI = N_pass^MG+CDI / (N_pass^MG+CDI + N_fail^MG+CDI)

**Mapped:**
1. Read mapped pass/fail yields from scaled map targets
2. Compute: ε_mapped = N_pass^mapped / (N_pass^mapped + N_fail^mapped)

**Check:**
- [ ] N_pass^MG+CDI ≈ N_pass^mapped (rel_err < 1e-4)
- [ ] N_fail^MG+CDI ≈ N_fail^mapped (rel_err < 1e-4)
- [ ] ε_MG+CDI ≈ ε_mapped (abs_err < 1e-6)

---

## Prerequisites

### 1. Identify Your Input Files

**Unscaled MG (baseline):**
```
/data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root
```

**Backgrounds (if used):**
```
/data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_diboson_run2.root
/data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_ttbar_dilep_run2.root
(and others as per your mapping definition)
```

**Scaled mapping targets (MG+CDI):**
```
/data/leet/FFTutorial/Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root
```

### 2. Confirm Settings

**Active settings file:**
```
Fit/settings_SherpaShapes_MGyields_UnitaryNorm.ini
```

**Critical flags (verify):**
- `map_sherpa_to_mgpy8 = true` ✓
- `use_mapped_efficiency_for_antisf = true` ✓
- `map_input_dir = /data/leet/FFTutorial/Simons_hists/postFastFrames/new_CDI_inputs/splitByPt` ✓
- `map_target_apply_cdi_bc = false` (CDI applied externally, not in-code) ✓

### 3. Verify Background Inclusion

**Current mode includes backgrounds in mapping targets?**
- [ ] Yes → use inclusive definition (MG + Z+ll bkg) in all steps
- [ ] No → use MG-only definition in all steps

---

## Execution Steps

### Step 1: Run Generic Pass/Fail Consistency Check

**Command:**
```bash
cd /data/leet/FFTutorial/myanalysis-fastframes/Fit
python3 validate_mg_cdi_efficiency_consistency.py \
  --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini \
  --unscaled-mg /data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root \
  --scaled-map-targets /data/leet/FFTutorial/Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root \
  --pt-bins "20,50;50,100;100,150;150,300" \
  --wps "90,85,77,70,65" \
  --flavours "b,c,light" \
  --max-rows 100
```

**Expected output:**
- Table with columns: Flav | WP | pT | N_pass_MG+CDI | N_pass_Mapped | Pass Rel Err | Match ✓
- Table with columns: Flav | WP | pT | N_fail_MG+CDI | N_fail_Mapped | Fail Rel Err | Match ✓
- Table with columns: Flav | WP | pT | Eff_MG+CDI | Eff_Mapped | Eff Abs Err | Match ✓
- Summary: "N/M checks passed"

**Acceptance criteria:**
- [ ] All rows show ✓ (or < 1e-4 for pass/fail, < 1e-6 for efficiency)
- [ ] No ✗ entries

### Step 2: Spot-Check One Representative Bin

**Example: b-jet WP90 20–50 pT:**

Manually compute:
```python
# Unscaled MG pass/fail for b WP90 20–50
N_pass_b_mg_unscaled = <read from Zll_Z_jets_MadGraph_run2.root histogram>
N_fail_b_mg_unscaled = <read from same file>

# Apply CDI SF for b WP90 (typically ~1.03–1.05)
CDI_SF_b_wp90 = <read from CDI txt>
N_pass_b_cdi = N_pass_b_mg_unscaled * CDI_SF_b_wp90

# Efficiency-preserving fail scaling
eff_unscaled = N_pass_b_mg_unscaled / (N_pass_b_mg_unscaled + N_fail_b_mg_unscaled)
eff_cdi = eff_unscaled * CDI_SF_b_wp90
N_fail_b_cdi = N_fail_b_mg_unscaled * (1 - eff_cdi) / (1 - eff_unscaled)

# Read mapped pass/fail
N_pass_b_mapped = <from new_CDI_inputs/Zll_Z_jets_MadGraph_run2.root>
N_fail_b_mapped = <from same file>

# Compare
rel_err_pass = |N_pass_b_cdi - N_pass_b_mapped| / N_pass_b_cdi
rel_err_fail = |N_fail_b_cdi - N_fail_b_mapped| / N_fail_b_cdi

print(f"Pass: {N_pass_b_cdi:.2f} vs {N_pass_b_mapped:.2f}, rel_err={rel_err_pass:.2e}")
print(f"Fail: {N_fail_b_cdi:.2f} vs {N_fail_b_mapped:.2f}, rel_err={rel_err_fail:.2e}")
```

**Acceptance:**
- [ ] Both rel_err < 1e-4
- [ ] Numbers agree to within rounding

### Step 3: Verify AntiSF Consistency

**For each (x, WP, pT):**

Confirm that the AntiSF expression in your config uses:
```
AntiSF_x = (1 - Σ_i SF_i * ε_i^pass) / ε^fail
```

where ε^pass and ε^fail are derived from MG+CDI (same targets used in mapping).

**Check:**
- [ ] AntiSF denominators (`anti_eff` values) match `1 - Σ eff_i^pass_MG+CDI`
- [ ] AntiSF numerators are consistent with the pass-WP coefficients

### Step 4: Document Background Treatment

**Decision: Are backgrounds included in the mapping targets?**

- [ ] **Yes** → backgrounds are part of cumulative pass/fail in your fit scheme
  - Validation uses inclusive definition throughout
  - AntiSF coefficients include background-diluted efficiencies
  
- [ ] **No** → backgrounds enter as separate components (not in per-flavour pass/fail)
  - Validation uses flavour-only pass/fail (backgrounds excluded)
  - AntiSF coefficients are flavour-specific

**Implication for validation:**
- If backgrounds included: all yield lines in closure debug should match mapped targets
- If not included: only b/c/light flavour components should be validated

---

## Interpretation of Results

### All Checks Pass ✓

**Conclusion:** Your mapping correctly preserves MG+CDI efficiency structure.
- Fitted SFl parameters are rigorously defined wrt MG+Py8
- Your likelihood is: Data ~ MG+CDI × SF_l
- Therefore: SF_l = ε_data / ε_MG+Py8

### Some Checks Fail ✗

**Likely causes:**
1. **CDI double-applied**: `map_target_apply_cdi_bc` was accidentally true during scaled-file generation
   - Fix: regenerate scaled targets with `map_target_apply_cdi_bc = false`
   
2. **Mismatched background treatment**: scaled targets include/exclude backgrounds differently than validation logic
   - Fix: clarify background scheme and align validation definition
   
3. **Stale scaled files**: `new_CDI_inputs` files are from an older CDI version
   - Fix: regenerate with current CDI version
   
4. **Efficiency mismatch**: pass and fail scale independently (not efficiency-conserving)
   - Fix: verify fail scaling formula in mapping code

### Efficiency Mismatch But Pass/Fail Match

**Diagnosis:** Unlikely if pass/fail match individually, since efficiency is derived from them.
- Check for rounding or different total calculation order
- Verify efficiency is computed as (pass_mapped) / (pass_mapped + fail_mapped)

---

## Archive & Sign-Off

Once all checks pass:

1. Save validation output:
   ```bash
   python3 validate_mg_cdi_efficiency_consistency.py ... > validation_output_20250326.txt
   ```

2. Create a summary memo:
   ```markdown
   # Validation Summary
   
   **Date:** 26 Mar 2026
   **Config:** settings_SherpaShapes_MGyields_UnitaryNorm.ini
   **Unscaled MG:** Zll_Z_jets_MadGraph_run2.root
   **Scaled Targets:** new_CDI_inputs/Zll_Z_jets_MadGraph_run2.root
   **Background Mode:** [Inclusive / Flavour-only]
   
   **Result:** ✓ All (flavour, WP, pT) pass/fail/efficiency checks passed
   
   **Conclusion:**
   - Mapping correctly preserves MG+CDI efficiency definition
   - Fitted light SFs are rigorously defined wrt MG+Py8 (not Sherpa)
   - AntiSF expressions use mapped targets consistent with efficiency preservation
   - Calibration is internally self-consistent
   
   **Caveats:**
   - Result valid only if settings/scaled files remain unchanged
   - Recommend re-validation if CDI version is updated
   ```

3. Link validation artifacts to your logbook/repo

---

## Next Steps (If Issues Found)

1. **If double-CDI suspected:** trace line_filler.py mapping target construction with verbose logging
2. **If backgrounds misaligned:** confirm `use_sherpa_shapes_mg_yields` setting and background token handling
3. **If stale files suspected:** regenerate scaled targets from current CDI and re-run validation
4. **If efficiency formula wrong:** inspect AntiSF builder in get_antiSF_pcbt() and _build_mapping_target_fractions_for_antisf()

---

## References

- Formal definition: see user request section 2–7
- Practical checklist: this document section 8
- Code audit: `Fit/src/config_tools/line_filler.py` lines 1660–1715, 3175–3225
- Settings: `Fit/settings_SherpaShapes_MGyields_UnitaryNorm.ini` [special] section
- Closure debug: `Fit/outputs/closure_20_50_debug.txt`
