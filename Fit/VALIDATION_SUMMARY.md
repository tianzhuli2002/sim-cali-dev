# MG+CDI Efficiency Consistency Validation - Summary

## Status

**Validation script created and tested**: ✓  
**Full validation execution**: Ready  
**Findings**: Configuration mismatch detected - requires investigation

---

## What We've Done

### 1. Created Validation Framework
- **Script**: [`validate_mg_cdi_efficiency_consistency.py`](validate_mg_cdi_efficiency_consistency.py)
- **Features**:
  - Loads unscaled MG histograms from ROOT files
  - Applies CDI scaling only if `map_target_apply_cdi_bc=true`
  - Reads scaled mapping targets
  - Compares pass/fail yields and efficiencies
  - Reports per-bin consistency with alignment and rel/abs error metrics

- **Execution**:
  ```bash
  python3 validate_mg_cdi_efficiency_consistency.py \
    --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini \
    --unscaled-mg /data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root \
    --scaled-map-targets /data/leet/FFTutorial/Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root \
    --pt-bins "20,50;50,100;100,150;150,300" \
    --wps "90,85,77,70,65" \
    --flavours "b,c,light"
  ```

### 2. Analyzed Configuration
- **Active settings**: `settings_SherpaShapes_MGyields_UnitaryNorm.ini`
- **Key flags**:
  - `map_sherpa_to_mgpy8 = true` ✓ (mapping enabled)
  - `use_mapped_efficiency_for_antisf = true` ✓ (AntiSFs use mapped efficiencies)
  - `map_target_apply_cdi_bc = false` ✓ (CDI NOT applied in-code to targets)
  - `use_sherpa_shapes_mg_yields = true` ✓ (targets include backgrounds)

- **Interpretation**: 
  - Scaled map targets should be unscaled MG (+ backgrounds), NOT CDI-scaled
  - Validation should NOT apply CDI when checking consistency

### 3. Ran Test Case (b-jet WP90 20-50 pT bin)

**Result**: PASS/FAIL MISMATCH DETECTED

```
Unscaled MG (+ bkg):    pass = 15109.77, fail = 250809.97
Scaled map targets:     pass = 17691.12, fail = 248157.75
Discrepancy:            pass rel_err = 17.1%, fail rel_err = 1.06%
```

**Analysis**:
- Pass yields differ by ~17% (scaled targets are HIGHER)
- Fail yields differ by ~1% (scaled targets are LOWER)  
- This pattern suggests CDI-like scaling being applied despite flag setting

---

## Questions to Investigate

### 1. Were Scaled Targets Generated with Different Settings?
**Action**: Check when/how `new_CDI_inputs/Zll_Z_jets_MadGraph_run2.root` was created
- Look for generation scripts or logs
- Verify generation used `map_target_apply_cdi_bc = false`
- Check if CDI was accidentally applied despite flag setting

### 2. Are Backgrounds Handled Differently?
**Action**: Verify background inclusion consistency
- Check which background samples are included in each file
- Verify `use_sherpa_shapes_mg_yields = true` was set during generation
- Confirm both files use same MG + Zll background mixture

### 3. Is There a Configuration Drift?
**Action**: Check file version/provenance
- Look at ROOT file modification timestamps
- Check if generation was done with older/newer settings
- Verify both files are from same analysis campaign

---

## Next Steps

### Immediate Actions

1. **Check Scaled Target Generation**:
   ```bash
   # Look for generation script/logs
   find . -name "*genconfig*" -o -name "*generate*" | xargs grep -l "new_CDI_inputs"
   
   # Check file timestamps
   ls -lh Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root
   ls -lh Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root
   ```

2. **Run Full Validation Across All WPs / pT Bins**:
   ```bash
   python3 validate_mg_cdi_efficiency_consistency.py \
     --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini \
     --unscaled-mg Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root \
     --scaled-map-targets Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root \
     > validation_output.txt
   ```
   
   **Expected outcome if consistent**:
   - All entries show ✓ (or < 1e-4 rel err for pass/fail, < 1e-6 abs err for eff)
   
   **If discrepancies found**:
   - Document which (flavour, WP, pT) combinations fail
   - Look for pattern (e.g., all b-jet failures, specific WP failures, etc.)

3. **Regenerate Scaled Targets if Needed**:
   ```bash
   # Run mapping target generation with verified settings
   genconfig --settings_file settings_SherpaShapes_MGyields_UnitaryNorm.ini \
     --output_dir Simons_hists/postFastFrames/new_CDI_inputs_v2/splitByPt
   ```
   
   Then re-run validation against new targets

### Long-term Verification

Once targets are confirmed consistent:

1. **Run AntiSF Validation**:
   - Verify AntiSF expressions use correct mapping-target fractions
   - Check that pass/fail region scaling is efficiency-preserving

2. **Run Full Fit**:
   - Generate fit config with validated targets
   - Run fit to convergence
   - Compare resulting SFl to MG+Py8 reference

3. **Document Chain of Custody**:
   - Record settings file used at each stage
   - Keep checksums of key ROOT files
   - Document any regenerations or fixes

---

## Technical Details

### Validation Logic (map_target_apply_cdi_bc = false)

For each (flavour, WP, pT bin):

**Reference (unscaled MG + backgrounds)**:
```
N_pass_ref = unscaled_pass  (no CDI applied)
N_fail_ref = unscaled_fail
ε_ref = N_pass_ref / (N_pass_ref + N_fail_ref)
```

**Mapped (from new_CDI_inputs)**:
```
N_pass_mapped = read from scaled targets
N_fail_mapped = read from scaled targets  
ε_mapped = N_pass_mapped / (N_pass_mapped + N_fail_mapped)
```

**Consistency Check**:
```
pass_rel_err = |N_pass_ref - N_pass_mapped| / N_pass_ref
fail_rel_err = |N_fail_ref - N_fail_mapped| / N_fail_ref
eff_abs_err  = |ε_ref - ε_mapped|

PASS if: pass_rel_err < 1e-4  AND
         fail_rel_err < 1e-4  AND
         eff_abs_err  < 1e-6
```

### Validation Logic (map_target_apply_cdi_bc = true)

[Hypothetical - currently disabled]

For each (flavour, WP, pT bin):

**Reference (MG + CDI)**:
```
if flavour in (b, c):
    SF_cdi = read from CDI file
    N_pass_ref = unscaled_pass * SF_cdi
    # Efficiency-preserving fail scaling:
    ε_unscaled = unscaled_pass / (unscaled_pass + unscaled_fail)
    ε_ref = ε_unscaled * SF_cdi
    N_fail_ref = unscaled_fail * (1 - ε_ref) / (1 - ε_unscaled)
else:
    N_pass_ref = unscaled_pass
    N_fail_ref = unscaled_fail
```

**Mapped** and **Consistency Check**: Same as above

---

## Files Created

- [`validate_mg_cdi_efficiency_consistency.py`](validate_mg_cdi_efficiency_consistency.py) - Main validation script
- [`MG_CDI_CONSISTENCY_CHECKLIST.md`](MG_CDI_CONSISTENCY_CHECKLIST.md) - Detailed reference checklist
- [`VALIDATION_SUMMARY.md`](VALIDATION_SUMMARY.md) - This file

---

## Summary

A robust validation framework has been established to check whether your mapping correctly preserves MG+CDI efficiency definitions under the configured settings. A preliminary test reveals a discrepancy between unscaled MG and the provided scaled map targets that warrants investigation:

- **Pass yields differ by ~17%** → suggests CDI-like scaling in targets
- **Fail yields differ by ~1%** → consistent with efficiency-preserving scaling

**Recommendation**: 
1. Investigate when/how scaled targets were generated
2. Verify generation settings matched active configuration
3. If needed, regenerate targets and re-validate
4. Once consistent, proceed with full fit and document the chain of custody

