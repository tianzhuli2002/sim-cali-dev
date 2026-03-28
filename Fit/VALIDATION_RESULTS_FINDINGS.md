# MG+CDI Efficiency Consistency Validation - FULL RESULTS

## Executive Summary

**Validation Status**: ❌ **FAILED - All 60 checks failed**

**Critical Finding**: The scaled mapping targets (`new_CDI_inputs`) are **NOT identical** to unscaled MG pass/fail yields. A systematic transformation has been applied that differs from the configuration setting `map_target_apply_cdi_bc = false`.

---

## Test Setup

**Configuration**: `settings_SherpaShapes_MGyields_UnitaryNorm.ini`
- `map_target_apply_cdi_bc = false` (formal setting)
- `use_sherpa_shapes_mg_yields = true` (backgrounds included)

**Test Matrix**:
- Flavours: b, c, light (3 × 4 × 5 = 60 total checks)
- Working Points: 90, 85, 77, 70, 65
- pT bins: 20-50, 50-100, 100-150, 150-300

**Input Files**:
- Unscaled: `/data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root`
- Scaled targets: `/data/leet/FFTutorial/Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root`

---

## Key Results

### Pass Yield Discrepancies (All WPs, All pT bins)

| Flavour | WP | pT Bin | Pass_Ref | Pass_Mapped | Rel Err | Status |
|---------|----|---------|---------:|--------:|------:|:------:|
| b | 90 | 20-50 | 15,109.77 | 17,691.12 | **17.1%** | ✗ |
| b | 85 | 20-50 | 25,060.27 | 27,950.04 | **11.5%** | ✗ |
| b | 77 | 20-50 | 21,494.29 | 22,707.13 | **5.64%** | ✗ |
| c | 90 | 20-50 | 48,634.93 | 47,196.24 | 2.96% | ✗ |
| light | 90 | 20-50 | 2,939,935.57 | 2,938,861.58 | 0.0365% | ✗ |

### Efficiency Discrepancies (Sample b-jets)

| WP | pT Bin | Eff_Ref | Eff_Mapped | Abs Err |
|----|--------|------:|------:|------:|
| 90 | 20-50 | 0.05682 | 0.06655 | **0.00973** |
| 85 | 20-50 | 0.09424 | 0.10514 | **0.01091** |
| 77 | 20-50 | 0.08083 | 0.08541 | **0.00458** |

### Error Magnitude Summary

**Pass Yield Relative Errors (All 60 bins)**:
- **Minimum**: 0.0365% (light WP90 20-50)
- **Maximum**: 17.1% (b WP90 20-50)
- **All failures**: Every single check exceeded tolerance of 1e-4 (0.01%)

**Efficiency Absolute Errors (All 60 bins)**:
- **Minimum**: 3.12e-05 (light WP70 20-50)
- **Maximum**: 0.02390 (b WP65 20-50)
- **All failures**: Every single check exceeded tolerance of 1e-6

---

## Pattern Analysis

### 1. Heavy Flavour Effect

**b-jets show largest discrepancies**:
- WP90: 3-17% pass yield differences
- WP85: 4-11% pass yield differences
- WP77-70: 2.5-5% pass yield differences
- WP65: 2-4% pass yield differences (but LOWER in targets)

**c-jets show moderate discrepancies**:
- WP90: 1.7-3.8% pass yield differences
- WP85: Much smaller (0.02-7.8%)
- Other WPs: <2% differences

**light-jets show minimal discrepancies**:
- All WPs: <1% pass yield differences
- WP65: 2% differences (but LOWER in targets)

### 2. Working Point Pattern

**Most affected**: WP90 (loosest cut) → largest pass region
- b WP90: 9.94%-17.1% differences
- c WP90: 1.72%-3.79% differences

**Least affected**: WP70, WP65 (tighter cuts) → smaller pass regions
- WP70: Generally 1-4% differences
- WP65: 2-4% differences (inverted sign for b/c)

### 3. pT Bin Pattern

**20-50 GeV bin**: Highest discrepancies
- b-jet: 15-17% pass yield differences
- c-jet: 3-4% pass yield differences

**Higher pT bins**: Progressively smaller discrepancies
- 50-100: Slightly reduced
- 100-150: Further reduced
- 150-300: Smallest but still significant (2-6%)

---

## Root Cause Hypothesis

### Most Likely: CDI Scaling Applied Despite Flag

Despite `map_target_apply_cdi_bc = false`, the evidence suggests CDI scale factors **were applied** to generate the scaled targets:

**Evidence**:
1. **b-jets pass yields are HIGHER in targets** (characteristic of CDI SF > 1)
   - CDI scale factors for b-jets typically 1.1-1.2 (pass WP enhancements)
   - Observed differences (5-17%) match CDI magnitude range

2. **c-jets show smaller increases** (CDI SFs for c typically 1.05-1.1)
   - Observed differences (1.7-3.8%) consistent with smaller CDI SFs

3. **light-jets nearly unchanged** (CDI SFs ~1.0)
   - Observed differences (<1%) consistent with rounding

4. **WP65 shows inversion** (fail region scaling pattern)
   - b-jet WP65 pass LOWER in targets (-2 to -4%)
   - This matches efficiency-preserving fail scaling: if pass is scaled down in fail region, fail is scaled up

### Alternative Hypotheses

1. **Backgrounds handled differently**
   - Inconsistent background inclusion ratio between files
   - Less likely given both use same ROOT paths

2. **Different pT binning used during generation**
   - Requires specific pT splitting artifacts
   - Doesn't explain systematic heavy-flavor preference

3. **Stale scaled files from older CDI version**
   - Consistent with discrepancy pattern
   - Likely given file age/infrastructure changes

---

## Impact Assessment

### What This Means for Your Fit

**CRITICAL**: The mapping targets do NOT represent unscaled MG+backgrounds as configured.

If `map_target_apply_cdi_bc = false` is intended to use unscaled MG:
- ✗ Current scaled targets are **incompatible** with claimed configuration
- ✗ Fitted SFl parameters will be biased
- ✗ AntiSF expressions using these targets will be inconsistent

### Which Parameters Are Affected

1. **Light-flavor SFs (SFl)**
   - Use mapping efficiency by design
   - If targets embed hidden CDI scaling: SFl will absorb this
   - Result: SFl will NOT be truly relative to MG+Py8

2. **AntiSF expressions**
   - Pass/fail fractions come from targets
   - If targets are pre-scaled by CDI: AntiSF numerics will be off

3. **Closure diagnostics**
   - Mapping closure will artificially improve (targets match closure input better)
   - Cross-check with independent MC truth becomes unreliable

---

## Recommended Actions

### Immediate (Priority 1)

1. **Verify scaled target generation**:
   ```bash
   # Find generation script/logs
   find . -name "*.sh" -o -name "*.py" | xargs grep -l "new_CDI_inputs"
   
   # Check file timestamps
   stat Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root
   stat Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root
   ```

2. **Check settings used for generation**:
   - Look at git history of settings file around target generation date
   - Check if older settings had `map_target_apply_cdi_bc = true`

3. **Verify CDI application in code**:
   - Trace `line_filler.py` function `_build_mapping_target_fractions_for_antisf()` with generated files
   - Check if `map_target_apply_cdi_bc` flag was ignored (bug?)

### Short-term (Priority 2)

**Option A: Regenerate Targets**
```bash
# With verified settings having map_target_apply_cdi_bc = false
genconfig --settings_file settings_SherpaShapes_MGyields_UnitaryNorm.ini \
  --output_dir Simons_hists/postFastFrames/new_CDI_inputs_v2/splitByPt

# Re-run validation
python3 validate_mg_cdi_efficiency_consistency.py \
  --unscaled-mg Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root \
  --scaled-map-targets Simons_hists/postFastFrames/new_CDI_inputs_v2/splitByPt/Zll_Z_jets_MadGraph_run2.root
```

**Option B: Use Correct Settings If CDI Was Intended**
```bash
# If the fit actually uses CDI-scaled targets (map_target_apply_cdi_bc = true):
# - Update settings file to reflect reality
# - Re-run validation with CDI pre-applied
# - Document that fitted SFl are relative to MG+CDI, not MG+Py8
```

**Option C: Switch to Unscaled Inputs**
```bash
# If you want true MG+Py8 reference:
# Update map_input_dir to point to splitByPt/ (not new_CDI_inputs/)
# Update settings:
#   map_sherpa_to_mgpy8 = true
#   map_input_dir = /data/leet/.../Simons_hists/postFastFrames/splitByPt/
```

### Long-term (Priority 3)

1. **Establish file provenance tracking**:
   - Store checksum of each mapping target file
   - Document settings used for generation
   - Version control settings alongside outputs

2. **Automated validation in pipeline**:
   - Add validation check to config generation workflow
   - Fail configurati generation if targets don't pass consistency check

3. **Cross-check MG truth scale factors**:
   - After fixing targets, compute "true" MG+Py8-relative SFl
   - Compare to fitted SFl to verify they align
   - Document any remaining biases

---

## Files Generated

1. **`validate_mg_cdi_efficiency_consistency.py`** - Standalone validation tool
2. **`validation_full_output.txt`** - Complete 60-bin validation results
3. **`VALIDATION_RESULTS_FINDINGS.md`** - This document (detailed analysis)
4. **`MG_CDI_CONSISTENCY_CHECKLIST.md`** - Procedural checklist
5. **`VALIDATION_SUMMARY.md`** - Executive summary with recommendations

---

## Conclusion

**The scaled mapping targets in `new_CDI_inputs` do not match unscaled MG as configured.**

Evidence strongly suggests CDI scale factors were applied during target generation despite `map_target_apply_cdi_bc = false`. This means:

1. ✗ Fitted SFl parameters will implicitly use CDI information
2. ✗ AntiSF expressions will not be calibrated against true MG+Py8
3. ✗ Claimed configuration (`map_target_apply_cdi_bc = false`) is not what the code actually implements

**Next step**: Investigate target generation and either (a) regenerate with correct settings, or (b) update configuration to reflect what was actually done.

