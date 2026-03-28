# Validation Roadmap: Next Steps to Resolve Configuration Mismatch

## Current Status

✗ **60/60 validation checks FAILED** - Systematic mismatch between unscaled MG and scaled map targets
- b-jets: 2-17% pass yield differences (suggests CDI scaling)
- c-jets: 1.7-7.8% pass yield differences  
- light-jets: 0.04-2% pass yield differences
- **All efficiency checks exceeded 1e-6 tolerance**

**Root Cause**: Likely that CDI scale factors were applied to generate scaled targets despite config setting `map_target_apply_cdi_bc = false`

---

## Decision Tree

### Question 1: What Was Your Original Intent?

**A) SFl should be relative to MG+Py8 (unscaled)**
→ Go to section "Fix: Regenerate Targets"

**B) SFl should be relative to MG+CDI (with CDI pre-applied)**
→ Go to section "Fix: Update Configuration" 

**C) Unsure - let me check what's currently happening**
→ Go to section "Debug: Investigate Current Setup"

---

## Fix Option 1: Regenerate Targets (Intent = MG+Py8)

**Prerequisites**: Your analysis requires unscaled MG+backgrounds as reference

**Steps**:

1. **Verify Current Settings** (5 min)
   ```bash
   cd /data/leet/FFTutorial/myanalysis-fastframes/Fit
   grep -E "map_target_apply_cdi_bc|use_sherpa_shapes_mg_yields|map_input_dir" \
       settings_SherpaShapes_MGyields_UnitaryNorm.ini
   ```
   
   Expected:
   ```
   map_target_apply_cdi_bc = false      # ← Key: must be false
   use_sherpa_shapes_mg_yields = true   # ← backgrounds included
   map_input_dir = .../splitByPt/       # ← should point to UNSCALED data
   ```

2. **Backup Current Scaled Targets** (2 min)
   ```bash
   cd /data/leet/FFTutorial/Simons_hists/postFastFrames
   
   # Save current version
   cp -r new_CDI_inputs new_CDI_inputs_old_$(date +%Y%m%d)
   ```

3. **Generate New Targets** (30-60 min depending on system)
   ```bash
   cd /data/leet/FFTutorial/myanalysis-fastframes/Fit
   
   # This will read from unscaled sources and create clean targets
   genconfig --settings_file settings_SherpaShapes_MGyields_UnitaryNorm.ini
   
   # Note: genconfig internally generates mapping targets to new_CDI_inputs/
   # Verify output location with:
   grep "map_input_dir" settings_SherpaShapes_MGyields_UnitaryNorm.ini
   ```

4. **Verify Generation** (5 min)
   ```bash
   # Check file was created
   ls -lh Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root
   ```

5. **Re-run Validation** (2 min)
   ```bash
   python3 validate_mg_cdi_efficiency_consistency.py \
     --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini \
     --unscaled-mg Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root \
     --scaled-map-targets Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root \
     --pt-bins "20,50;50,100;100,150;150,300" \
     --wps "90,85,77,70,65" \
     --flavours "b,c,light" | tee validation_after_regen.txt
   ```

6. **Check Results** (1 min)
   ```bash
   # Should see: "SUMMARY: 60/60 checks passed" (or very close)
   tail -5 validation_after_regen.txt
   ```

7. **If Still Failing** (Troubleshooting)
   - Check genconfig execution for errors
   - Verify INPUT_DIR still points to unscaled RootFiles
   - Check if `map_sherpa_to_mgpy8` was reset

**Estimated Total Time**: 45-90 minutes

---

## Fix Option 2: Update Configuration (Intent = MG+CDI)

**When to choose this**: If your analysis was always meant to use CDI-scaled reference

**Steps**:

1. **Understand Current State** (10 min)
   - Current targets ARE CDI-scaled (from validation)
   - Settings file claims `map_target_apply_cdi_bc = false` but actual files are scaled
   - Configuration is MISLEADING

2. **Update Settings to Match Reality** (5 min)
   ```bash
   cd /data/leet/FFTutorial/myanalysis-fastframes/Fit
   
   # Edit settings_SherpaShapes_MGyields_UnitaryNorm.ini
   # Change:
   #  map_target_apply_cdi_bc = false  →  map_target_apply_cdi_bc = true
   
   # OR if in-code CDI was never meant to apply:
   # Update comment/documentation to clarify that targets are pre-scaled
   ```

3. **Update Validation to Match** (5 min)
   - Edit `validate_mg_cdi_efficiency_consistency.py`
   - In the config check section, set flag to `true` manually
   - Re-run validation with CDI pre-applied

4. **Verify New Validation** (2 min)
   ```bash
   python3 validate_mg_cdi_efficiency_consistency.py \
     --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini \
     --unscaled-mg Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root \
     --scaled-map-targets Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root
   ```
   
   Should pass all checks if CDI is applied to unscaled reference

5. **Document the Clarification** (10 min)
   - Add comment explaining: "Targets are pre-scaled with CDI"
   - Note implications: "SFl are relative to MG+CDI, not MG+Py8"
   - Record CDI version used

**Estimated Total Time**: 35 minutes

---

## Fix Option 3: Debug Investigation (Unsure Which Intent)

**What to do**: Systematic exploration of configuration

### Step 1: Check File Provenance (10 min)

```bash
# Find when files were created
stat Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root
stat Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root

# Look for generation logs
find . -name "*.log" | xargs grep -l "new_CDI_inputs" 2>/dev/null | head -5
```

### Step 2: Check Settings History (15 min)

```bash
# If using git:
git log --oneline settings_SherpaShapes_MGyields_UnitaryNorm.ini | head -10
git log --all -p -- settings_SherpaShapes_MGyields_UnitaryNorm.ini | \
  grep -A 2 -B 2 "map_target_apply_cdi_bc" | head -30

# Look for notes/documentation
find . -name "*.md" -o -name "*.txt" | xargs grep -l "CDI\|map_target" 2>/dev/null
```

### Step 3: Check What Fit Uses (10 min)

```bash
# Look at fit config to see what antiSF expressions expect
find . -name "*.config" | xargs grep -i "antiSF\|mapped" 2>/dev/null | head -5

# Check which input directory is actually used
grep -r "map_input_dir" . --include="*.py" --include="*.ini" 2>/dev/null | \
  grep -v ".pyc"
```

### Step 4: Ask Colleague Who Created Files (5-30 min)

- When were `new_CDI_inputs/` files generated?
- What settings were used?
- Was CDI intentionally pre-applied?
- Are these files still the current standard?

### Step 5: Make Decision Based on Findings

- **If targets are intentionally CDI-scaled**: Follow "Fix Option 2"
- **If targets should be unscaled**: Follow "Fix Option 1"
- **If files are obsolete**: Determine current standard and regenerate

**Estimated Total Time**: 40-90 minutes (depending on availability of context)

---

## Validation Checklist After Any Fix

After implementing any fix, run this checklist:

- [ ] New targets generated OR configuration updated
- [ ] Re-run full validation (60-bin check):
  ```bash
  python3 validate_mg_cdi_efficiency_consistency.py \
    --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini \
    --unscaled-mg Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root \
    --scaled-map-targets Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root
  ```
- [ ] Confirm output: "SUMMARY: 60/60 checks passed" OR see small residuals (< 1e-5)
- [ ] Check configuration is internally consistent:
  ```bash
  grep -E "map_target_apply_cdi_bc|use_sherpa_shapes|map_input_dir" settings_*.ini
  ```
- [ ] Document what was fixed and why
- [ ] Archive old configuration/targets with timestamp
- [ ] Update team notes on current standard

---

## Expected Outcomes

### If You Regenerate Targets (Fix Option 1)

✓ **Expected Result**: ~60/60 validation checks pass
- Pass yields match to <0.01% (1e-4 rel error)
- Fail yields match to <0.01%
- Efficiencies match to <1e-6 absolute error

✓ **What Changes**: 
- Fitted SFl will be rigorously relative to MG+Py8
- AntiSF expressions will use true unscaled baselines
- Your fit now has clean configuration

### If You Update Configuration (Fix Option 2)

✓ **Expected Result**: Validation still shows ~60/60 checks pass (with CDI applied)
- Same mathematical check, but reference computation applies CDI
- Pass yields match to <0.01%
- Efficiencies match to <1e-6%

✓ **What Changes**:
- Documentation clarifies SFl are MG+CDI-relative
- Configuration now honestly reflects what files contain
- Anyone reading settings will understand CDI is baked in

---

## Risk Assessment

### Risk of Not Fixing

| Impact | Severity | Likelihood |
|--------|----------|-----------|
| Fitted SFl use implicit CDI information | HIGH | HIGH |
| SFl cannot be directly compared to MG+Py8 truth | HIGH | HIGH |
| AntiSF expressions may be numerically unstable | MEDIUM | MEDIUM |
| Closure checks artificially improved | MEDIUM | HIGH |
| Future users inherit confusion | MEDIUM | MEDIUM |

### Risk of Regenerating (Fix Option 1)

| Risk | Mitigation |
|------|-----------|
| Regeneration fails | Roll back to backup, debug genconfig |
| Breaking change affects other analyses | Keep old targets as `new_CDI_inputs_old`, update carefully |
| Long runtime (30-60 min) | Run during off-peak hours |

**Overall**: Low risk with proper backup strategy

---

## Quick Reference: Command Summary

```bash
# FASTEST: Just re-run validation with different understanding
python3 validate_mg_cdi_efficiency_consistency.py \
  --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini \
  --unscaled-mg /data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_MadGraph_run2.root \
  --scaled-map-targets /data/leet/FFTutorial/Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root

# REGENERATE: Complete fix if targets need to be unscaled
cd /data/leet/FFTutorial/myanalysis-fastframes/Fit && \
cp -r Simons_hists/postFastFrames/new_CDI_inputs Simons_hists/postFastFrames/new_CDI_inputs_backup && \
genconfig --settings_file settings_SherpaShapes_MGyields_UnitaryNorm.ini && \
python3 validate_mg_cdi_efficiency_consistency.py --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini

# INVESTIGATE: Understand what's happening
git log --oneline settings_SherpaShapes_MGyields_UnitaryNorm.ini | head -20 && \
stat Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root
```

---

## Sign-Off

Once you've chosen a path and implemented it:

1. Update this roadmap with your decision and outcome
2. Document the fix in a brief memo
3. Archive validation results with timestamps
4. Inform team of configuration clarification (Option 2) or regeneration (Option 1)

