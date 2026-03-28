# Validation Framework - UPDATED FOR SHERPA→MG+CDI MAPPING

**Status**: ✅ Updated to match actual configuration  
**Date**: 26 March 2026

---

## Your Setup

- **Source (Template)**: Unscaled Sherpa (Zll_Z_jets) + unscaled backgrounds
- **Targets (Mapping)**: Scaled MG+CDI + scaled backgrounds  
- **Goal**: Validate that **efficiency is preserved** across the Sherpa→MG+CDI mapping

---

## What the Validation Does

For each (flavour, WP, pT bin):

1. **Read unscaled Sherpa source**: Get pass/fail yields from Zll_Z_jets_run2.root + backgrounds
2. **Read scaled MG+CDI targets**: Get pass/fail yields from new_CDI_inputs/Zll_Z_jets_MadGraph_run2.root
3. **Compute efficiencies**: 
   - $\varepsilon_{\text{Sherpa}} = \frac{N_{\text{pass}}^{\text{Sherpa}}}{N_{\text{pass}}^{\text{Sherpa}} + N_{\text{fail}}^{\text{Sherpa}}}$
   - $\varepsilon_{\text{Target}} = \frac{N_{\text{pass}}^{\text{Target}}}{N_{\text{pass}}^{\text{Target}} + N_{\text{fail}}^{\text{Target}}}$
4. **Check preservation**: $|\varepsilon_{\text{Sherpa}} - \varepsilon_{\text{Target}}| < 10^{-3}$ (0.1% tolerance)

**Why this matters**: The mapping should preserve efficiency structure. If efficiencies differ significantly, the mapping is distorting the physics.

---

## Command to Run

```bash
cd /data/leet/FFTutorial/myanalysis-fastframes/Fit

python3 validate_mg_cdi_efficiency_consistency.py \
  --settings settings_SherpaShapes_MGyields_UnitaryNorm.ini \
  --sherpa-source /data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_run2.root \
  --mg-cdi-targets /data/leet/FFTutorial/Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root \
  --pt-bins "20,50;50,100;100,150;150,300" \
  --wps "90,85,77,70,65" \
  --flavours "b,c,light" \
  --max-rows 100 | tee validation_sherpa_to_mg_cdi.txt
```

---

## Expected Output

```
==================================================
SHERPA→MG+CDI MAPPING EFFICIENCY PRESERVATION CHECK
==================================================

Configuration:
  map_target_apply_cdi_bc: False
  use_sherpa_shapes_mg_yields: True

For each (flavour, WP, pT bin):
  1. Read unscaled Sherpa + unscaled backgrounds (source)
  2. Read scaled MG+CDI + scaled backgrounds (targets)
  3. Compute efficiencies: ε_sherpa and ε_target
  4. Check: pass/fail/efficiency relationships preserved

==================================================

RESULTS (pass/fail/efficiency consistency):
------------------------------------------------------
Flav   WP   pT           Pass_Sherpa      Pass_Target       Ratio        Match 
------------------------------------------------------
b      90   20-50              XXXX.XX       XXXX.XX         X.XXX        ✓/✗
...

SUMMARY: N/60 checks passed (efficiency diff < 1e-3)
```

---

## Interpreting Results

### All (or Most) Checks Pass ✓

**Good news**: Sherpa→MG+CDI mapping preserves efficiency structure correctly.

**What it means**:
- Scaled targets are internally consistent
- Efficiency relationships are preserved during mapping
- Your fit configuration is sound

### Some/All Checks Fail ✗

**Potential issues**:
1. Backgrounds not handled consistently between source and targets
2. CDI scaling applied inconsistently
3. Targets were generated with different settings than current config
4. Pass/fail definitions differ between source and targets

**Action**: 
- Look at which (flavour, WP, pT) combinations fail
- Check if pattern is systematic (all b-jets, specific WPs, etc.)
- Investigate background inclusion ratio

---

## Output Columns Explained

| Column | Meaning |
|--------|---------|
| Flav | Jet flavour (b, c, light) |
| WP | Working point (90, 85, 77, 70, 65) |
| pT | pT bin (20-50, 50-100, 100-150, 150-300 GeV) |
| Pass_Sherpa | Pass yields in Sherpa source |
| Pass_Target | Pass yields in scaled targets |
| Ratio | Pass_Target / Pass_Sherpa (should be close to 1.0 if backgrounds same) |
| Match | ✓ if efficiency preserved, ✗ if not |

---

## Efficiency vs Pass/Fail Ratios

**Note**: The pass/fail ratios will likely NOT be 1.0 because:
- CDI scales pass regions for b/c but not light
- This causes pass yields to increase by 5-15% for b-jets
- **But efficiencies should still match** if mapping is correct

What matters is **efficiency preservation**, not pass/fail matching.

---

## Next Steps

1. **Run the validation** using command above
2. **Check results**: 
   - If ≥55/60 pass → configuration is good, proceed with fit
   - If <55/60 pass → investigate failure pattern
3. **If failures**: 
   - Check target generation was done with current settings
   - Verify background inclusion is consistent
   - Check CDI versions match

---

## Files Involved

| File | Role |
|------|------|
| `validate_mg_cdi_efficiency_consistency.py` | Validation tool |
| `Zll_Z_jets_run2.root` (splitByPt/) | Sherpa source (unscaled + bkg) |
| `Zll_Z_jets_MadGraph_run2.root` (new_CDI_inputs/splitByPt/) | MG+CDI targets (scaled + bkg) |
| `settings_SherpaShapes_MGyields_UnitaryNorm.ini` | Configuration |

