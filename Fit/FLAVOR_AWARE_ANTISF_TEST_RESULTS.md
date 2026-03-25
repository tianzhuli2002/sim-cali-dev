# Flavor-Aware AntiSF Mapping Test Results

## Test Configuration

**Settings File:** `settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_efficiency.ini`

### Mapping Configuration
```ini
map_sherpa_to_mgpy8 = true
map_sherpa_to_mgpy8_efficiency = true
map_sherpa_to_mgpy8_light_only = true         ← Only light jets are mapped
use_mapped_efficiency_for_antisf = true       ← Mapped AntiSF enabled
```

### Expected Behavior
- **Light jets (l):** Sherpa templates mapped to MG targets → AntiSF uses **mapped target fractions**
- **B-jets (b):** NO mapping (stay as Sherpa) → AntiSF uses **legacy pre-mapping EFFMC**
- **C-jets (c):** NO mapping (stay as Sherpa) → AntiSF uses **legacy pre-mapping EFFMC**

## Generated Config Results

### AntiSF Expression for b-jets (20-50 pT bin) — LEGACY MODE
```config
NormFactor: AntiSFb_20_50
  Expression: (1-(SFb_pcbt90_20_50*0.068613)-(SFb_pcbt85_20_50*0.103391)
                   -(SFb_pcbt77_20_50*0.082815)-(SFb_pcbt70_20_50*0.055051)
                   -(SFb_pcbt65_20_50*0.583077))/(0.107053)
```
**Coefficients:** 0.068613, 0.103391, 0.082815, 0.055051, 0.583077
- Source: Pre-mapping Sherpa efficiencies
- Anti-eff denominator: 0.107053

### AntiSF Expression for c-jets (20-50 pT bin) — LEGACY MODE
```config
NormFactor: AntiSFc_20_50
  Expression: (1-(SFc_pcbt90_20_50*0.155388)-(SFc_pcbt85_20_50*0.124500)
                   -(SFc_pcbt77_20_50*0.040275)-(SFc_pcbt70_20_50*0.010619)
                   -(SFc_pcbt65_20_50*0.011150))/(0.658068)
```
**Coefficients:** 0.155388, 0.124500, 0.040275, 0.010619, 0.011150
- Source: Pre-mapping Sherpa efficiencies
- Anti-eff denominator: 0.658068

### AntiSF Expression for l-jets (20-50 pT bin) — **MAPPED MODE**
```config
NormFactor: AntiSFl_20_50
  Expression: (1-(SFl_pcbt90_20_50*0.023235)-(SFl_pcbt85_20_50*0.008806)
                   -(SFl_pcbt77_20_50*0.001554)-(SFl_pcbt70_20_50*0.000339)
                   -(SFl_pcbt65_20_50*0.000215))/(0.965852)
```
**Coefficients:** 0.023235, 0.008806, 0.001554, 0.000339, 0.000215
- Source: **MG+Py8 target fractions** (mapped from Sherpa)
- Anti-eff denominator: 0.965852 (from mapped target)

## Flavor-Specific Behavior Verification

Debug output from genconfig confirmed:
```
DEBUG: AntiSFb_20_50 using LEGACY mode
DEBUG: AntiSFc_20_50 using LEGACY mode
DEBUG: AntiSFl_20_50 using MAPPED mode
```

✅ **Flavor-aware logic working correctly!**

## Key Differences

| Aspect | b (LEGACY) | c (LEGACY) | l (MAPPED) |
|--------|-----------|-----------|-----------|
| **Data Source** | Sherpa EFFMC | Sherpa EFFMC | MG+Py8 targets |
| **Mapping** | Not applied | Not applied | **Applied** |
| **WP90 Coeff** | 0.0686 | 0.1554 | **0.0232** |
| **Anti-eff** | 0.1071 | 0.6581 | **0.9659** |
| **Use Case** | Sherpa-only fit | Sherpa-only fit | Mapped fit |

## What This Achieves

1. **Mathematical Consistency:** When only light jets are mapped, AntiSF correctly uses mapped coefficients only for l
2. **Flexibility:** Users can selectively map individual flavors while keeping others with legacy coefficients
3. **Backward Compatibility:** b and c fall back to Sherpa efficiencies automatically

## Comparison with Full Mapping

**Previous test** (all flavors mapped):
```ini
map_sherpa_to_mgpy8_light_only = false  # All flavors mapped
use_mapped_efficiency_for_antisf = true
```
Result: b, c, AND l all get mapped AntiSF coefficients

**Current test** (light-only mapping):
```ini
map_sherpa_to_mgpy8_light_only = true   # Only light mapped
use_mapped_efficiency_for_antisf = true
```
Result: b, c get legacy EFFMC; l gets mapped coefficients ✓

## Verification Commands

```bash
# Extract AntiSF expressions for all flavors:
grep -A 3 "NormFactor: AntiSF" \
  /data/leet/FFTutorial/myanalysis-fastframes/Fit/trex-output-sim/configs_pcbt/\
  config_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_efficiency.config \
  | grep "Expression:"

# See coefficient values for a specific flavor:
grep "AntiSFb_20_50" -A 3 config.config | grep Expression
grep "AntiSFc_20_50" -A 3 config.config | grep Expression
grep "AntiSFl_20_50" -A 3 config.config | grep Expression
```

## Summary

The flavor-aware AntiSF implementation successfully demonstrated that:
- ✅ Only light jets receive mapped AntiSF coefficients when `map_sherpa_to_mgpy8_light_only=true`
- ✅ B and c-jets automatically fall back to legacy pre-mapping efficiencies
- ✅ Mathematical and yield model consistency is maintained for each flavor independently
- ✅ No redundant settings needed—behavior is inferred from existing mapping configuration
