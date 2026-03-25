# AntiSF Mapped Coefficient Implementation

## Overview

The mapped AntiSF coefficient implementation ensures that anti-scale-factor (AntiSF) expressions use pass/fail fractions **consistent with the yield-mapping model** used by the fit, rather than pre-mapping Sherpa efficiencies.

## Problem Solved

**Old behavior (incorrect):**
- Yield mapping: rescales template yields from Sherpa → MG+bkg targets via fixed NormFactors
- AntiSF coefficients: derived from pre-mapping Sherpa efficiencies
- Result: **mathematical inconsistency** — mapping factors and anti-SF use different efficiency bases

**New behavior (correct):**
- AntiSF coefficients: automatically computed from the same target fractions used by mapping
- Consistency: both mapping and anti-SF now use the same yield/efficiency model
- Backward compatible: legacy mode available if needed

## Implementation

### Settings Flags

**Global Control:**
```ini
[special]
# Master flag: enable mapped-coefficient AntiSF for all qualifying flavours
use_mapped_efficiency_for_antisf = true

# Existing mapping flags (determine which flavours get mapped):
map_sherpa_to_mgpy8 = true
map_sherpa_to_mgpy8_exact_region_factors = true
use_sherpa_shapes_mg_yields = true

# Optional: restrict mapping to light only
# map_sherpa_to_mgpy8_light_only = false

# Optional: apply CDI scaling when computing mapping targets
map_target_apply_cdi_bc = false
```

### Flavor-Specific Logic

The implementation includes `_should_use_mapped_antisf_for_flavour(args, flavour)` which determines whether each flavor should use mapped vs. legacy AntiSF:

```python
def _should_use_mapped_antisf_for_flavour(args, flavour):
    """Determine if a flavour should use mapped AntiSF coefficients."""
    
    # Global flag must be enabled
    if not getattr(args, "use_mapped_efficiency_for_antisf", False):
        return False
    
    # Mapping must be enabled at all
    if not getattr(args, "map_sherpa_to_mgpy8", False):
        return False
    
    # If light-only mode, only 'l' gets mapped AntiSF
    if getattr(args, "map_sherpa_to_mgpy8_light_only", False):
        return flavour == "l"
    
    # Otherwise, all flavours that would be mapped get mapped AntiSF
    return True
```

### Scenarios

#### Scenario 1: All Flavours Mapped (Current)
```ini
use_mapped_efficiency_for_antisf = true
map_sherpa_to_mgpy8 = true
# map_sherpa_to_mgpy8_light_only = false  [default: not set]
```
**Result:** b, c, l all use mapped AntiSF coefficients
```
AntiSFb: (1 - SFb*0.036410 - ... ) / 0.511461   [mapped MG+bkg target fractions]
AntiSFc: (1 - SFc*0.134360 - ... ) / 0.699036   [mapped MG+bkg target fractions]
AntiSFl: (1 - SFl*0.023356 - ... ) / 0.965644   [mapped MG+bkg target fractions]
```

#### Scenario 2: Light Only Mapped
```ini
use_mapped_efficiency_for_antisf = true
map_sherpa_to_mgpy8 = true
map_sherpa_to_mgpy8_light_only = true
```
**Result:** Only l uses mapped AntiSF; b, c use legacy pre-mapping EFFMC
```
AntiSFb: (1 - SFb*{EFFMC_b_90} - ... ) / {1-sum(EFFMC_b)}   [pre-mapping Sherpa EFFMC]
AntiSFc: (1 - SFc*{EFFMC_c_90} - ... ) / {1-sum(EFFMC_c)}   [pre-mapping Sherpa EFFMC]
AntiSFl: (1 - SFl*0.023356 - ... ) / 0.965644               [mapped MG+bkg target fractions]
```

#### Scenario 3: Mapped AntiSF Disabled
```ini
use_mapped_efficiency_for_antisf = false
map_sherpa_to_mgpy8 = true
```
**Result:** All flavours use legacy pre-mapping EFFMC, regardless of mapping configuration
```
AntiSF*: (1 - SF*{EFFMC_*} - ... ) / {1-sum(EFFMC_*)}   [pre-mapping Sherpa EFFMC]
```

## Technical Details

### Coefficient Computation

When `use_mapped_eff=True` for a flavour, `_build_mapping_target_fractions_for_antisf()`:

1. Resolves mapping source (Sherpa) and target (MG+bkg if enabled) tokens
2. Reads pass/fail yields from both source and target histograms
3. Optionally applies CDI scaling for b/c if `map_target_apply_cdi_bc=True`
4. Computes fractions: `pass_frac[wp] = n_pass_target[wp] / n_tot_target`
5. Returns embedded numeric coefficients (e.g., 0.036410) instead of placeholders

### Fallback Behavior

If mapped coefficient computation fails:
- Logs warning with failure details
- Automatically reverts to pre-mapping EFFMC path for that flavor
- Fit continues (no fatal error)

## Generated Config Example

With the current settings (all flavours mapped):

```config
NormFactor: AntiSFb_20_50
  Expression: (1-(SFb_pcbt90_20_50*0.036410)-(SFb_pcbt85_20_50*0.057464)-(SFb_pcbt77_20_50*0.046731)-(SFb_pcbt70_20_50*0.031187)-(SFb_pcbt65_20_50*0.316747))/(0.511461):...

NormFactor: AntiSFc_20_50
  Expression: (1-(SFc_pcbt90_20_50*0.134360)-(SFc_pcbt85_20_50*0.110305)-(SFc_pcbt77_20_50*0.035739)-(SFc_pcbt70_20_50*0.010255)-(SFc_pcbt65_20_50*0.010304))/(0.699036):...

NormFactor: AntiSFl_20_50
  Expression: (1-(SFl_pcbt90_20_50*0.023356)-(SFl_pcbt85_20_50*0.008873)-(SFl_pcbt77_20_50*0.001569)-(SFl_pcbt70_20_50*0.000341)-(SFl_pcbt65_20_50*0.000217))/(0.965644):...
```

All coefficients are now numerically embedded from mapped targets, ensuring:
- **Unitarity closure:** AntiSF maintains efficiency constraint under SF variations
- **Model consistency:** same yield fractions used in mapping and anti-tag expression
- **Correctness:** SFl no longer affected by pre-vs-post-mapping inconsistency

## Files Modified

1. **Fit/src/config_tools/arguments_utils.py**
   - Added: `use_mapped_efficiency_for_antisf` settings flag parsing

2. **Fit/src/config_tools/line_filler.py**
   - Added: `_should_use_mapped_antisf_for_flavour()` — flavor-aware decision logic
   - Added: `_build_mapping_target_fractions_for_antisf()` — mapped coefficient computation
   - Modified: `get_antiSF_pcbt()` — integrates flavor-specific check

3. **Fit/settings_SherpaShapes_MGyields_UnitaryNorm.ini**
   - Added: `use_mapped_efficiency_for_antisf = true`

## Verification

To verify the implementation:

1. **Check coefficients changed:**
   ```bash
   grep "AntiSFb_20_50\|AntiSFc_20_50\|AntiSFl_20_50" config.config | head -3
   ```
   Coefficients should be numeric (e.g., 0.036410) not placeholders (e.g., {EFFMC}).

2. **Test light-only mapping:**
   ```ini
   map_sherpa_to_mgpy8_light_only = true
   use_mapped_efficiency_for_antisf = true
   ```
   Regenerate config; b/c should emit legacy `{EFFMC}` placeholders, l should emit numeric coefficients.

3. **Compare fit results:**
   - Run fit with `use_mapped_efficiency_for_antisf = true` vs. `false`
   - Compare SFl stability and Norm_l closure
   - Mapped mode should show improved unitarity closure

## Future Enhancements

- **Per-pT-bin diagnostics:** Log mapped fractions used per WP/pT to audit AntiSF construction
- **Norm_b/c strategy:** Test fixed vs. floating Norm under mapped AntiSF to isolate impact
- **CDI integration:** Validate that CDI-scaled AntiSF maintains proper heavy-flavor discrimination
