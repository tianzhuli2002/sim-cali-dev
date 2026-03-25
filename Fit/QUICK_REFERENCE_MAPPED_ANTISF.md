# Quick Reference: Mapped AntiSF Feature

## TL;DR — How to Use

To use mapped AntiSF coefficients in your fit, add this line to your settings INI file:

```ini
[special]
use_mapped_efficiency_for_antisf = true
```

That's it! The code automatically determines per-flavor behavior based on your existing mapping configuration.

---

## Will My Fit Need This?

**YES, if:**
- ✅ You're using `map_sherpa_to_mgpy8 = true` (mapping enabled)
- ✅ You want correct unitarity closure on SFl
- ✅ You're mixing pre-mapping source (Sherpa templates) with post-mapping targets (MG yields)

**NO, if:**
- ✅ You're NOT using mapping (`map_sherpa_to_mgpy8 = false`)
- ✅ You want to keep existing behavior (backward compatible default)

---

## Behavior by Configuration

### All Flavors Mapped (Default)
```ini
map_sherpa_to_mgpy8 = true
map_sherpa_to_mgpy8_light_only = false   # (default if not set)
use_mapped_efficiency_for_antisf = true
```
→ b, c, l ALL use mapped AntiSF coefficients

### Light-Only Mapped  
```ini
map_sherpa_to_mgpy8 = true
map_sherpa_to_mgpy8_light_only = true
use_mapped_efficiency_for_antisf = true
```
→ l uses mapped; b, c use legacy EFFMC

### Disabled (Legacy, Backward Compatible)
```ini
use_mapped_efficiency_for_antisf = false   # (default if not set)
```
→ All flavors use pre-mapping Sherpa EFFMC (old behavior)

---

## Generated Config Changes

### Before (Legacy)
```config
NormFactor: AntiSFl_20_50
  Expression: (1-(SFl*{EFFMCL})/(1-sum({EFFMC}))
```

### After (Mapped)
```config
NormFactor: AntiSFl_20_50
  Expression: (1-(SFl*0.023235)-(SFl*0.008806).../(0.965852)
```

Coefficients are now **numeric** and from **mapped targets** instead of placeholders from pre-mapping Sherpa.

---

## Verify It's Working

### Check setting is enabled:
```bash
grep "use_mapped_efficiency_for_antisf" settings.ini
```

### Check generated coefficients are numeric:
```bash
grep "AntiSFl_20_50\|AntiSFb_20_50" config.config | grep "Expression:" | head -2
```

Should show numbers like `0.023235`, NOT placeholders like `{EFFMC}` or `{EFFMCB}`.

---

## Edge Cases

| Scenario | Behavior |
|----------|----------|
| Flag enabled but mapping disabled | Uses legacy (no mapping to map from) |
| Flavor has no mapping | Uses legacy (auto-detected per-flavor) |
| Missing histograms | Falls back to legacy + warning logged |
| CDI scaling enabled | Applied automatically for b/c |
| Efficiency-only mode | Works correctly |

---

## Troubleshooting

**Q: Why is my AntiSF still showing placeholders like `{EFFMC}`?**  
A: Check if `use_mapped_efficiency_for_antisf = true` is in your settings file.

**Q: Will this break my existing fits?**  
A: No, the default is `false` (off), so all existing workflows are unaffected.

**Q: Can I use this with CDI?**  
A: Yes, it works automatically. If `map_target_apply_cdi_bc = true`, CDI scaling is applied.

**Q: Can I use this with light-only mapping?**  
A: Yes, set `map_sherpa_to_mgpy8_light_only = true` and only l will get mapped AntiSF.

---

## Files to Read

- **For technical details:** [ANTISF_MAPPING_IMPLEMENTATION.md](ANTISF_MAPPING_IMPLEMENTATION.md)
- **For test results:** [FLAVOR_AWARE_ANTISF_TEST_RESULTS.md](FLAVOR_AWARE_ANTISF_TEST_RESULTS.md)
- **For completion status:** [ANTISF_IMPLEMENTATION_COMPLETE.md](ANTISF_IMPLEMENTATION_COMPLETE.md)

---

## Example Workflows

### Workflow 1: Sherpa Shapes + MG Yields (All Mapped)
```ini
[special]
fit_name = MyFit_MappedAntiSF
map_sherpa_to_mgpy8 = true
map_sherpa_to_mgpy8_efficiency = false
use_sherpa_shapes_mg_yields = true
use_mapped_efficiency_for_antisf = true  ← Add this
```

### Workflow 2: LCali with Light-Only Mapping
```ini
[special]
fit_name = LCali_LightMapped
map_sherpa_to_mgpy8 = true
map_sherpa_to_mgpy8_efficiency = true
map_sherpa_to_mgpy8_light_only = true
use_mapped_efficiency_for_antisf = true  ← Add this
```

### Workflow 3: Keep Legacy Behavior (No Changes)
```ini
[special]
fit_name = MyFit_Legacy
map_sherpa_to_mgpy8 = true
# Note: NOT adding use_mapped_efficiency_for_antisf
# Falls back to default (false) → legacy EFFMC
```

---

## One-Line Summary

**Add `use_mapped_efficiency_for_antisf = true` to fix AntiSF consistency when using yield mapping.**
