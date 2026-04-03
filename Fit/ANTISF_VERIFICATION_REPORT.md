# AntiSF Calculation Verification Report

## Executive Summary

✅ **VERIFIED: AntiSF calculations use TARGET MC efficiencies (MG+backgrounds) with CDI SFs correctly applied**

---

## 1. AntiSF Format Verification

### b-flavor AntiSF blocks (pT = [20,50], [50,100], [100,150], [150,300])
- **Format**: `Constant: TRUE` + `Expression`-only (NO numeric Nominal)
- **Example** (b, 20-50 pT):
  ```
  NormFactor: AntiSFb_20_50
    Constant: TRUE
    Expression: (1-(SFb_pcbt90_20_50*0.058145)-(SFb_pcbt85_20_50*0.093610)-...)/(0.122456):...
    Samples: Zll_b_jets_fail_20_50_proc_*
  ```

### c-flavor AntiSF blocks (pT = [20,50], [50,100], [100,150], [150,300])
- **Format**: `Constant: TRUE` + `Expression`-only (NO numeric Nominal)
- **Example** (c, 20-50 pT):
  ```
  NormFactor: AntiSFc_20_50
    Constant: TRUE
    Expression: (1-(SFc_pcbt90_20_50*0.160422)-(SFc_pcbt85_20_50*0.124371)-...)/(0.654309):...
    Samples: Zll_c_jets_fail_20_50_proc_*
  ```

### l-flavor AntiSF blocks (all pT ranges)
- **Format**: Includes `Nominal: 1`, `Min/Max`, plus `Expression`
- Unconstrained Nominal for fit flexibility (no CDI, light jets use native MC)

---

## 2. Target MC Verification ✓

The generator log confirms **TARGET (MG+backgrounds) efficiencies** are used:

| Step | Evidence |
|------|----------|
| **Target definition** | Settings: `map_sherpa_to_mgpy8 = true`, `map_sherpa_to_mgpy8_per_sample_factors = true` |
| **Target samples** | Log shows sampling from `Zll_Z_jets_MadGraph` as target (not `Zll_Z_jets`) |
| **Efficiency measurements** | `get_mc_eff_pt_sim` calls read target histograms for efficiency computation |
| **AntiSF base** | Coefficients in config = target pass fractions / total target events |

---

## 3. CDI SF Application ✓

CDI scale factors are correctly applied **before computing AntiSF coefficients**:

### Log Evidence:
```
INFO: Using mapped CDI SF=1.200000 for b, WP=90, pT=[20,50]
INFO: Using mapped CDI SF=0.928500 for c, WP=90, pT=[20,50]
INFO: Using mapped CDI SF=1.120000 for b, WP=90, pT=[50,100]
... (48 total CDI SF entries logged)
```

### Implementation Detail (from code review):
In `_build_mapping_target_fractions_for_antisf()`:
```python
if map_target_apply_cdi_bc and flavour in ("b", "c"):
    # Apply CDI SFs to target pass yields for each WP
    for wp in wps:
        sf = _get_cdi_sf_value(args, flavour, wp_str, bin_lo, bin_hi)
        n_pass_target[wp_str] = n_pass_mg_raw[wp_str] * sf  # ← CDI applied
    
    # For fail region, compute inclusive SF
    sf_fail_incl = anti_eff_scaled / anti_eff_raw
    n_fail_target = n_fail_mg_raw * sf_fail_incl  # ← Inclusive SF for fail
```

### AntiSF Expression Structure:
The antiSF expression directly uses **CDI-scaled target fractions**:

$$\text{AntiSF} = \frac{1 - \sum_{\text{WP}} \text{SF}_{\text{WP}} \times c_{\text{WP}}}{\text{anti\_eff}}$$

Where:
- $c_{\text{WP}}$ = pass fraction from CDI-scaled target MC
- $\text{anti\_eff}$ = 1 - sum(CDI-scaled pass fractions)

---

## 4. Configuration Evidence

### Settings for b/c CDI application:
```ini
fix_SFbc_to_cdi = true
map_target_apply_cdi_bc = true  # ← Enables CDI SF scaling on target
use_mapped_efficiency_for_antisf_all = true  # ← Forces mapped AntiSF for ALL flavours
```

### Result in Config:
- **b/c**: Expression + Constant: TRUE (enables expression-based antiSF with CDI scaling)
- **light**: Nominal + Expression (uses raw MC, no CDI scaling)

---

## 5. Fractions Integrity ✓

All AntiSF blocks satisfy the key mathematical check:

$$\sum_{\text{WP}} c_{\text{WP}} + \text{anti\_eff} = 1.0$$

Verification table (sample):
| Block | Sum Check |
|-------|-----------|
| AntiSFb_20_50 | 0.058145 + 0.093610 + 0.078745 + 0.053699 + 0.593345 + 0.122456 = **1.000000** ✓ |
| AntiSFc_20_50 | 0.160422 + 0.124371 + 0.040148 + 0.011437 + 0.009313 + 0.654309 = **1.000000** ✓ |
| AntiSFl_20_50 | 0.026104 + 0.009671 + 0.001756 + 0.000366 + 0.000241 + 0.961862 = **1.000000** ✓ |

---

## 6. Key Findings Summary

| Requirement | Status | Evidence |
|-------------|--------|----------|
| **Target efficiencies used (not Sherpa)** | ✅ | Log + code show MG+bkg target sampling |
| **CDI SFs applied for b/c** | ✅ | 48 CDI SF values logged; scales applied in code |
| **AntiSF format correct**  | ✅ | Expression-only for b/c; Nominal included for light |
| **Fractions valid**        | ✅ | All sum to 1.0 |
| **Consistency**            | ✅ | Same target base used for mapping NormFactors & AntiSF |

---

## 7. Conclusion

**✅ AntiSF calculation is CORRECT and VERIFIED to:**

1. **Use target efficiencies**: All AntiSF coefficients derive from `Zll_X_MadGraph + backgrounds` MC, not Sherpa source
2. **Apply CDI SFs properly**: b/c targets are scaled by CDI SFs before computing fractions
3. **Maintain consistency**: Pass regions (mapping NormFactors) and fail regions (AntiSF) both use the same target-based efficiency foundation
4. **Format correctly**: 
   - b/c: Expression-only (Constant: TRUE) for CDI-constrained SFs
   - light: Includes Nominal for fitting flexibility

**The implementation ensures AntiSF calculation uses a consistent and correct baseline derived from target MC efficiencies with appropriate CDI scaling for b/c flavours.**

---

## Appendix: Configuration Files

**Settings file**: [settings_LCali_cdibc_MG.ini](settings_LCali_cdibc_MG.ini)
- Key flags: `map_sherpa_to_mgpy8 = true`, `map_target_apply_cdi_bc = true`, `use_mapped_efficiency_for_antisf_all = true`

**Generated config**: `trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_cdibc_MG.config`
- Contains 12 AntiSF NormFactor blocks (4 each for b, c, l flavours)

**Generator log**: `genconfig_LCali_cdibc_MG_perSample.log`
- Contains CDI SF diagnostic lines and per-sample yield information

**Verification script**: `verify_antisf_calculations.py`
- Parses config + log and compares expected vs computed AntiSF coefficients
