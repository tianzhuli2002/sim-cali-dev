# KEY INSIGHT: Your Configuration is Sherpa→MG+CDI Mapping

## The Setup

Your `settings_SherpaShapes_MGyields_UnitaryNorm.ini` implements:

```
Source (Template):          Unscaled Sherpa (Zll_Z_jets + backgrounds)
↓ [Mapping]
Targets:                   Scaled MG+CDI (Zll_Z_jets_MadGraph + scaled backgrounds)
```

## Why CDI Scaling Matters

- **For b/c-jets**: CDI efficiency = Sherpa efficiency (at nominal WP 77%)
  - But scaled yields are **higher** (5-15% boost from CDI)
  - This is because CDI = upweighting high-pT b-tags in the training
  
- **For light-jets**: CDI efficiency < Sherpa efficiency (suppression)
  - Light rejection stays similar, but reach improves
  - This is the "physics improvement" of moving to CDI

## Validation Approach

Don't compare **pass/fail yields** directly (they'll differ due to CDI).  
Compare **efficiencies**: If the mapping is correct, efficiency structure should be preserved.

$$\varepsilon_{\text{Sherpa}} \stackrel{?}{≈} \varepsilon_{\text{Target}} \text{ (within 0.1%)}$$

## Your Validation Files

- **Source**: `/data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt/Zll_Z_jets_run2.root`
- **Targets**: `/data/leet/FFTutorial/Simons_hists/postFastFrames/new_CDI_inputs/splitByPt/Zll_Z_jets_MadGraph_run2.root`
- **Script**: `validate_mg_cdi_efficiency_consistency.py` (in Fit/)

## What Passing Validation Means

✓ Efficiency relationships preserved during Sherpa→MG+CDI mapping  
✓ Scaled targets are internally consistent with source  
✓ Your fit configuration correctly implements the model you intend  

## What Failing Validation Could Mean

✗ Backgrounds handled inconsistently between source and targets  
✗ CDI applied with different settings in targets  
✗ Targets generated with out-of-date configuration  

---

**Bottom line**: Run the validation with the command in VALIDATION_UPDATED_README.md to confirm the mapping is working as intended before proceeding with the fit.
