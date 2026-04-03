# Official Parity Gap Report (Machine-Checked)

Date: 2026-03-31
Scope: GN2v01 Continuous light calibration config generation in this repository, compared to official workflow expectations provided in the project context.

## 1) Concrete Patch Set Applied

Files changed:
- src/config_tools/arguments_utils.py
- src/config_tools/line_filler.py

Settings support added:
- special.use_official_delta_mode (bool, default false)

Behavior now:
- use_SFl_delta_PCBT=false:
  - Legacy direct SFl_pcbt65_* block generation.
- use_SFl_delta_PCBT=true and use_official_delta_mode=false:
  - Relative mode: SFl65_effective = SFl70 * SFl65_delta.
  - AntiSFl expressions reference SFl65_effective.
- use_SFl_delta_PCBT=true and use_official_delta_mode=true:
  - Official-like nominal mode: SFl65 fixed directly to 1.0 (Min=Max=Nominal=1, Constant=TRUE).

Also fixed:
- Derived SFl65 is excluded from POI list whenever delta mode is enabled.
- AntiSFl parameter references are now internally consistent with generated light-SF symbols.

## 2) Generated Config Evidence (post-patch)

Configs checked:
- trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_cdibc_MG_premapped_deltaOn.config
- trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_cdibc_MG_premapped_deltaOff.config
- trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_cdibc_MG_premapped_officialDelta.config

### POI behavior
- deltaOn POI excludes SFl_pcbt65_* (correct for derived parameter handling).
- officialDelta POI excludes SFl_pcbt65_* (correct for fixed/non-POI handling).
- deltaOff POI includes SFl_pcbt65_* (expected non-derived mode).

### Light 65 parameterization
- deltaOn (relative mode):
  - SFl_pcbt65_20_50_delta exists.
  - SFl_pcbt65_20_50_effective exists.
  - AntiSFl_20_50 expression uses SFl_pcbt65_20_50_effective.
- officialDelta:
  - SFl_pcbt65_20_50 is directly fixed:
    - Nominal: 1.0
    - Min: 1.0
    - Max: 1.0
    - Constant: TRUE

### b/c fixed-to-CDI integrity
- Verified after patch:
  - SFb/SFc blocks in checked configs: 40
  - Constant TRUE among SFb/SFc: 40/40

## 3) Strict Parity Checklist (Pass/Fail)

Legend:
- PASS = implemented and verified in generated config behavior.
- PARTIAL = implemented but still differs from official or needs external stage.
- FAIL = not yet implemented.

| Item | Status | Notes |
|---|---|---|
| 6 exclusive continuous bins | PASS | Region model structure remains aligned. |
| b/c SF fixed to calibration values | PASS | SFb/SFc remain Constant=TRUE and CDI-backed. |
| Fail-bin AntiSF via unitarity expression | PASS | AntiSFl/AntiSFb/AntiSFc expression model present. |
| Remove derived SFl65 from POI | PASS | Implemented for delta-enabled modes. |
| Relative delta mode (optional) | PASS | Implemented and now internally consistent. |
| Official-like delta mode (fix SFl65 directly) | PASS | Added as use_official_delta_mode=true. |
| MCstat threshold 0.02 + Gaussian | PASS (config-level) | Existing generated config uses MCstatThreshold=0.02 and GAUSSIAN. |
| FT_EFF_Delta propagated as official results/CDI component | FAIL | Requires post-fit results/CDI export step. |
| Official fit-option matrix parity (NOM/MC_STAT/DATA_STAT/CSF/BSF/TRK) | FAIL | Requires run-control and post-fit decomposition workflow parity. |
| FixedCut SF histogram output parity | FAIL | Needs explicit post-fit fixed-cut derivation pipeline. |
| Full template-systematic parity (TRK_*) | FAIL | Not fully reproduced in this local generation chain. |

## 4) Why Differences Can Still Remain vs Official

Even after this patch set, differences can still come from:
- Missing FT_EFF_Delta category in final uncertainty propagation/CDI output.
- Missing fit-option decomposition parity (MC_STAT, DATA_STAT, CSF/BSF, TRK variants).
- Differences in post-fit fixed-cut reconstruction and reporting.
- Differences in full systematic inventory and nuisance freeze/shift semantics.
- pT-binning and CDI mapping treatment differences already documented in project context.

## 5) Minimal Next Changes for Fuller Official Equivalence

Priority A (must for claims of official-like uncertainty reporting):
1. Implement FT_EFF_Delta in post-fit export (TagBin6 light in Continuous).
2. Add/validate MC_STAT and DATA_STAT workflows with expected nuisance treatment.

Priority B:
1. Implement fixed-cut SF derivation and histogram export parity.
2. Add generator/charm/BSF/TRK uncertainty decomposition outputs in final reporting.

## 6) Quick Reproduction Commands

From Fit directory:

```bash
python3 -m config_tools.generate_config --settings /data/leet/FFTutorial/myanalysis-fastframes/Fit/settings_LCali_cdibc_MG_premapped_delta_on.ini
python3 -m config_tools.generate_config --settings /data/leet/FFTutorial/myanalysis-fastframes/Fit/settings_LCali_cdibc_MG_premapped_delta_off.ini
python3 -m config_tools.generate_config --settings /data/leet/FFTutorial/myanalysis-fastframes/Fit/settings_LCali_cdibc_MG_premapped_official_delta.ini
```

POI and light-65 quick checks:

```bash
grep -n '^  POI:' trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_cdibc_MG_premapped_deltaOn.config
grep -n 'NormFactor: SFl_pcbt65_20_50' trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_cdibc_MG_premapped_officialDelta.config
```
