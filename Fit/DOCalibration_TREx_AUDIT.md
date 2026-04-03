<!-- markdownlint-disable MD024 MD060 -->

# DoCalibration vs TRExFitter Audit

This note records the exact parameter-level comparison between the official `DoCalibration` workflow under `/data/leet/ljets_ZJet/DoCalibration` and the current TREx-based light-jet calibration workflow in `FFTutorial/myanalysis-fastframes/Fit`.

## What was verified

- The premapped Z+jets file and the pure MG Z+jets file give the same efficiencies to machine precision for all tested flavour/WP/pT combinations.
- The TREx config `config_PCBT_HyPER_LCali_cdibc_MG_premapped.config` uses the premapped sample `Zll_Z_jets_MAPPED_to_MG_run2` and disables internal remapping.
- The generated b-jet and c-jet fixed values are taken from the CDI lookup path in `src/config_tools/line_filler.py` via `_get_cdi_sf_value(...)`.
- The generated b/c values in the config match the CDI lookup values exactly for every bin/WP checked.

## Numerical checks performed

### 1. Premapped Z+jets vs MG Z+jets efficiencies

For flavours `l`, `c`, `b`, WPs `90, 85, 77, 70, 65`, and pT bins `20-50, 50-100, 100-150, 150-300`, I compared:

$$
\epsilon = \frac{N_{\mathrm{pass}}}{N_{\mathrm{pass}} + N_{\mathrm{fail}}}
$$

from the premapped ROOT file and the pure MG ROOT file.

Result:

- checked combinations: `60`
- maximum absolute difference: `1.110223024625e-16`

Conclusion: the premapped and MG efficiencies are identical to floating-point precision.

### 2. CDI fixed b/c values vs generated config values

I compared every `SFb_pcbt*` and `SFc_pcbt*` `Nominal:` value in the generated config against the generator's CDI lookup helper `_get_cdi_sf_value(...)`.

Result:

- every checked b/c value matched exactly
- maximum difference: `0.0`

Conclusion: the config's fixed b/c SFs are literal CDI values, not approximations.

## Official counterpart map

The closest official symbols in `/data/leet/ljets_ZJet/DoCalibration` are:

- `BuildWS.cxx`: computes `Eff_MC_TagBin*` and builds the likelihood terms.
- `DoFit.cxx`: applies the fit constraints, delta handling, FixedCut formulas, and heavy-flavour fixed settings.
- `DoResults.cxx`: emits CDI-style central values and systematic text output.

For the direct Continuous tagger, the relevant official objects are:

- `SF_Neg_TagBin{i}_{l,b,c}` for tag bins `1..6`
- `Eff_MC_TagBin{i}_{l,b,c}`
- `SF_Neg_FixedCut_{l,b,c}[i]`
- `Scale`, `f_b`, `f_c`
- `SF_Neg_TagBin1_{l,b,c}` unitarity expression

## TREx parameter inventory

### A. Heavy-flavour fixed SFs

These are all `Constant: TRUE` in the generated config and are set through the CDI path in the generator.

#### pT bin 20-50

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `SFb_pcbt90_20_50` | 1.2 | fixed | `SF_Neg_TagBin2_b` | direct tagger, CDI-fixed |
| `SFb_pcbt85_20_50` | 1.14 | fixed | `SF_Neg_TagBin3_b` | direct tagger, CDI-fixed |
| `SFb_pcbt77_20_50` | 1.06 | fixed | `SF_Neg_TagBin4_b` | direct tagger, CDI-fixed |
| `SFb_pcbt70_20_50` | 1.04 | fixed | `SF_Neg_TagBin5_b` | direct tagger, CDI-fixed |
| `SFb_pcbt65_20_50` | 0.96 | fixed | `SF_Neg_TagBin6_b` | direct tagger, CDI-fixed |
| `SFc_pcbt90_20_50` | 0.9285 | fixed | `SF_Neg_TagBin2_c` | direct tagger, CDI-fixed |
| `SFc_pcbt85_20_50` | 0.9729 | fixed | `SF_Neg_TagBin3_c` | direct tagger, CDI-fixed |
| `SFc_pcbt77_20_50` | 0.9931 | fixed | `SF_Neg_TagBin4_c` | direct tagger, CDI-fixed |
| `SFc_pcbt70_20_50` | 0.8549 | fixed | `SF_Neg_TagBin5_c` | direct tagger, CDI-fixed |
| `SFc_pcbt65_20_50` | 1.2365 | fixed | `SF_Neg_TagBin6_c` | direct tagger, CDI-fixed |

#### pT bin 50-100

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `SFb_pcbt90_50_100` | 1.12 | fixed | `SF_Neg_TagBin2_b` | direct tagger, CDI-fixed |
| `SFb_pcbt85_50_100` | 1.07 | fixed | `SF_Neg_TagBin3_b` | direct tagger, CDI-fixed |
| `SFb_pcbt77_50_100` | 1.05 | fixed | `SF_Neg_TagBin4_b` | direct tagger, CDI-fixed |
| `SFb_pcbt70_50_100` | 1.0 | fixed | `SF_Neg_TagBin5_b` | direct tagger, CDI-fixed |
| `SFb_pcbt65_50_100` | 0.96 | fixed | `SF_Neg_TagBin6_b` | direct tagger, CDI-fixed |
| `SFc_pcbt90_50_100` | 1.025 | fixed | `SF_Neg_TagBin2_c` | direct tagger, CDI-fixed |
| `SFc_pcbt85_50_100` | 1.0456 | fixed | `SF_Neg_TagBin3_c` | direct tagger, CDI-fixed |
| `SFc_pcbt77_50_100` | 1.0196 | fixed | `SF_Neg_TagBin4_c` | direct tagger, CDI-fixed |
| `SFc_pcbt70_50_100` | 1.0344 | fixed | `SF_Neg_TagBin5_c` | direct tagger, CDI-fixed |
| `SFc_pcbt65_50_100` | 1.1498 | fixed | `SF_Neg_TagBin6_c` | direct tagger, CDI-fixed |

#### pT bin 100-150

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `SFb_pcbt90_100_150` | 1.09 | fixed | `SF_Neg_TagBin2_b` | direct tagger, CDI-fixed |
| `SFb_pcbt85_100_150` | 1.07 | fixed | `SF_Neg_TagBin3_b` | direct tagger, CDI-fixed |
| `SFb_pcbt77_100_150` | 1.03 | fixed | `SF_Neg_TagBin4_b` | direct tagger, CDI-fixed |
| `SFb_pcbt70_100_150` | 1.04 | fixed | `SF_Neg_TagBin5_b` | direct tagger, CDI-fixed |
| `SFb_pcbt65_100_150` | 0.97 | fixed | `SF_Neg_TagBin6_b` | direct tagger, CDI-fixed |
| `SFc_pcbt90_100_150` | 1.014 | fixed | `SF_Neg_TagBin2_c` | direct tagger, CDI-fixed |
| `SFc_pcbt85_100_150` | 1.0308 | fixed | `SF_Neg_TagBin3_c` | direct tagger, CDI-fixed |
| `SFc_pcbt77_100_150` | 1.0944 | fixed | `SF_Neg_TagBin4_c` | direct tagger, CDI-fixed |
| `SFc_pcbt70_100_150` | 1.0772 | fixed | `SF_Neg_TagBin5_c` | direct tagger, CDI-fixed |
| `SFc_pcbt65_100_150` | 1.0453 | fixed | `SF_Neg_TagBin6_c` | direct tagger, CDI-fixed |

#### pT bin 150-300

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `SFb_pcbt90_150_300` | 1.03 | fixed | `SF_Neg_TagBin2_b` | direct tagger, CDI-fixed |
| `SFb_pcbt85_150_300` | 1.04 | fixed | `SF_Neg_TagBin3_b` | direct tagger, CDI-fixed |
| `SFb_pcbt77_150_300` | 1.04 | fixed | `SF_Neg_TagBin4_b` | direct tagger, CDI-fixed |
| `SFb_pcbt70_150_300` | 1.06 | fixed | `SF_Neg_TagBin5_b` | direct tagger, CDI-fixed |
| `SFb_pcbt65_150_300` | 0.98 | fixed | `SF_Neg_TagBin6_b` | direct tagger, CDI-fixed |
| `SFc_pcbt90_150_300` | 1.0433 | fixed | `SF_Neg_TagBin2_c` | direct tagger, CDI-fixed |
| `SFc_pcbt85_150_300` | 1.1691 | fixed | `SF_Neg_TagBin3_c` | direct tagger, CDI-fixed |
| `SFc_pcbt77_150_300` | 0.9637 | fixed | `SF_Neg_TagBin4_c` | direct tagger, CDI-fixed |
| `SFc_pcbt70_150_300` | 0.9992 | fixed | `SF_Neg_TagBin5_c` | direct tagger, CDI-fixed |
| `SFc_pcbt65_150_300` | 1.6638 | fixed | `SF_Neg_TagBin6_c` | direct tagger, CDI-fixed |

### B. Light-jet SFs

The light SFs are the only floating b-tagging SF POIs in the current premapped configuration, except for the loosest bin which is fixed.

#### pT bin 20-50

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `SFl_pcbt90_20_50` | 1.0 | floating | `SF_Neg_TagBin2_l` | direct tagger light POI |
| `SFl_pcbt85_20_50` | 1.0 | floating | `SF_Neg_TagBin3_l` | direct tagger light POI |
| `SFl_pcbt77_20_50` | 1.0 | floating | `SF_Neg_TagBin4_l` | direct tagger light POI |
| `SFl_pcbt70_20_50` | 1.0 | floating | `SF_Neg_TagBin5_l` | direct tagger light POI |
| `SFl_pcbt65_20_50` | 1.0 | fixed | `SF_Neg_TagBin6_l` | fixed by `float_SFlight_65WP = false` |

#### pT bin 50-100

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `SFl_pcbt90_50_100` | 1.0 | floating | `SF_Neg_TagBin2_l` | direct tagger light POI |
| `SFl_pcbt85_50_100` | 1.0 | floating | `SF_Neg_TagBin3_l` | direct tagger light POI |
| `SFl_pcbt77_50_100` | 1.0 | floating | `SF_Neg_TagBin4_l` | direct tagger light POI |
| `SFl_pcbt70_50_100` | 1.0 | floating | `SF_Neg_TagBin5_l` | direct tagger light POI |
| `SFl_pcbt65_50_100` | 1.0 | fixed | `SF_Neg_TagBin6_l` | fixed by `float_SFlight_65WP = false` |

#### pT bin 100-150

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `SFl_pcbt90_100_150` | 1.0 | floating | `SF_Neg_TagBin2_l` | direct tagger light POI |
| `SFl_pcbt85_100_150` | 1.0 | floating | `SF_Neg_TagBin3_l` | direct tagger light POI |
| `SFl_pcbt77_100_150` | 1.0 | floating | `SF_Neg_TagBin4_l` | direct tagger light POI |
| `SFl_pcbt70_100_150` | 1.0 | floating | `SF_Neg_TagBin5_l` | direct tagger light POI |
| `SFl_pcbt65_100_150` | 1.0 | fixed | `SF_Neg_TagBin6_l` | fixed by `float_SFlight_65WP = false` |

#### pT bin 150-300

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `SFl_pcbt90_150_300` | 1.0 | floating | `SF_Neg_TagBin2_l` | direct tagger light POI |
| `SFl_pcbt85_150_300` | 1.0 | floating | `SF_Neg_TagBin3_l` | direct tagger light POI |
| `SFl_pcbt77_150_300` | 1.0 | floating | `SF_Neg_TagBin4_l` | direct tagger light POI |
| `SFl_pcbt70_150_300` | 1.0 | floating | `SF_Neg_TagBin5_l` | direct tagger light POI |
| `SFl_pcbt65_150_300` | 1.0 | fixed | `SF_Neg_TagBin6_l` | fixed by `float_SFlight_65WP = false` |

### C. AntiSF expressions

These are the fail-region unitarity expressions. In official `DoFit.cxx`, this is the `SF_Neg_TagBin1_*` formula built from the tagged bins and `Eff_MC_TagBin*` values.

#### pT bin 20-50

- `AntiSFb_20_50`
  - Expression:
    `(1-(SFb_pcbt90_20_50*0.056766)-(SFb_pcbt85_20_50*0.094047)-(SFb_pcbt77_20_50*0.080720)-(SFb_pcbt70_20_50*0.055516)-(SFb_pcbt65_20_50*0.602052))/(0.110899)`
  - Official counterpart: `SF_Neg_TagBin1_b`

- `AntiSFc_20_50`
  - Expression:
    `(1-(SFc_pcbt90_20_50*0.166209)-(SFc_pcbt85_20_50*0.132136)-(SFc_pcbt77_20_50*0.042743)-(SFc_pcbt70_20_50*0.013259)-(SFc_pcbt65_20_50*0.010315))/(0.635338)`
  - Official counterpart: `SF_Neg_TagBin1_c`

- `AntiSFl_20_50`
  - Expression:
    `(1-(SFl_pcbt90_20_50*0.023616)-(SFl_pcbt85_20_50*0.008972)-(SFl_pcbt77_20_50*0.001586)-(SFl_pcbt70_20_50*0.000345)-(SFl_pcbt65_20_50*0.000219))/(0.965262)`
  - Official counterpart: `SF_Neg_TagBin1_l`

#### pT bin 50-100

- `AntiSFb_50_100`
  - Expression:
    `(1-(SFb_pcbt90_50_100*0.044984)-(SFb_pcbt85_50_100*0.069709)-(SFb_pcbt77_50_100*0.063149)-(SFb_pcbt70_50_100*0.046858)-(SFb_pcbt65_50_100*0.686079))/(0.089221)`
  - Official counterpart: `SF_Neg_TagBin1_b`

- `AntiSFc_50_100`
  - Expression:
    `(1-(SFc_pcbt90_50_100*0.151251)-(SFc_pcbt85_50_100*0.104496)-(SFc_pcbt77_50_100*0.035426)-(SFc_pcbt70_50_100*0.011323)-(SFc_pcbt65_50_100*0.010623))/(0.686881)`
  - Official counterpart: `SF_Neg_TagBin1_c`

- `AntiSFl_50_100`
  - Expression:
    `(1-(SFl_pcbt90_50_100*0.015738)-(SFl_pcbt85_50_100*0.005776)-(SFl_pcbt77_50_100*0.001181)-(SFl_pcbt70_50_100*0.000273)-(SFl_pcbt65_50_100*0.000203))/(0.976829)`
  - Official counterpart: `SF_Neg_TagBin1_l`

#### pT bin 100-150

- `AntiSFb_100_150`
  - Expression:
    `(1-(SFb_pcbt90_100_150*0.039585)-(SFb_pcbt85_100_150*0.061996)-(SFb_pcbt77_100_150*0.057069)-(SFb_pcbt70_100_150*0.044471)-(SFb_pcbt65_100_150*0.715167))/(0.081712)`
  - Official counterpart: `SF_Neg_TagBin1_b`

- `AntiSFc_100_150`
  - Expression:
    `(1-(SFc_pcbt90_100_150*0.137238)-(SFc_pcbt85_100_150*0.092572)-(SFc_pcbt77_100_150*0.032068)-(SFc_pcbt70_100_150*0.010413)-(SFc_pcbt65_100_150*0.010264))/(0.717445)`
  - Official counterpart: `SF_Neg_TagBin1_c`

- `AntiSFl_100_150`
  - Expression:
    `(1-(SFl_pcbt90_100_150*0.012924)-(SFl_pcbt85_100_150*0.004994)-(SFl_pcbt77_100_150*0.001180)-(SFl_pcbt70_100_150*0.000325)-(SFl_pcbt65_100_150*0.000299))/(0.980278)`
  - Official counterpart: `SF_Neg_TagBin1_l`

#### pT bin 150-300

- `AntiSFb_150_300`
  - Expression:
    `(1-(SFb_pcbt90_150_300*0.039707)-(SFb_pcbt85_150_300*0.061277)-(SFb_pcbt77_150_300*0.058960)-(SFb_pcbt70_150_300*0.046532)-(SFb_pcbt65_150_300*0.709171))/(0.084353)`
  - Official counterpart: `SF_Neg_TagBin1_b`

- `AntiSFc_150_300`
  - Expression:
    `(1-(SFc_pcbt90_150_300*0.134686)-(SFc_pcbt85_150_300*0.090460)-(SFc_pcbt77_150_300*0.031527)-(SFc_pcbt70_150_300*0.010511)-(SFc_pcbt65_150_300*0.010785))/(0.722031)`
  - Official counterpart: `SF_Neg_TagBin1_c`

- `AntiSFl_150_300`
  - Expression:
    `(1-(SFl_pcbt90_150_300*0.013334)-(SFl_pcbt85_150_300*0.005429)-(SFl_pcbt77_150_300*0.001434)-(SFl_pcbt70_150_300*0.000447)-(SFl_pcbt65_150_300*0.000445))/(0.978911)`
  - Official counterpart: `SF_Neg_TagBin1_l`

### D. Per-flavour normalization factors

These are TREx-specific reparameterizations of the official `Scale`, `f_b`, `f_c` structure.

- `Norm_b_*` maps most closely to the official `Scale * f_b` contribution.
- `Norm_c_*` maps most closely to the official `Scale * f_c` contribution.
- `Norm_l_*` maps most closely to the official `Scale * (1 - f_b - f_c)` contribution.

All of them are floating in the generated config.

#### pT bin 20-50

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `Norm_b_20_50` | 1.0 | floating | `Scale * f_b` | per-flavour yield norm |
| `Norm_c_20_50` | 1.0 | floating | `Scale * f_c` | per-flavour yield norm |
| `Norm_l_20_50` | 1.0 | floating | `Scale * (1-f_b-f_c)` | per-flavour yield norm |

#### pT bin 50-100

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `Norm_b_50_100` | 1.0 | floating | `Scale * f_b` | per-flavour yield norm |
| `Norm_c_50_100` | 1.0 | floating | `Scale * f_c` | per-flavour yield norm |
| `Norm_l_50_100` | 1.0 | floating | `Scale * (1-f_b-f_c)` | per-flavour yield norm |

#### pT bin 100-150

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `Norm_b_100_150` | 1.0 | floating | `Scale * f_b` | per-flavour yield norm |
| `Norm_c_100_150` | 1.0 | floating | `Scale * f_c` | per-flavour yield norm |
| `Norm_l_100_150` | 1.0 | floating | `Scale * (1-f_b-f_c)` | per-flavour yield norm |

#### pT bin 150-300

| TREx parameter | Value | Status | Official counterpart | Notes |
|---|---:|---|---|---|
| `Norm_b_150_300` | 1.0 | floating | `Scale * f_b` | per-flavour yield norm |
| `Norm_c_150_300` | 1.0 | floating | `Scale * f_c` | per-flavour yield norm |
| `Norm_l_150_300` | 1.0 | floating | `Scale * (1-f_b-f_c)` | per-flavour yield norm |

## Important procedural conclusions

- The premapped-MG efficiency substitution is not introducing any efficiency bias.
- The b/c SFs in the TREx config are exactly the CDI values returned by the generator helper, not hand-entered approximations.
- The light-jet 65% bin is fixed to 1.0 in this config because `float_SFlight_65WP = false`.
- Official `DoCalibration` and the TREx workflow share the same underlying physics structure for the Continuous direct tagger, but the implementation differs in where the model is built:
  - official: RooFit/HistFactory workspace in C++
  - TREx: generated config feeding TRExFitter
- The most relevant remaining differences are output packaging and post-fit export conventions, not the efficiency inputs or fixed b/c values.

## Recheck commands used

```bash
python3 build_generator_mapped_histograms.py --sherpa-file ... --mg-file ... --output-file ... --mode regionwise --error-mode mg_hist
```

```bash
python3 - <<'PY'
# compared premapped vs MG efficiencies over 60 combinations
PY
```

```bash
python3 - <<'PY'
# compared SFb/SFc config values against _get_cdi_sf_value for all bins/WPs
PY
```

## Notes for future comparison work

If you want to compare a second method against this one, the first things to check are:

1. whether it uses the same pT binning and the same 6-bin Continuous tag structure,
2. whether `SFb` and `SFc` are fixed to the same CDI values,
3. whether the fail-region expression is built from the same `Eff_MC_TagBin*` terms,
4. whether any alternative method changes the post-fit FixedCut or CDI export layer.

<!-- markdownlint-enable MD024 MD060 -->
