**Purpose**
- Short: A single-reference document describing how mapping, yield/effectivity extraction, config generation, and closure verification work in this FastFrames/TRExFitter-based calibration framework.
- Intended audience: future contributors, maintainers, and automated agents that must understand the exact data/layout/algorithms used by the pipeline.

**Repository roots referenced**
- Fit/ (current working area where configs are produced and scripts live)
- src/config_tools/ (core utilities for reading histograms, computing efficiencies, and building TREX config blocks)
- scripts/ (verification and closure utilities used to test Map_* correctness)
- trex-output-sim/configs_pcbt/ (generated TREX config outputs)

================================================================================
Key components and responsibilities
================================================================================

- `src/config_tools/effmc_utils.py`
  - Purpose: read prepared ROOT inputs and compute per-flavour/per-WP/pT yields and efficiencies.
  - Important functions:
    - `_get_pass_fail_histos_ptsplits_zll(in_file, wp, flavour, bin_lo, bin_hi)` — read pTSplits-style pass/fail SV-mass histograms for Zll inputs.
    - `get_mc_eff_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg="", zll_alt=False)` — returns `(efficiency_str, stddev_str)` computed using IntegralAndError when using pTSplits layout or FindBin+Integral for legacy layout.
    - `get_mc_pass_fail_yields_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg="", zll_alt=False)` — returns numeric `(N_pass, N_fail)` summed across Zll ROOT files (uses pTSplits layout per default).
  - Key details: Integrals use `IntegralAndError` to obtain value and uncertainty; when pTSplits are used, integrals are taken across SV-mass axis (all bins); fallback uses jet1_pt with `FindBin`.

- `src/config_tools/line_filler.py`
  - Purpose: generate TREX `Job`, `Fit`, `Region`, `Sample`, and `NormFactor` blocks; build the Map_* NormFactors linking Sherpa→MadGraph.
  - Important functions:
    - `_build_mapping_normfa_blocks(args)` — reads Sherpa & MadGraph yields via `effmc_utils` and writes:
      - `Map_yield_{flav}_pcbt{wp}_{lo}_{hi}` : k_yield = N_tot_MG / N_tot_SH
      - `Map_pass_{flav}_pcbt{wp}_{lo}_{hi}` : k_pass = eff_MG / eff_SH for each WP (for light jets primarily)
      - `Map_fail_{flav}_{lo}_{hi}` : k_fail for light jets computed via anti-SF algebra
    - `fill_normfa_block_pcbt(dict_list, args)` — expands SF and NormFactor templates into WP/pT-specific blocks and merges sample lists accordingly.
  - Precision: Nominal/Min/Max values are printed as strings with controlled formatting; generator was extended to output 12-digit precision for Map_* values.

- `src/config_tools/generate_config.py`
  - CLI wrapper that reads a `settings.ini`, loads a YAML config template, and uses `line_filler` to produce final TREX config files placed under `trex-output-sim/configs_pcbt/`.

- `scripts/closure_sweep.py`
  - Purpose: numeric closure check. Reads Map_* NormFactors from a generated config file, reads Sherpa and MG yields via `effmc_utils`, computes predicted = ky*kp*pass_sh and ky*kf*fail_sh, and compares predicted -> MG via ratios.
  - Output: prints per-bin per-WP lines; scripts used to generate CSV logs in `/tmp/closure_summary_*.csv`.

- `scripts/verify_map_config.py`
  - Quick syntax/tracking checks on `Map_` NormFactor blocks (ensures they reference only `Zll_Zjets_*` samples and that samples exist in the config).

================================================================================
Data and histogram layout
================================================================================

- Input ROOT files: located under `args.input_dir` in settings (e.g. `/data/leet/FFTutorial/Simons_hists/postFastFrames/...`). Samples listed in `settings.ini` are normalized to include `_run2` or `_run3` suffixes by `samples_utils`.
- Two supported histogram layouts:
  1) pTSplits layout used by LCali inputs: histograms under paths like
     `pTSplits/Zll_basic_final_passPCBTWP{WP}_{flav}/jet1_SV_mass_pt{lo}to{hi}_...`
     - For these, per-bin yields are obtained by integrating the SV-mass histogram over all x-bins via `IntegralAndError(1, NbinsX)`.
  2) Legacy `jet1_pt` layout: histograms named `NOSYS/{dir}/jet1_pt_{dir}`; the code uses `FindBin(bin_lo)` and `FindBin(bin_hi)` on `jet1_pt` histograms and then `Integral(bin_lo_idx, bin_hi_idx)`.

- Flavour naming:
  - Short labels in histograms: `l`, `b`, `c`.
  - Config naming (NormFactor keys/samples) often uses `light` instead of `l`. Code maps between these forms when reading/writing.

================================================================================
Mapping formulas used by the generator and closure test
================================================================================

- Notation:
  - N_pass_SH, N_fail_SH: Sherpa pass/fail yields (for a flavour/WP/bin)
  - N_pass_MG, N_fail_MG: MadGraph (alt) pass/fail yields
  - eff_SH = N_pass_SH / (N_pass_SH + N_fail_SH)
  - eff_MG = N_pass_MG / (N_pass_MG + N_fail_MG)

- Map_pass (per-flavour, per-WP):
  - k_pass = eff_MG / eff_SH
  - Written as `NormFactor: Map_pass_{flav}_pcbt{wp}_{lo}_{hi}` with `Nominal: k_pass` (Constant=TRUE)

- Map_yield (per-flavour, pT bin, applied to preserve total yields):
  - N_tot_SH = Σ_flav N_pass_SH + N_fail_SH (or per-flavour totals depending on mode)
  - N_tot_MG = Σ_flav N_pass_MG + N_fail_MG
  - k_yield = N_tot_MG / N_tot_SH
  - Written as `Map_yield_{flav}_pcbt{wp}_{lo}_{hi}` (attached to pass+fail samples for the loosest WP)

- Map_fail for light jets (anti-tag algebra used by plotting):
  - For each WP compute SF_wp = eff_MG_wp / eff_SH_wp
  - sum_eff_sh = Σ_wp eff_SH_wp
  - sum_kpass_effsh = Σ_wp SF_wp * eff_SH_wp
  - antiSF = (1 − sum_kpass_effsh) / (1 − sum_eff_sh)
  - k_fail = antiSF
  - This ensures that after applying per-WP `k_pass` on passes and `k_fail` on fails, the total efficiencies are consistent with the plotted definitions.

================================================================================
What the closure test (scripts/closure_sweep.py) compares
================================================================================

For each (pT bin, WP, flavour):

- Read Map values from generated config:
  - ky = Map_yield_{...} (or 1.0 if absent)
  - kp = Map_pass_{...}
  - kf = Map_fail_{...}

- Read Sherpa and MG raw yields via `get_mc_pass_fail_yields_pt_sim(...)`:
  - pass_sh, fail_sh
  - pass_mg, fail_mg

- Predicted (Sherpa transformed to MG-like):
  - predicted_pass = ky * kp * pass_sh
  - predicted_fail = ky * kf * fail_sh

- Ratios reported:
  - ratio_pass = predicted_pass / pass_mg
  - ratio_fail = predicted_fail / fail_mg

Close-to-1.0 indicates correct algebraic closure. Residuals can come from printed precision of `Nominal:` values, float arithmetic, and histogram integral discretization.

================================================================================
Common commands / quick how-tos
================================================================================

- Generate a TREX config from settings.ini:
  - python3 src/config_tools/generate_config.py --settings_file settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG.ini

- Run closure test on a generated config (positional arg is config path):
  - python3 scripts/closure_sweep.py trex-output-sim/configs_pcbt/config_MYCONFIG.config
  - Output logs are often redirected to `/tmp/closure_run_*.txt` and parsed into `/tmp/closure_summary_*.csv`.

- Run quick verifier of Map_ blocks:
  - python3 scripts/verify_map_config.py

Environment setup & common workflows
-----------------------------------

Before running generation or plotting tools you must set up the environment. Typical commands used in this workspace:

1) Prepare the standard analysis environment (used for generation and plotting):

```bash
source setup.sh
# then run generation or plotting commands, e.g.:
python3 src/config_tools/generate_config.py --settings_file settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG.ini
plotsf --settings settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG.ini
# or, the plotting helper:
plot_altMC_comp --settings settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG.ini
``` 

2) Prepare the Condor/trex-fitting environment (often a different environment):

```bash
source condor_setup.sh
# run the fitter with the generated config
trex-fitter hwfdp /path/to/config.config
```

Notes:
- `setup.sh` and `condor_setup.sh` can define conflicting environment variables or Python environments. If you source one, open a fresh shell (or `exec $SHELL`) before sourcing the other to avoid contamination.
- `plotsf` and `plot_altMC_comp` are the plotting front-ends used in this repo; if a wrapper script is not on PATH, call the underlying python scripts directly, e.g. `python3 src/plot_tools/altMCvsNominal.py --settings settings.ini` or `python3 src/plot_tools/all_in_one_scale_factor.py --settings settings.ini`.
- Generate config first (`generate_config.py`), inspect the produced file under `trex-output-sim/configs_pcbt/`, then run `trex-fitter hwfdp {config}` from the condor-enabled environment.


================================================================================
Troubleshooting checklist (most common issues)
================================================================================

- File not found or cannot open: check `settings.ini` `input_dir` and that sample names match files present under `input_dir` (watch run-tags `_run2`/`_run3`).
- Histogram not found: differences in pTSplits vs legacy layout; closure script and `effmc_utils` try multiple path patterns — inspect `Getting histograms` prints in `effmc_utils.get_pass_fail_histos` for the exact attempted path.
- Flavour mismatch: config NormFactors use `light` while histograms use `l` — code maps these, but if you add new custom sample names update mapping logic.
- Duplicated run-tags (e.g., `_run2_run2`) — `closure_sweep.py` and `line_filler.py` sanitize sample strings; still check `settings.ini` samples for consistency.
- Large residuals (~>1%): check whether `Map_yield` was included; efficiency-only configs (ky=1) will not match totals and produce large offsets.

================================================================================
Notes for future agents / maintainers
================================================================================

- Primary truth anchors:
  - `effmc_utils.get_mc_pass_fail_yields_pt_sim` (for yield numbers used by Map generation and closure)
  - `line_filler._build_mapping_normfa_blocks` (algebra that writes Map_* blocks)
  - `scripts/closure_sweep.py` (numeric verification harness)

- Where to look for produced/temporary artifacts:
  - Generated configs: `trex-output-sim/configs_pcbt/` (committed outputs live here for reference)
  - Temporary logs & CSVs: `/tmp/closure_run_*.txt`, `/tmp/closure_summary_*.csv`, `/tmp/closure_scale_check_*.txt`

- If you need exact bit-for-bit closure:
  - Increase `Nominal` decimal precision when writing NormFactor values in `line_filler.py` (we recently moved to 12-digit precision). Consider writing 18+ digits but be aware TREx format and YAML rendering may truncate or treat them as strings.
  - Alternatively, change TREx usage to accept an expression that recomputes the ratio internally (less portable).

================================================================================
Suggested quick debug procedure (single bin / WP)
================================================================================

1) Pick a flavour (e.g. `l` / `light`), WP (e.g. `90`), pT bin (e.g. `20-50`).
2) Run the small tracing helper (or modify `effmc_utils` to print details) that:
   - Lists each filename opened and full histogram path tried
   - Prints per-file pass integral, fail integral, and IntegralAndError
   - Prints the sums N_pass_SH, N_fail_SH, N_pass_MG, N_fail_MG
   - Shows k_pass, k_fail, k_yield intermediate values and final predicted vs MG ratios
3) Use that to confirm whether any sample/file/histogram mismatch or bin-edge differences explain residuals.

================================================================================
Change log / edit notes
================================================================================

- 2026-03-16: Added higher-precision writing of Map_* `Nominal` values in `src/config_tools/line_filler.py` (12-digit output) to reduce rounding residuals seen in closure checks.

================================================================================
Contact / next actions
================================================================================

- If you want, I can: produce a per-file trace for a specific bin/WP, further increase precision, or change the NormFactor writing to keep numeric values as raw floats (careful with YAML/formatting). Indicate the bin (lo,hi), WP, and flavour to inspect.

---
Additional run notes (added 2026-03-19)
-------------------------------------
- Quick commands used in this session:

  - Regenerate configs (generator wrapper):

    genconfig --settings /data/leet/FFTutorial/myanalysis-fastframes/Fit/settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_merge7065.ini

  - Run plotting front-end used previously in this workspace:

    plotsf --settings /data/leet/FFTutorial/myanalysis-fastframes/Fit/settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_merge7065.ini

  - Run TRExFitter (requires condor/trex environment):

    source /data/leet/TRExFitter/setup.sh   # or source condor_setup.sh if present
    trex-fitter hwfdp /data/leet/FFTutorial/myanalysis-fastframes/Fit/trex-output-sim/configs_pcbt/config_PCBT_*.config

- Note: during a local attempt `trex-fitter` returned "command not found" — ensure you source `/data/leet/TRExFitter/setup.sh` or the cluster condor env (`condor_setup.sh`). If still missing, build TRExFitter in `/data/leet/TRExFitter`:

  cd /data/leet/TRExFitter
  mkdir -p build && cd build
  cmake ..
  make -j4

- Mapping setting added in this session: `map_sherpa_to_mgpy8_light_only = true` in
  `/data/leet/FFTutorial/myanalysis-fastframes/Fit/settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_merge7065.ini` — this restricts pre-fit mapping to light jets only.

If you'd like I can (A) source the TRExFitter setup and run the fit here, or (B) provide a small script you can run on your machine to run the fit and upload the resulting `*_merge7065.txt` for inspection.

================================================================================
Official ATLAS Consistency Audit (2026-03-31)
================================================================================

Scope
-----
- Compared local TREx config/generator behavior to:
  - `/data/leet/ljets_ZJet/DoCalibration/BuildWS.cxx`
  - `/data/leet/ljets_ZJet/DoCalibration/DoFit.cxx`
  - `/data/leet/ljets_ZJet/DoCalibration/DoResults.cxx`

What is already consistent
--------------------------
- Exclusive continuous tag-bin structure is aligned (6 bins: 100-90, 90-85, 85-77, 77-70, 70-65, 65-0).
- MC stat threshold/constraint are aligned in generated TREx config:
  - `MCstatThreshold: 0.02`
  - `MCstatConstraint: GAUSSIAN`
- Fail-region anti-SF is modeled via unitarity expression using pass-bin coefficients.

Key differences from official framework
---------------------------------------
- deltaMethod implementation differs in interpretation:
  - Official (`DoFit.cxx` around lines ~875-883): `SF_Neg_TagBin6_l` is fixed constant when deltaMethod is enabled.
  - Local generator: tight-bin light SF is modeled as relative form `SFl_pcbt65 = SFl_pcbt70 * SFl_pcbt65_delta` (delta fixed).
  - Consequence: official effectively pins TagBin6 light SF to its initialized delta-parameter behavior, while local model correlates TagBin6 to TagBin5 (70-65) through the multiplicative construction.

- External `FT_EFF_Delta` treatment:
  - Official writes explicit `sys(FT_EFF_Delta, ...)` to CDI for tight bins in delta mode (`DoResults.cxx` lines ~2065-2066).
  - Local TREx config currently does not inject an explicit FT_EFF_Delta nuisance term/block for TagBin6.

- FixedCut outputs:
  - Official builds and stores FixedCut SF observables/histograms (`DoFit.cxx` around RooFormulaVar FixedCut definitions and `h_*_WP_FixedCut_*` outputs).
  - Local flow currently focuses on exclusive PCBT bin SFs and does not produce an equivalent FixedCut post-fit output set by default.

- pT binning basis mismatch (documented, not changed):
  - Official CDI reference binning differs from local fit bins (local commonly uses 20-50, 50-100, 100-150, 150-300).
  - This can induce subtle differences unless mapping/rebin conventions are explicitly harmonized in post-processing.

Practical implication for result differences
-------------------------------------------
- The largest expected shifts vs official outputs are from:
  1) tight-bin delta treatment (correlated relative parameterization vs official fixed handling),
  2) missing explicit FT_EFF_Delta nuisance contribution in local config/systematics model,
  3) pT binning convention mismatch between fit and CDI reference spaces.

Validation reminders
--------------------
- Always verify in RooFit workspace that anti-SF formula dependencies include all referenced symbols when nested expressions are used.
- For MC stat studies, ensure `MC_STAT` mode actually fixes gamma nuisances (official behavior is explicit in `DoFit.cxx`).
- When comparing to official CDI outputs, compare both exclusive-bin SFs and FixedCut-derived SFs; agreement in only one view is insufficient.

Implementation update (2026-03-31, parity patch set)
----------------------------------------------------
- Added settings toggle in parser:
  - `special.use_official_delta_mode` (default `false`).
- Updated light-jet delta handling in generator (`src/config_tools/line_filler.py`):
  - `use_SFl_delta_PCBT=true` and `use_official_delta_mode=false`:
    - relative model retained (`SFl65_effective = SFl70 * SFl65_delta`).
  - `use_SFl_delta_PCBT=true` and `use_official_delta_mode=true`:
    - official-like behavior added: direct `SFl_pcbt65_*` block fixed at 1.0
      (`Nominal=Min=Max=1.0`, `Constant=TRUE`).
- POI list fix:
  - In delta-enabled modes, derived/fixed `SFl_pcbt65_*` is now excluded from POI.
- AntiSF symbol consistency fix:
  - Added internal symbol helper so AntiSFl references:
    - `SFl_pcbt65_*_effective` in relative mode,
    - direct `SFl_pcbt65_*` in official-like mode.

Post-patch verification snapshot
--------------------------------
- `deltaOn` config:
  - no `SFl_pcbt65_*` in POI,
  - contains `SFl_pcbt65_*_delta` and `SFl_pcbt65_*_effective`,
  - AntiSFl uses `..._effective`.
- `officialDelta` config:
  - no `SFl_pcbt65_*` in POI,
  - `SFl_pcbt65_*` is directly fixed (`Constant=TRUE`, 1.0).
- b/c CDI-fixed behavior preserved after patch:
  - SFb/SFc blocks remain fixed (`Constant=TRUE`) in checked generated configs.

Reference report
----------------
- A machine-checked parity summary and checklist is stored in:
  - `OFFICIAL_PARITY_GAP_REPORT.md`

TREx/DoCalibration audit addendum (2026-04-01)
--------------------------------------------
- A detailed parameter-level comparison of the current TREx premapped workflow versus the official Continuous direct-tagger `DoCalibration` flow is stored in:
  - `DOCalibration_TREx_AUDIT.md`
- Key verified facts from that audit:
  - Premapped Z+jets and MG Z+jets efficiencies agree to machine precision for all tested flavours, WPs, and pT bins.
  - `SFb_*` and `SFc_*` in the generated TREx config are exactly the CDI values returned by the generator lookup helper.
  - The light-jet 65% bin is fixed to 1.0 in the current premapped config because `float_SFlight_65WP = false`.
  - The largest remaining differences vs official `DoCalibration` are output packaging and CDI/FixedCut export conventions, not the underlying efficiencies.
