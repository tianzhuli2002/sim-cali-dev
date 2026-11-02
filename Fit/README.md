# Fit workflow

From `Fit/`, always initialise the environment:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
```

The maintained interface is a strict INI with `[fit]`, `[paths]`, `[samples]`,
`[scale_factors]`, and the included `[ttbar]` / `[zll]` sections. CDI and plotting
are separate sections. See [SETTINGS.md](SETTINGS.md) for the complete grammar
and maintained settings list; [CONFIGURATION_DESIGN.md](CONFIGURATION_DESIGN.md)
explains the implementation boundaries.

## Commands

```bash
# Parse and resolve explicit choices without building templates or running TREx.
genconfig --settings settings_combined.ini --dry-run
# Validate actual ROOT inputs and generate the complete statistical model.
genconfig --settings settings_combined.ini
# Generate, run the data fit, and plot.
genconfig --settings settings_combined.ini --fit-plot
# Generate and run protected alternative-MC closure, then plot.
genconfig --settings settings/ttbar_sherpa_validation.ini --fit-plot
# Read-only post-fit products.
plotsf --settings settings_combined.ini
plotdiagnostics --settings settings/ttbar_sherpa_validation.ini
```

Both observation targets use `genconfig --settings`. Alternative closure keeps
the protected order: histogram build, deterministic pseudo-data transformation,
workspace build, XML/workspace observation audit, fit, diagnostics. The old
`genconfigalt` entry point is removed. `--verbose` exposes detailed generation
output; ordinary configuration failures produce concise actionable errors.
`--postprocess-root PATH` is an explicit temporary input override.

The existing `trex-fit.sh` wrapper retains its explicitly configured coherent
ROOT/TREx runtime. For manual stages use `./trex-fit.sh CONFIG h`, then `w`,
then `f`; do not bypass the pseudo-data protections for alt_mc targets.

## Outputs and comparison

One resolver owns paths from `output_root`, fit name, reconstruction and tagger.
Existing external TREx directory names are preserved. The output root contains
`configs/config_<tag>.config`; the corresponding `SIM_CAL_<tag>/` contains:

- `settings.ini`: exact human input;
- `model.json`: complete resolved choices and statistical blocks;
- existing TREx fit/workspace/plot products.

Generation audits all referenced ROOT histograms before atomically publishing
the config. Compare the `statistical_model` part of `model.json` for model
equivalence, including numerical AntiSF coefficients and attachments.
No fit rerun is needed for a proven equivalent configuration rename.

## Source ownership

Sources are exact registered roles, independent of fit name and profile.
Zll `zll_yields` owns flavour/pT/PCBT yields and calibration denominators;
`zll_templates` owns conditional auxiliary shapes. Supply both or neither;
`zll_nominal` equals the template owner. Run Postprocess `map-templates zll`
for distinct owners; the generated mapped filename is an implementation detail.
Corrected ttbar Sherpa explicitly declares calibrated SL and fixed DL roles.

AntiSF generation uses separate bLep, ordered W1/W2 and Z response
populations, with shared fitted pass-SF parameters. The bLep efficiency keeps
the explicitly configured tagging reference (A90 for the accepted BNF3+AX0
settings). Fixed dilepton events are excluded from the calibrated ttbar response.
The canonical ttbar blocks now match the accepted BNF3+AX0 validation settings.
Full combined validation remains gated on the missing Z joint inputs and the
unresolved signed W+jets parent; see `2026-10-31-research-audit/TAKEOVER_REPORT.md`.

Historical settings are retained under `settings/legacy/` or dated campaigns.
Use the explicit `config_tools.legacy_config` tool for their old syntax; the
production parser never guesses or translates it. Diagnostic exact1c/D1c model
builders remain available for historical research but are not public production
settings. Existing October custom RooFit response workspaces remain campaign
products; the INI prior is not silently changed to a log prior.

## Validation

After setup:

```bash
export PYTHONPATH=/home/leet/FF/sim_cali_test/Postprocess:${PYTHONPATH}
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python ../tests/test_canonical_configuration.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python ../tests/test_mapped_templates.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/compare_models.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/smoke_config.py
```

The comparison records explicit input overrides in `MODEL_EQUIVALENCE.csv`.
Unavailable required inputs are errors, never nominal/zero substitutions.
