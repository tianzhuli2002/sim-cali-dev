# Refactor validation evidence

`before/` preserves exact human INIs, original paths and complete pre-refactor
statistical blocks. It is a reference fixture, not a production parser input.
`SETTING_MIGRATION.csv` records maintained paths; `LEGACY_ARCHIVE.csv` records
byte-preserving archival and caller checks; `KEY_MIGRATION.csv` maps public keys.

From Fit after `source setup.sh`:

```bash
export PYTHONPATH=/home/leet/FF/sim_cali_test/Postprocess:${PYTHONPATH}
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/run_focused.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/compare_models.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/smoke_config.py
PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib python validation/config_refactor/mapping_real_smoke.py
```

Comparison checks exact statistical block dictionaries, including input paths,
MC-stat settings, numeric AntiSF expressions and attachments. Both sides use
the identical explicitly recorded validation input root. Nominal inputs whose
historical root is absent use retained 16_10 inputs; settings are not rewritten
to point there. The corrected Sherpa comparison includes the original campaign's
SL calibrated / DL fixed transformation, now represented by explicit roles.

The one unavailable threshold-0.90 Zll fixture is reported, not substituted.
`capture_before.py` and `migrate_settings.py` document the one-time capture and
migration. Do not use them as normal generation commands or overwrite the
frozen before models during validation.

`mapping_real_smoke.py` extracts one explicit real parent into this validation
folder and applies strict mapping. It never writes production files. The first
charm/light tagged-parent trials rejected real negative high-SV tails; that is
an intentional safeguard, not permission to clip negative-weight MC bins.

The final real subset uses the unsplit GN2v01 100–90 light parent at
20–40 GeV and passes parent-integral/Sumw2 validation. Synthetic ROOT tests
cover auxiliary fractions; full real tagged-child mapping remains blocked by
negative tails, with the original sources preserved.
