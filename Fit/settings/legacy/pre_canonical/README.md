# Historical root settings

These settings were moved byte for byte from `Fit/`; their syntax and physics
are unchanged. They are excluded from normal production parsing. Historical
campaign references are recorded in `Fit/validation/config_refactor/LEGACY_ARCHIVE.csv`.

From Fit after `source setup.sh`:

```bash
python -m config_tools.legacy_config --settings settings/legacy/pre_canonical/FILE.ini --original-base-dir /home/leet/FF/sim_cali_test/Fit --dry-run
```

Remove `--dry-run` only with the historical source files available. This explicit
loader preserves historical settings; it does not retrofit current physics.
