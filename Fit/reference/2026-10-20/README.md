# 2026-10-20 standalone reference snapshot

Canonical INI snapshots are in `settings/`; result metrics and full paths are in `FITS.csv`; the short physics reading is in `SUMMARY.md`. `commands/` contains the native fit and plot commands plus a one-ID runner. Exact source paths and campaign lineage are in `provenance/PROVENANCE.md`.

The settings preserve the physics choices from their source INIs. Only `[fit].name` and `[paths].output_root` were changed for the five main settings, so reruns get distinct output directories. The corrected Sherpa closure also requires the campaign's explicit Sherpa-SL/Pythia-DL split before TREx is run; the ordinary merged config is not the accepted closure.

Diagnostics are retained as exact generated configs only where no normal source INI was recorded. The `z_cv_oracle` directory contains source paths and a description, not a fabricated fit setting.
