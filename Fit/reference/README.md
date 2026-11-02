# Standalone calibration fit references

`current` points to the dated snapshot in [`2026-10-20`](current/README.md). Start with its [summary](current/SUMMARY.md), [fit table](current/FITS.csv), [commands](current/commands/COMMANDS.md), and [provenance](current/provenance/PROVENANCE.md).

Generator abbreviations used throughout:

- `sh` = Sherpa
- `hw` = Herwig
- `mg` = MadGraph
- `pw` = Powheg

The five main settings are small snapshots of the exact source INIs. Their only edits are the fit name and a new, dedicated output root under `/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/`; original campaign outputs are untouched. `tt_sh_bnf3` has an additional required sample split, documented in the commands and provenance.

Initialize the Fit environment from `Fit/` before using its CLIs:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
```

The snapshot records existing results and does not rerun them. Full fits are started only when one of the documented run commands is invoked.
