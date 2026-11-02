# Validation record

No full fit, large ntuple job, or combined fit was run for this package.

## CLI and settings

From `Fit/`, `source setup.sh` succeeded. The active environment exposed `genconfigalt` at `Fit/.venv/bin/genconfigalt`; it is an executable, not a shell alias or function. `genconfigalt --help` accepts `--settings` and `--fit-plot`; `genconfig --help` accepts `--settings_file`; `plotsf --help` accepts `--settings_file` for plot-only runs.

`genconfigalt --dry-run --fit-plot --settings reference/current/settings/<id>.ini` resolved all five main settings, reported `target=alt_mc`, and confirmed the exact merged and split ROOT source paths exist. It printed the planned TREx, pseudo-data validation, fit, and plotting stages without executing them.

The five snapshots were compared with their source INIs after normalising only `[fit].name` and `[paths].output_root`; all remaining parsed settings matched. `genconfig --settings_file` then generated a nonempty config and resolved-settings record for each temporary copy, with its output root redirected to `/tmp`. No fit output was written. The generated model records confirmed:

- ttbar topology and the requested nominal/alternative generator sources;
- Herwig BNF2 bLep edges `[20, 140, 400]` and BNF3 edges `[20, 60, 140, 400]`;
- existing A90/X90 children, four-bin `m_lb` split, and `per_pt_pair` / `fixed` W-probe rate/composition;
- identical Zll `cvsl_all_hier3_65` model choice, with normal CvsLight children at 100–90 through 70–65 and HIER3 replacing 65–0; the generated regions use the `jet1_SV_mass` templates.

The generated Sherpa config was also passed through the exact campaign `split_corrected_sherpa_config.py` tool. It produced the C2 split config and audit with 3,648 merged blocks split, using `ttbar_nonallhad_SherpaSL_run3` as the calibrated source and `ttbar_dilep_PPy8_fixed_run3` as the fixed background source; there were no fit-factor matches on fixed blocks. This is why the normal `genconfigalt --fit-plot` command is not the correct Sherpa rerun by itself.

The campaign label `AX0` is not a literal settings key. The generated settings encode the current A90/X90 bLep odds-ratio complement transfer with fixed W-probe composition; the decision record says to keep AX0 and not add the ordered-W AX1 response.

## Existing outputs and plots

Every `existing_fit_path` and original source settings path in `FITS.csv` was checked for existence. All five primary fit products and the four retained diagnostics have fit status 0 and covQual 3 in their source result tables; `z_cv_oracle` has no fit by design. The exact campaign result paths and table provenance are in `PROVENANCE.md` and `FITS.csv`.

The project plotting entry point is `plotsf --settings_file <INI>`. Code inspection confirms it reads the result path resolved from the settings, fails if the result file is absent, and writes under `SFsPlots/PCBT_HyPER/` plus `SFsPlots/PCBT_PTBIN<low>_HyPER/`. The existing BNF2 result has an older `SFsPlots_truthVSfit/scale_factor_pcbt65.pdf`; the other saved products have no current `SFsPlots/PCBT_HyPER/` directory. No plots were regenerated.

The shell helpers pass `bash -n`. `FITS.csv` has the required columns and nine classified entries; all recorded settings, source settings, and fit-result paths were verified. The `current` symlink resolves to `2026-10-20`.
