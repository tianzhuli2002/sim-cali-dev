# Run and plot commands

Run from `Fit/` after `source setup.sh`. The accepted CLI is `genconfigalt --fit-plot --settings <INI>`; `--fit-plot` performs config generation, TREx histogram/workspace/fit stages, validation, then the normal scale-factor plotter. The four commands below are verified by the live `genconfigalt --help` and dry-run path.

The corrected Sherpa command is the one exception. It must split the generated nominal sample into calibrated Sherpa SL plus fixed Pythia DL before TREx. A plain `genconfigalt --fit-plot` would fit the merged source and would not reproduce `tt_sh_bnf3`; use the helper, which follows the campaign split script and the same h → deterministic pseudo-data → w → validation → f → scale-factor plotting sequence.

## One fit by ID

```bash
./reference/current/commands/run_reference.sh tt_sh_bnf3
./reference/current/commands/run_reference.sh tt_hw_bnf2
./reference/current/commands/run_reference.sh tt_hw_bnf3
./reference/current/commands/run_reference.sh z_mg_base
./reference/current/commands/run_reference.sh z_pw_base
```

The runner accepts one ID and starts only that fit. It refuses to overwrite the canonical generated config or an existing canonical TREx result directory.

## Native commands

For Herwig and Zll, these are the concise native project commands:

```bash
genconfigalt --fit-plot --settings reference/current/settings/tt_hw_bnf2.ini
genconfigalt --fit-plot --settings reference/current/settings/tt_hw_bnf3.ini
genconfigalt --fit-plot --settings reference/current/settings/z_mg_base.ini
genconfigalt --fit-plot --settings reference/current/settings/z_pw_base.ini
```

For the corrected Sherpa fit, run:

```bash
./reference/current/commands/run_reference.sh tt_sh_bnf3
```

To inspect the CLI sequence without running TREx, use `genconfigalt --dry-run --fit-plot --settings <INI>`. For `tt_sh_bnf3`, inspect the `genconfig` and split-config steps in `run_corrected_sherpa.sh`; validation of that config-generation path is recorded in `../provenance/VALIDATION.md`.

## Plot only

`plotsf` is the supported plotting-only entry point. It reads the fit result named by the settings and writes the scale-factor plots beside that fit output.

```bash
plotsf --settings_file reference/current/settings/tt_sh_bnf3.ini
plotsf --settings_file reference/current/settings/tt_hw_bnf2.ini
plotsf --settings_file reference/current/settings/tt_hw_bnf3.ini
plotsf --settings_file reference/current/settings/z_mg_base.ini
plotsf --settings_file reference/current/settings/z_pw_base.ini
```

`genconfigalt --fit-plot` already runs this plotter after the fit. Plot-only commands therefore apply after the corresponding canonical output has a TREx result. The saved historical outputs and their existing plot state are listed in `../plots/README.md`.
