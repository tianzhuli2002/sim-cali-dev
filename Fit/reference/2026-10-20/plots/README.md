# Plot outputs

`plotsf --settings_file reference/current/settings/<id>.ini` is the current plotting-only command. The plotter first requires the `.txt` TREx fit result resolved from that settings file. With these snapshots it writes under:

```text
/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/<id>/trex/SIM_CAL_GN2v01_PCBT_HyPER_<id>/SFsPlots/PCBT_HyPER/
```

It writes the configured PDF and PNG scale-factor plots, including `scale_factor_pcbt90.pdf` and the corresponding WP plots. The pT-bin plot files are under `SFsPlots/PCBT_PTBIN<low>_HyPER/`.

The existing historical BNF2 output includes scale-factor plots at:

```text
/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_alt/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt/SFsPlots_truthVSfit/scale_factor_pcbt65.pdf
```

That is an older plot layout. The saved Sherpa, Herwig BNF3, Zll, conditional-SV, and corrected-V fit outputs do not contain the current project `SFsPlots/PCBT_HyPER/` scale-factor directory. Their fit products and expected paths are recorded in `../provenance/PROVENANCE.md`. No historical plots were regenerated for this reference package.
