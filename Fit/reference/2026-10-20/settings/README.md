# Settings snapshots

The five root-level `.ini` files are copies of the source settings listed in `../provenance/PROVENANCE.md`. The only semantic changes are `[fit].name` and `[paths].output_root`; trailing whitespace on the Herwig source line was also removed. All physics selections, source routing, binning, norm-factor policies, and model settings were retained. Outputs from reruns go to `/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/<id>/trex`.

For ttbar, the campaign label `AX0` is not a settings key: the INIs generate the existing A90/X90 bLep odds-ratio complement transfer with fixed W-probe composition. Herwig BNF2 and BNF3 differ in `ttbar.blep.rates.bottom_pt_bins` (`[20, 140, 400]` versus `[20, 60, 140, 400]`). Both Zll settings select `cvsl_all_hier3_65`; config generation gives ordinary CvsLight children for 100–90 through 70–65, replaces 65–0 with the three HIER3 categories, and uses the `jet1_SV_mass` templates.

`diagnostics/` retains exact generated TREx config files for the conditional-SV Herwig fit and the corrected bounded-V Zll candidate. Their source INIs were not recorded, so no INI wrappers are invented. `diagnostics/z_cv_oracle/README.md` records the source-oracle products; it is not a fit config.
