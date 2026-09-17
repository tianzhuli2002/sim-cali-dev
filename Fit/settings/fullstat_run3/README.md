# Full-stat Run-3 study settings

These study settings use descriptive filenames.  Each filename states the main
change relative to the relevant baseline.  The internal `[fit] name` and
`[paths] output_root` values are intentionally unchanged so existing generated
configs and TREx outputs remain traceable and reusable.

## ttbar single-lepton

- `ttbar_base.ini` — baseline WAnti90 + mLB split + current b/c/light normalisation setup.
- `ttbar_base_plus_raw_gn2.ini` — baseline + raw-GN2 split for 65x100 and 100x65.
- `ttbar_base_plus_raw_gn2_extended.ini` — previous + raw-GN2 split extended to 65x90 and 90x65.
- `ttbar_base_plus_raw_gn2_factorised_one_charm.ini` — raw-GN2 + factorised one-charm W normalisation.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_cvsb_pcbt100.ini` — factorised one-charm W normalisation + additive bLep CvsB split in PCBT100, with the existing mLB subdivision retained.
- `ttbar_base_plus_raw_gn2_d1c_max_100x90.ini` — raw-GN2 + D1c-max split in 100x90 with shared W normalisation.
- `ttbar_base_plus_raw_gn2_exact1c_100x90.ini` — raw-GN2 + exact-1c split in 100x90 with shared W normalisation.
- `ttbar_base_plus_raw_gn2_ordered_c_vs_light_100x90.ini` — raw-GN2 + ordered c-vs-light split in 100x90 with shared W normalisation.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_100x90.ini` — factorised one-charm W normalisation + D1c split in 100x90.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents.ini` — previous D1c split extended to 100x90, 100x100 and 90x100.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_float.ini` — all-parent D1c + global floating migration NP.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_g10.ini` — all-parent D1c + global 10% migration constraint.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_g20.ini` — all-parent D1c + global 20% migration constraint.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_g30.ini` — all-parent D1c + global 30% migration constraint.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_per_parent_blep_charm_g10.ini` — per-parent migration study with the bLep charm constraint at 10%.
- `ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_per_parent_blep_charm_g20.ini` — per-parent migration study with the bLep charm constraint at 20%.

## Z -> ll

- `zll_base_independent_norms.ini` — independent light/charm/bottom normalisations, no c-vs-light split.
- `zll_base_factorised_norms.ini` — factorised-to-light normalisation model, no c-vs-light split.
- `zll_base_independent_norms_plus_c_vs_light_90to85.ini` — independent normalisations + binary 0.88 c-vs-light split in 90-85.
- `zll_base_factorised_norms_plus_c_vs_light_90to85.ini` — factorised normalisations + binary 0.88 c-vs-light split in 90-85.
- `zll_base_independent_norms_plus_c_vs_light_90to85_85to77.ini` — independent normalisations + binary 0.88 split in 90-85 and 85-77.
- `zll_base_independent_norms_plus_c_vs_light_90to85_ternary.ini` — independent normalisations + ternary 0.80/0.88 split in 90-85.
