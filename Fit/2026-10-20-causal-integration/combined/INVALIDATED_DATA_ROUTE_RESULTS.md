# Invalidated first-pass C1/C4 product fits

The earlier C1/C4 combined RooFit product runs are preserved in their original
directories but are not closure evidence. The audited `tt_hw_bnf3` and
`tt_sh_bnf3` workspaces both contain identical `obsData` (868 weighted rows,
sumEntries 1,939,946, identical channel/bin weights). Under the configured
`target=alt_mc` convention this is the Pythia alternative target. The first-pass
runner fitted that Pythia dataset with the Sherpa PDF and labeled it as Herwig,
so the selected PDF and direct-truth ratio were inconsistent.

Affected first-pass results are retained under:

- `roo_joint_exact_final/` C1/C4 A0/AZ
- `roo_joint_azs_full/` C1/C4 AZS
- `roo_joint_sfl_split/` C3/C5 are unaffected; these use nominal Sherpa Asimov data
- `roo_joint_component_validation/C1_A0_*` used the same wrong C1 route and is invalid

The affected coordinate and correlation rows were copied before rebuilding the
current matrices into `COMBINED_STRESS_MATRIX_INVALIDATED_DATA_ROUTE.csv` and
`COMBINED_CORRELATIONS_INVALIDATED_DATA_ROUTE.csv`.

The corrected runner now fits C1/C4 with the Herwig nominal-PDF workspace and
its matched Pythia target `obsData`, which is consistent with the retained direct
truth ratio `Pythia/Herwig`. It records the selected TT workspace and route in
each run-info file. Corrected outputs are written separately to
`roo_joint_tt_model_routing_corrected/`.
