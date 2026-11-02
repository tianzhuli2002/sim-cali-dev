# R1c source structure and fit decision

`R1C_DECISION=NO_R1C` for the preferred MC-to-MC closure model.

The global total-preserving R1c fit has passed its nominal-Asimov recovery test. Across I0–I6, injected parameters recover within 0.142 sigma. Its largest absolute R1c-to-W-rate correlation is 0.193 and the correlation-matrix condition is at most 11.3. The matched old multiplicative model has a maximum such correlation of 0.962 and condition up to 335. The corrected-support M2 fit improves the overall median absolute SF pull from 2.68 to 1.73 with a 2.2% median SF-error increase, but does not improve C77 specifically: its median absolute pull rises from about 0.95 to 1.73 and its largest pull from 1.34 to 2.14. The matched ordered-CvsLight count control and M2-plus-ordered-CvsLight fits are complete and do not justify retaining a composition factor.

The matched C00/C02/C03 likelihood comparison is complete. The ordered-CvsLight C02 trial is numerically indistinguishable from its count-style C00 control: median absolute pull 2.75558 versus 2.75540, median SF error 0.0271924 versus 0.0271916, and maximum relevant correlation 0.81449 versus 0.81450. Adding ordered CvsLight to R1c also gives no gain over R1c with the current observation. The injection result confirms R1c is identifiable and removes the old W-rate degeneracy, but the fitted composition change worsens C77 and does not reduce its central bias. Therefore do not keep R1c in the preferred closure model and do not add one R1c per ordered cell.

The existing `r1c_by_pt_pcbt.csv` source table was used for one explanatory additive factorization of `log(transfer)` against lc/cl pair identity, charm pT, partner-jet pT, charm-jet PCBT and partner-jet PCBT. Only exact transfer cells marked `HEALTHY` were used. The errors were treated diagonally for this descriptive exercise; cells share source parents and the full covariance is unavailable. `R1C_FACTORIZATION_SOURCE.csv` records each retained transfer, its ordered coordinates, the held-out pT-cell residual and the fitted source residual. The summary is in `R1C_FACTORIZATION_SUMMARY.csv`.

| Orientation | Source model | Healthy cells | Held-out pT-cell RMS pull | Cells above 3 | Interpretation |
|---|---|---:|---:|---:|---|
| Sherpa→PP | pair only | 222 | 3.09 | 54 | Large ordered-cell residuals remain. |
| Sherpa→PP | pair + charm pT | 222 | 2.86 | Charm pT explains a substantial part of the source structure. |
| Sherpa→PP | pair + charm and partner pT | 222 | 2.52 | Partner pT adds predictive information. |
| Sherpa→PP | pair + pT + both ordered PCBT ranks | 222 | 2.47 | Only a small further RMS gain; maximum held-out pull remains 6.44. |
| PP→PH | pair only | 600 | 1.46 | Starting ordered-cell residuals are smaller. |
| PP→PH | pair + charm pT | 600 | 1.17 | Charm pT captures most of the improvement. |
| PP→PH | pair + charm and partner pT | 600 | 1.18 | Partner pT does not improve held-out RMS. |
| PP→PH | pair + pT + both ordered PCBT ranks | 600 | 1.10 | Small RMS gain, while the number of held-out pulls above 3 increases from 3 to 6. |

The transfer residual is therefore not described by one common source factor across both generator orientations. Charm pT is the clearest recurring low-rank dependence; partner pT matters for Sherpa→PP but not for held-out PP→PH. PCBT terms give only modest, inconsistent predictive gains, and the Sherpa→PP residuals remain large. These source-only regressions do not establish a likelihood benefit or justify an M2b fit. They also do not include reconstruction-quality coordinates: the current transfer table is not jointly binned with a W matching or reconstruction-quality observable, so no such dependence is inferred.

The earlier charm-pT-only factorization gives the same caution. A global factor has source chi-square/dof 286.8/19 for Sherpa→PP and 276.2/19 for PP→PH. Three charm-pT groups improve PP→PH to 43.5/17 but only reach 231.8/17 for Sherpa→PP. No finer parameterization is warranted by these source statistics alone.

Do not introduce one R1c per ordered cell or separate lc/cl factors. The ordered-CvsLight likelihood comparison is complete and gives no material fit-level benefit. The source-only residual structure does not justify additional R1c complexity.

Reproduce the pT×PCBT explanatory source scan with:

```bash
python3 Postprocess/diagnostics/ttbar_model_2_10/r1c/explain_transfer_structure.py
```

Reproduce the existing charm-pT grouped transfer study after sourcing `Fit/setup.sh`:

```bash
PYTHONPATH=src:..:../Postprocess:$PYTHONPATH python \
  ../Postprocess/diagnostics/ttbar_model_2_10/r1c/source_granularity.py
```
