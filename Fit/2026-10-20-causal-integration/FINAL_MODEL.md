# Final simultaneous calibration model status

## Decision

**No complete production calibration architecture is approved.** The exact
standalone Z charm-response mode is validated, but no shared or split SFb/SFc/SFl
parameterisation passes all combined generator-closure, nominal-covariance and
uncertainty gates.

## Components retained

| Component | Current decision | Definition |
|---|---|---|
| b response model | Keep frozen | BNF3, existing m_lb structure, existing bLep c/l controls, AX0 |
| W/charm response | Do not include as a universal nuisance | Corrected W-B is source-audited and strongly closes Herwig in a linearised projection, but its composition/auxiliary relation fails Sherpa portability; exact TREx result is still pending |
| Zll charm response | Retain as a validated standalone component | One `Zll_CharmCV_PowhegLogit`, Gaussian constraint N(0,1), parent-preserving within truth-charm×pT×PCBT C-child×SV probabilities |
| W/Z correlation | Do not impose | The physical source interpretations differ; no W nuisance is selected |
| SFb/SFc/SFl sharing | Leave unselected | Shared, transfer and topology-split tests each fail at least one exact gate |

The Z mode is `ADDITIONAL` only relative to its tested configs, which contain no
broad Z generator-response systematic. Do not add it alongside a broad
Powheg-vs-Sherpa systematic without an explicit overlap/decomposition review.

## Why no POI architecture is frozen

- **Shared factors (L0):** C3/AZ leaves TT SFc/SFl pull RMS 3.93/6.86; C4/AZ
  leaves TT SFc RMS 3.66. The one Z response is identifiable and only moderately
  correlated with SFc/SFl, so these are residual cross-topology transfers.
- **Shared plus a transfer (L1):** the light-transfer coefficient is nearly
  degenerate with SFl (`|rho|=0.962`). The source-derived charm-efficiency mode
  improves C3 SFc but leaves TT SFl RMS 6.71.
- **Topology-local factors (L2):** local Z SFl fits stressed C3/C5 but fails
  nominal/good-model Hesse/covariance. The earlier C0 alternate-start retries
  are invalid because their Asimov reset missed custom RooCustomizer local SFs.
  The corrected local-SF-aware reset was validated bin by bin; its C0/AZS retry
  still fails Hesse. A profile of the largest-variance local-SFl mode at
  nominal C0 has ΔNLL=0.559/0.534 at ±1σ. The same mode gives
  ΔNLL=0.564/0.530 in C0/AZSE and 0.566/0.532 in good-Sherpa C2/AZS, all with
  Migrad status 0. The leading local-SFc direction also has a converged C0
  conditional profile (ΔNLL=0.579/0.566 at ±1σ), while the Z-only AZC fit has
  covQual 2. These profiles show curvature in selected directions but do not
  establish the full 20-coordinate local-POI covariance or AZSE transfer
  directions. Combined SFc/SFl splits also fail covariance or direct-truth
  closure.

All exact coordinates, fit statuses, correlations and same-stress uncertainty
ratios are recorded in `combined/COMBINED_STRESS_MATRIX.csv`,
`combined/COMBINED_CORRELATIONS.csv` and
`combined/COMBINED_UNCERTAINTY_RATIOS_EXACT.csv`. The reason for the unresolved
split-model covariance is not yet distinguishable as numerical conditioning
versus insufficient independent information; the failed RooFitResults have no
usable parameter errors. The leading local-SFl and local-SFc modes are not flat,
but their profiles do not establish the full local-SF covariance. Shared SFb
also shows stress transfer; a Z-local-SFb split has not yet been tested.

Do not run the real-data simultaneous fit or claim SF universality from this
candidate set. The standalone Z nuisance and frozen b response model may be
used in further closure work, but they do not constitute a validated combined
calibration. The direct C1/C4 transfer does not certify shared SFb, and a
topology-local Z SFb alternative has not yet been fitted.
