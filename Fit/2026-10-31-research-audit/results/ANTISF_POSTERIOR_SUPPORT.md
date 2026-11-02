# AntiSF physical-boundary support audit

## Result

For each saved response-population efficiency vector, the physical boundary is

\[
1-\boldsymbol\epsilon_{pass}^{T}\boldsymbol{SF}=0.
\]

Using the fitted SF mean and the **full SF covariance submatrix** from each
historical combined RooFitResult, I evaluated

\[
Z_{boundary}=\frac{1-\boldsymbol\epsilon_{pass}^{T}\boldsymbol\mu}
{\sqrt{\boldsymbol\epsilon_{pass}^{T}C\boldsymbol\epsilon_{pass}}}.
\]

All 36 live bLep/W1/W2/Z × flavour × pT vectors have all five matched fitted
SF coordinates in each fit. There are no missing coordinates in these
historical covariance matches. All six fits have status 0 and covQual 3.

| Historical combined fit | min Z | median Z | max Z | vectors with Z < 3 |
|---|---:|---:|---:|---:|
| C0 AZB | 18.00 | 255.4 | 7335 | 0/36 |
| C6 AZB | 12.51 | 248.7 | 7545 | 0/36 |
| C7 AZB | 10.70 | 237.0 | 7231 | 0/36 |
| C0 AZBG | 18.09 | 256.8 | 7355 | 0/36 |
| C6 AZBG | 12.51 | 249.9 | 7628 | 0/36 |
| C7 AZBG | 10.71 | 236.6 | 7313 | 0/36 |

The closest case in every fit is the bLep b 40–60 GeV response vector. The
AZBG architecture includes the historical 20% log-normal SFl65 constraints;
the AZB C7 fit has an SFl65 coordinate at its lower fit limit, so AZBG is the
cleaner historical support reference. Even there, the closest projected
boundary is 10.71 standard deviations from the fitted mean.

## Interpretation and limit

**Observation:** the 17 rectangular configured-bound corners that permit a
negative complement are far from these six historical fitted local-Gaussian
supports. No fitted mean violates the boundary, and the one-dimensional
Gaussian projection places no boundary within 3σ.

**Decision for this audit:** this evidence does not justify changing production
SF bounds or replacing the AntiSF algebra with simplex coordinates. The
configured rectangular box still contains mathematically unphysical points;
the result only says historical fit covariance ellipsoids do not approach
them in the tested linear projection.

**Limit:** these RooFitResults are from the 22 October historical combined
closure product (ttbar Sherpa pseudo-data plus MadGraph Z pseudo-data), not the
repaired 31 October production model or a final data fit. The Gaussian
projection is local and does not establish global profile-likelihood support,
non-Gaussian tails, or validity after the production model/input changes. A
matching covariance for the repaired final likelihood remains unavailable.

## Provenance and reproduction

Efficiency vectors: `results/REAL_ANTISF.json` (all 36 current live-template
vectors). Covariances: exact serialized RooFitResults under
`../../2026-10-22-final-mcmc-closure/exact/combined_zfinal/{AZB,AZBG}/`;
each has 967 floating parameters and a full covariance. Run metadata are in
the adjacent `C*_AZB(G)_RUN_INFO.txt` files.

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python 2026-10-31-research-audit/tools/audit_antisf_posterior_support.py
```

Machine-readable per-vector values, fitted SF means, projected covariance,
fit quality and missing-coordinate accounting are in
`results/ANTISF_POSTERIOR_SUPPORT.json`.
