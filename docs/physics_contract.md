# Physics and histogram conventions

The fit combines ttbar single-lepton b-enhanced and W-jet regions with Zll regions. Shared
SFb, SFc, and SFl parameters are constrained by channel-owned normalization parameters.
Infrastructure changes must not alter region definitions, sample composition, or the fit
policy without a separate physics review.

## pT intervals

Every production interval is half-open: `[low, high)`. Requested edges must coincide with
actual ROOT axis edges within the configured tight tolerance. pT underflow and overflow
are excluded. An output with a finite label, such as `140to400`, may not contain overflow.
An explicitly configured open interval (`overflow: include_final`) must be labelled
`toinf`. It means `[low,+inf)` and includes every remaining regular bin and ROOT overflow,
independent of the parent-axis maximum.

The preferred parent pT axis is 20--500 GeV with 96 uniform 5 GeV bins. Historical
20--300/56 and 20--400/76 parents are accepted only when every requested edge exists on
that axis. A request beyond the visible axis is an error.

Secondary variables such as mLB, GN2, and MZJ have their own flow policy. Their overflow
choices do not change the pT policy.

SV-mass yield extraction includes the observable underflow because it is the physical
no-reconstructed-SV category, and excludes SV-mass overflow. This observable-axis policy
is separate from the strict pT-axis policy.

## SF and normalisation contract

The 90/85/77/70/65 PCBT categories and the WP100 fail category are mutually exclusive.
`AntiSF = (1 - sum(eff_i * SF_i)) / eff_fail`; efficiencies must close to one, the fail
efficiency must be positive, and WP100 is derived rather than a fundamental SF parameter.

`Norm_W_lcl/lb/bl_<ptW1>_<ptW2>` parameters are common rates across the corresponding
PCBT migration categories. Generated-config validation rejects duplicate NormFactors,
PCBT-specific `Norm_W` names, unresolved samples, and a `Norm_W` attached to fewer than
two regions.

## Working points and references

The settings file is authoritative for tagger and PCBT working points. GN2v01 and GN2Flip
are distinct fit identities. Truth references are alternative-MC / nominal-MC efficiency
ratios evaluated with the same strict pT interval contract. CDI references require a
declared production mapping; inspection heuristics are not a substitute for that mapping.

Residuals are `SF_fit - SF_ref`. Relative residuals are `SF_fit / SF_ref - 1`. Pulls use
the quadrature sum of fit and reference errors. When a truth reference has no uncertainty,
the pull denominator is the fit uncertainty and the output records this fact.

## Generator-template mapping

Mapped templates take their parent yields and tagging efficiencies from
one generator and their conditional shapes from another. The SFs are
relative to the generator supplying the parent yields. The independent
MC statistics of the conditional-template owner are not propagated.

See the [settings reference](../Fit/settings/README.md) for the current
SF, normalisation and response parameterisations.
