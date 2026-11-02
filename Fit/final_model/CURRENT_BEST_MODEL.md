# Current best-model references

> **Status update (20 October 2026):** This page retains the earlier
> standalone K1/Z3 reference results. The subsequent simultaneous product-NLL
> tests do not approve a shared or topology-split SF architecture. See the
> current [simultaneous decision](../2026-10-20-causal-integration/FINAL_MODEL.md)
> and [evidence report](../2026-10-20-causal-integration/FINAL_REPORT.md).

> **Truth-scope update (2026-10-05):** The K1 C65/C77 tables below and the
> current C65 mechanism decision use the `global_ttbar` truth contract. The
> candidate comparison, exact pulls, C77/SFb protection, and fit integrity are recorded in
> [`2026-10-05-global-closure-identifiability/FINAL_PHYSICS_DECISION.md`](../2026-10-05-global-closure-identifiability/FINAL_PHYSICS_DECISION.md).
> The historical A1 comparison below retains its earlier truth scope.

## ttbar

`K1_REFERENCE` is the reproduced baseline, not a frozen final ttbar model. It retains the accepted K1 physics settings: bLep85/bHad77, the nominal-owned A90⊕X90 electron complement, BNF3 pT groups [20,60,140,400], ordered 65×100 and 100×65 W-probe parents, raw-GN2 threshold 6, and the existing lcl/lb/bl rate ownership.

Fit health is status 0, covQual 3, EDM `7.6586232e-8`, 893 floating parameters, 943 constants, 452 regions, and 36,560 frozen support rows. No fitted parameter is on a bound.

| C65 pT [GeV] | SFc fit | Truth | Pull |
|---|---:|---:|---:|
| 20–40 | 1.7591 ± 0.2175 | 1.1534 | +2.78 |
| 40–60 | 1.4744 ± 0.1910 | 1.0110 | +2.43 |
| 60–140 | 1.4792 ± 0.1498 | 0.9344 | +3.64 |
| 140–400 | 1.4520 ± 0.4175 | 0.9774 | +1.14 |

C65 median absolute fractional bias is 0.5054, median |pull| 2.6056, median uncertainty 0.2043, and no SFc coordinates are bounded. The 60–140 GeV coordinate is the main unresolved closure failure.

| C77 pT [GeV] | SFc fit | Truth | Pull |
|---|---:|---:|---:|
| 20–40 | 1.1978 ± 0.0535 | 1.1918 | +0.11 |
| 40–60 | 1.1529 ± 0.0579 | 1.1693 | −0.28 |
| 60–140 | 1.1101 ± 0.0458 | 1.0797 | +0.66 |
| 140–400 | 1.1562 ± 0.1073 | 1.0673 | +0.83 |

| C65 pT [GeV] | SFb fit | Global truth | Pull |
|---|---:|---:|---:|
| 20–40 | 1.0361 ± 0.0083 | 0.9945 | +5.01 |
| 40–60 | 1.0403 ± 0.0076 | 0.9999 | +5.32 |
| 60–140 | 1.0164 ± 0.0033 | 0.9980 | +5.54 |
| 140–400 | 0.9903 ± 0.0046 | 0.9917 | −0.31 |

C77 remains a healthy protection channel: median absolute fractional bias 0.02111, median |pull| 0.4736, median uncertainty 0.05570, and no SFc bounds. Across all 20 SFb coordinates, median absolute fractional bias is 0.01487 and median |pull| is 0.9176. PCBT65 SFb is the protection weakness: median absolute fractional bias is 0.02941 and median |pull| is 5.1643, with the first three bins above 5σ. The corrected truth scope and candidate protection are recorded in the linked campaign tables.

Settings: `settings/ttbar/K1_REFERENCE.ini`  
Generated config: `configs/ttbar/K1_REFERENCE.config`  
Resolved settings: `resolved/ttbar/K1_REFERENCE.yaml`  
Fit ROOT: `/home/leet/FF/campaign_outputs/sim_cali_fit_1_10/2026-10-04-c65-causal-shape-campaign/K1_REFERENCE/trex/SIM_CAL_GN2v01_PCBT_HyPER_K1_REFERENCE/Fits/SIM_CAL_GN2v01_PCBT_HyPER_K1_REFERENCE.root`

### A1 candidate comparison

The resolution campaign tested one shared, one-sided bl+lb normalized mSV
shape nuisance while preserving exact K1 support. The build audit passed and
the fit converged with status 0, covQual 3, EDM `1.42699e-6`, 452 regions, and
no boundaries. It is **rejected for freeze**: 1/4 C65 SFc pulls is within 2,
the 60–140 GeV pull is +3.764, the median error is 1.015× K1, and only 2/4
central values moved closer to truth. The nuisance fit is `0.99408±0.20434`
with a Gaussian(0,1) prior and maximum correlation 0.0458 with C65 SFc.

| C65 pT [GeV] | A1 fit ± error | Truth | A1 pull | K1 fit ± error | K1 pull |
|---|---:|---:|---:|---:|---:|
| 20–40 | 1.7599 ± 0.2231 | 1.1843 | +2.581 | 1.7591 ± 0.2175 | +2.643 |
| 40–60 | 1.4560 ± 0.1916 | 0.9955 | +2.403 | 1.4744 ± 0.1910 | +2.508 |
| 60–140 | 1.4985 ± 0.1520 | 0.9263 | +3.764 | 1.4792 ± 0.1498 | +3.690 |
| 140–400 | 1.3050 ± 0.3877 | 0.9876 | +0.819 | 1.4520 ± 0.4175 | +1.112 |

C77 protection passes (median absolute fractional bias 0.0298, median |pull|
0.6188, no bounds). All-SFb median absolute fractional bias is 0.0617, median
|pull| 3.969, maximum |pull| 11.70, median uncertainty 0.02269, with no
bounds. The complete tables are under
`../2026-10-04-c65-resolution-campaign/results/`. A1 fit ROOT:
`/home/leet/FF/campaign_outputs/sim_cali_fit_1_10/2026-10-04-c65-resolution-campaign/TTBAR_C65_SHAPE_A1/trex/SIM_CAL_GN2v01_PCBT_HyPER_TTBAR_C65_SHAPE_A1/Fits/SIM_CAL_GN2v01_PCBT_HyPER_TTBAR_C65_SHAPE_A1.root`.

### C65 likelihood-aligned study and candidates

The K1 likelihood projector predicts the four alternative-MC SFc shifts with
cosine `0.99789` and relative L2 difference `0.27448`; its scale is 20–43%
high, so it is used for ranking. Active raw-GN2 child migration is the largest
`bl/lb`-internal projected term in both tested decomposition orders. The
CvsLight 0.90 split has exact source closure and opposite signed low/high
SFc-response contributions in both generators. Both the CvsLight and active-b
candidate initially stopped at status 3; controlled FitStrategy0 reruns on
byte-identical workspaces produced valid RooFitResults (status 0, covQual 3).
With population-matched truth, each has 1/4 C65 pulls within 2; their
60–140 pulls are +3.928 and +3.700. None of the active-b candidate's four
central values is closer to global truth than K1. Neither candidate is
promoted. The active-b result is a causal/mechanism test and is not a final
production nuisance. Full fit health, closure and protection evidence is in
[`2026-10-05-global-closure-identifiability/`](../2026-10-05-global-closure-identifiability/)
and the older source-level diagnostics are in
`../2026-10-04-c65-resolution-campaign/diagnostics/c65/likelihood_bias/`.

## Zll

`Z3_REFERENCE` is the current accepted Zll configuration (CvsLight 0.90 in 70–65 and raw-GN2 3.5 in 65–0). The 70–65 light-SF pulls are +1.54, +0.44, −0.53, and −0.12 in native pT bins. Keep it as the frozen 70–65 reference.

The 65–0 SFl fit remains diagnostic: median |pull| 3.045, median absolute fractional bias 0.9832, median uncertainty 0.3065, and 0/8 coordinates within 2 sigma. Its selected source is 96.6–97.6% bottom. The profiled-information audit retains 44%, 28%, 25%, and 10% of conditional SFl65 information in its four native pT bins; profiled errors are 0.316, 0.386, 0.613, and 0.901. The expected Hessian covQual is 2, so these values are indicative. Status: `ZLL65_STATUS=NEW_MEASUREMENT_DESIGN_REQUIRED`; no prior or tie to SFl70 is introduced. `ZHF1_BC_TRUTH_ORACLE` fixes b/c truth contributions and is diagnostic only; it does not replace Z3 as the accepted configuration.

Settings: `settings/zll/Z3_REFERENCE.ini`  
Generated config: `configs/zll/Z3_REFERENCE.config`  
Resolved settings: `resolved/zll/Z3_REFERENCE.yaml`  
Fit ROOT: `/data/leet/FFTutorial/sim_cali_fit_1_10/2026-10-02-zll-tight-campaign/Z3_CvsLight70to65_rawGN2_65/SIM_CAL_GN2v01_PCBT_HyPER_Z3_CvsLight70to65_rawGN2_65/Fits/SIM_CAL_GN2v01_PCBT_HyPER_Z3_CvsLight70to65_rawGN2_65.root`

## Reproduction and open physics decisions

Use `./run/generate_configs.sh` for non-destructive config equivalence checks. The fit wrappers require a new explicit output root so that the historical ROOT files above are preserved.

Both b-tag shell controls close but fail the 1.5 enrichment gate. The A1 shape, child-migration, and CvsLight candidate results are recorded without promotion. Sherpa and Powheg+Pythia origin source audits are complete; their top-b shares are about 71% and 59%, with ambiguous/inconsistent fractions retained and not directly compared. The origin-conditioned parent closes to the active-b K1 source cells (`bl` in 65x100 and `lb` in 100x65) within `3.85e-9` SumW and `3.69e-9` SumW2. Integrated known-top-b `P(lt6)` changes by `+0.88±0.78` percentage points (`1.12σ`), with a localized `+8.09±2.03` point (`3.98σ`) change for 100×65 `lb` at 60–140 GeV. The grouped likelihood projection has positive top-b child terms in every bin, but other origins contribute and the decomposition is order-dependent. Details are in `../2026-10-04-c65-resolution-campaign/diagnostics/c65/likelihood_bias/C65_BL_LB_ORIGIN_CHILD_MIGRATION.md`. Zll 65–0 requires a new measurement design. K1/Z3 transfer truths use incompatible pT grids, and the existing Z3 truth table lacks b/c coordinates; see `results/COMMON_SF_TRUTH_COMPATIBILITY.md`. At this earlier standalone snapshot, the combined common-SF test had not run; the subsequent product-likelihood tests and current decision are recorded in the 20 October causal-integration report linked above. See `PHYSICS_STATUS.md`, `NEXT_ACTION.md`, and the resolution campaign's `FINAL_PHYSICS_DECISION.md`.
