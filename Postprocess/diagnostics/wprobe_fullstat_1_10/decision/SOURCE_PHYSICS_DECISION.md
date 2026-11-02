# Source physics decision — completed 1 October signal production

The analysis endpoint is an observation-information diagnosis and a pre-fit
freeze. It does not establish a unique cause of fitted SFc bias. No candidate
fit was run; the validated bLep architecture, W SF/AntiSF algebra and all
production inputs were left untouched.

The current fixed-composition W model shares Norm_W_lcl per ordered pT pair
over ll/lc/cl, with separate existing Norm_W_lb and Norm_W_bl owners; optional
extra-pair factors follow W00's settings. It does not have one common rate
factor spanning every ordered truth class. Each candidate child must inherit
its exact existing sample's factors. In particular, the common lcl rate alone
cannot change R1c, so flavour-composition differences can project onto SFs.

An informative observable can expose a conflict with fixed nominal flavour
composition; it does not create a missing rate/acceptance direction. Improved
source discrimination may therefore yield a better identified fit, a clearer
model failure, or extra conditional-shape bias. The future matched recovery/
covariance/closure controls must distinguish these outcomes. No closure
improvement is inferred from the source effect sizes below.

## Inclusive composition and generator transfers

| Generator | sumW | N_eff | f_ll | f_lc | f_cl | f_cc | f_b | R_1c | sigma(R_1c) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Sherpa | 556408 | 217471 | 0.53822 | 0.175028 | 0.240074 | 0.00474566 | 0.0419334 | 0.771249 | 0.00344891 |
| Powheg+Pythia | 633889 | 3.80435e+06 | 0.579425 | 0.155258 | 0.211611 | 0.00485969 | 0.0488464 | 0.633161 | 0.000696614 |
| Powheg+Herwig | 576488 | 2.0076e+06 | 0.591715 | 0.14748 | 0.205693 | 0.00352502 | 0.0515871 | 0.596864 | 0.000913622 |

| Sherpa→PP | sigma | PP→PH | sigma |
| --- | --- | --- | --- |
| 0.820956 | 0.00378067 | 0.942674 | 0.00177702 |

Independent-generator source errors use SumW2 and the delta method. Fractions
retain signed yields; negative/pathological denominator ratios are flagged.

| Ordered pT cell, GeV | Sherpa R_1c | Sherpa→PP | PP→PH |
| --- | --- | --- | --- |
| 20-40x20-40 | 0.677701 | 0.676074 | 0.89982 |
| 40-60x20-40 | 0.754122 | 0.795824 | 0.939077 |
| 40-60x40-60 | 0.815617 | 0.829849 | 0.971897 |
| 60-140x20-40 | 0.749614 | 0.834697 | 0.950475 |
| 60-140x40-60 | 0.831072 | 0.863009 | 0.972179 |
| 60-140x60-140 | 0.852168 | 0.8947 | 0.96156 |
| 140-400x20-40 | 0.701636 | 0.853063 | 0.913968 |
| 140-400x40-60 | 0.790691 | 0.871509 | 0.955795 |
| 140-400x60-140 | 0.817481 | 0.878323 | 0.951494 |
| 140-400x140-400 | 0.739359 | 0.848835 | 0.890187 |

| Coordinate population | Generator | R_1c | f_b | A_lc_cl |
| --- | --- | --- | --- | --- |
| C77_20_40 | Sherpa | 7.52755 | 0.173407 | 0.645805 |
| C77_20_40 | Powheg+Pythia | 3.8442 | 0.189868 | 0.633312 |
| C77_20_40 | Powheg+Herwig | 3.4553 | 0.203216 | 0.603124 |
| C65_20_40 | Sherpa | 7.60758 | 0.860949 | 0.597683 |
| C65_20_40 | Powheg+Pythia | 6.84664 | 0.875057 | 0.644626 |
| C65_20_40 | Powheg+Herwig | 5.67847 | 0.885672 | 0.622307 |
| C65_60_140 | Sherpa | 16.3271 | 0.876381 | -0.602292 |
| C65_60_140 | Powheg+Pythia | 14.3651 | 0.908321 | -0.605265 |
| C65_60_140 | Powheg+Herwig | 12.4037 | 0.922924 | -0.594389 |

The coordinate tables are unions of matching probe slots, not SF response
derivatives. C77 denotes exclusive 77–70; C65 denotes 65–0.

## Reconstruction candidates

The first six rows below are mjj [60,100), the next rows mult3≥0.5.

| Generator | Child | sumW | N_eff | R_1c | f_b | Sherpa→PP | PP→PH |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Sherpa | GOOD | 470533 | 175889 | 0.814209 | 0.0368681 | 0.85372 | 0.947296 |
| Powheg+Pythia | GOOD | 516152 | 3.02499e+06 | 0.695106 | 0.0427753 | 0.85372 | 0.947296 |
| Powheg+Herwig | GOOD | 462831 | 1.57658e+06 | 0.658471 | 0.0461657 | 0.85372 | 0.947296 |
| Sherpa | BAD | 85874.6 | 44738.4 | 0.560277 | 0.0696875 | 0.71396 | 0.952394 |
| Powheg+Pythia | BAD | 117737 | 789888 | 0.400016 | 0.0754615 | 0.71396 | 0.952394 |
| Powheg+Herwig | BAD | 113657 | 435418 | 0.380973 | 0.0736641 | 0.71396 | 0.952394 |
| Sherpa | INVALID | 0 | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Powheg+Pythia | INVALID | 0 | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Powheg+Herwig | INVALID | 0 | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Sherpa | HIGH | 229958 | 85859.9 | 0.830526 | 0.0197738 | 0.855304 | 0.952915 |
| Powheg+Pythia | HIGH | 257114 | 1.48247e+06 | 0.710352 | 0.0241527 | 0.855304 | 0.952915 |
| Powheg+Herwig | HIGH | 223255 | 747653 | 0.676906 | 0.0258414 | 0.855304 | 0.952915 |
| Sherpa | LOW | 326450 | 131943 | 0.730138 | 0.057543 | 0.797394 | 0.941224 |
| Powheg+Pythia | LOW | 376775 | 2.32617e+06 | 0.582208 | 0.0656975 | 0.797394 | 0.941224 |
| Powheg+Herwig | LOW | 353233 | 1.26194e+06 | 0.547988 | 0.0678593 | 0.797394 | 0.941224 |
| Sherpa | INVALID | 0 | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Powheg+Pythia | INVALID | 0 | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Powheg+Herwig | INVALID | 0 | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |

GOOD mjj retains 84.6%,
81.4%,
80.3%
of Sherpa,PP,PH net yields. BAD has the larger source transfer and greater b fraction.
Both differ from unity: a good-mass cut does not remove the source mismatch.
mult3 HIGH retains 41.3%,
40.6%,
38.7%.
Its b contamination is lower than LOW in all generators.
These are complementary populations, not proposals to throw away BAD/LOW.
The 50–110 and 70–90 windows and mult3 .25/.75 controls are in the scan tables;
60–100 and .5 retain useful support and visible mixture separation without
threshold tuning against fitted SFs.

Holding nominal within-category flavour composition fixed and changing only
GOOD/BAD or HIGH/LOW totals to the alternative totals gives:

| Candidate | Nominal | Alternative | R nominal | R proxy-mixture only | sigma | R alternative | Fraction of shift | sigma fraction |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mjj_60_100 | Sherpa | Powheg+Pythia | 0.771249 | 0.762693 | 0.0033857 | 0.633161 | 0.061962 | 0.00254674 |
| mjj_60_100 | Powheg+Pythia | Powheg+Herwig | 0.633161 | 0.629473 | 0.000695945 | 0.596864 | 0.101601 | 0.004191 |
| mult3_0.5 | Sherpa | Powheg+Pythia | 0.771249 | 0.770481 | 0.00344311 | 0.633161 | 0.00556486 | 0.000895862 |
| mult3_0.5 | Powheg+Pythia | Powheg+Herwig | 0.633161 | 0.630827 | 0.000694973 | 0.596864 | 0.0643085 | 0.00255827 |

This is a signed-template source decomposition. Delta-method errors retain
the shared conditional-denominator and ratio-change covariance; it is not a
causal assignment fraction or a significance test. Visible migration explains only
a small part of inclusive R1c transfer; most of the generator difference remains
within the quality categories. A quality-transfer nuisance alone is therefore
not justified as the next correction. It does not exclude generator-dependent
latent assignment mixtures within a proxy category, which Sherpa truth matching
cannot currently establish.

PP/PH matching availability is partial:

| Generator | Proxy | Child | Matching available | Correct | available |
| --- | --- | --- | --- | --- |
| Sherpa | mjj | INVALID | UNAVAILABLE | UNAVAILABLE |
| Powheg+Pythia | mjj | INVALID | UNAVAILABLE | UNAVAILABLE |
| Powheg+Herwig | mjj | INVALID | UNAVAILABLE | UNAVAILABLE |
| Sherpa | mjj | BAD | 0 | UNAVAILABLE |
| Powheg+Pythia | mjj | BAD | 0.212832 | 0.871057 |
| Powheg+Herwig | mjj | BAD | 0.19265 | 0.880034 |
| Sherpa | mjj | GOOD | 0 | UNAVAILABLE |
| Powheg+Pythia | mjj | GOOD | 0.721994 | 0.951099 |
| Powheg+Herwig | mjj | GOOD | 0.612826 | 0.949111 |
| Sherpa | mult3 | INVALID | UNAVAILABLE | UNAVAILABLE |
| Powheg+Pythia | mult3 | INVALID | UNAVAILABLE | UNAVAILABLE |
| Powheg+Herwig | mult3 | INVALID | UNAVAILABLE | UNAVAILABLE |
| Sherpa | mult3 | LOW | 0 | UNAVAILABLE |
| Powheg+Pythia | mult3 | LOW | 0.557164 | 0.909919 |
| Powheg+Herwig | mult3 | LOW | 0.458634 | 0.906999 |
| Sherpa | mult3 | HIGH | 0 | UNAVAILABLE |
| Powheg+Pythia | mult3 | HIGH | 0.730383 | 0.986453 |
| Powheg+Herwig | mult3 | HIGH | 0.64288 | 0.986106 |

Unknown truth is not a mismatch.
These validate proxy meaning internally in PP/PH, not a Sherpa causal chain.

## Ordered information and the scalar-score question

The comparison below conditions on identical supported pT/PCBT cells across
representations. Half-L1 is a template effect size after proving nonnegative
net category distributions and N_eff≥25 for both truth classes. It is not MI,
ROC, significance, Fisher information or predicted SF precision.

| Representation | Categories incl. invalid | Ordered | 1c/ll contrast | lc/cl contrast | 1c/cc contrast | 1c/b contrast |
| --- | --- | --- | --- | --- | --- | --- |
| D1C_MAX | 3 | False | 0.288598 | 0.155362 | 0.0850978 | 0.151115 |
| EXACT1C | 3 | False | 0.313107 | 0.156548 | 0.0722979 | 0.14309 |
| EXACT1C_VS_LL | 3 | False | 0.311341 | 0.134643 | 0.109493 | 0.144443 |
| ORDERED_CVSLIGHT | 5 | True | 0.288742 | 0.359109 | 0.113802 | 0.160097 |

Ordered CvsLight:

| Generator | Child | N_eff | f_lc | f_cl | f_cc | f_b | Sherpa→PP | PP→PH |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Sherpa | LL | 169627 | 0.137494 | 0.165078 | 0.00243704 | 0.023822 | 0.813497 | 0.95352 |
| Powheg+Pythia | LL | 3.06294e+06 | 0.119418 | 0.141034 | 0.00248988 | 0.0268683 | 0.813497 | 0.95352 |
| Powheg+Herwig | LL | 1.63031e+06 | 0.112856 | 0.13853 | 0.00172715 | 0.0280009 | 0.813497 | 0.95352 |
| Sherpa | LH | 18092.3 | 0.794402 | 0.018203 | 0.010428 | 0.0973803 | 0.892855 | 0.91401 |
| Powheg+Pythia | LH | 277048 | 0.762654 | 0.0168295 | 0.0130004 | 0.122011 | 0.892855 | 0.91401 |
| Powheg+Herwig | LH | 140093 | 0.74952 | 0.0181356 | 0.00921543 | 0.131 | 0.892855 | 0.91401 |
| Sherpa | HL | 28516.1 | 0.0125563 | 0.815433 | 0.00973405 | 0.101536 | 0.934846 | 0.937699 |
| Powheg+Pythia | HL | 449559 | 0.0104404 | 0.784334 | 0.0106053 | 0.132253 | 0.934846 | 0.937699 |
| Powheg+Herwig | HL | 229511 | 0.0109317 | 0.768363 | 0.00842346 | 0.147066 | 0.934846 | 0.937699 |
| Sherpa | HH | 1272.56 | 0.206122 | 0.266554 | 0.138946 | 0.372878 | 0.776939 | 0.736566 |
| Powheg+Pythia | HH | 16809.5 | 0.183471 | 0.251995 | 0.131895 | 0.414259 | 0.776939 | 0.736566 |
| Powheg+Herwig | HH | 8757.39 | 0.180221 | 0.251211 | 0.104716 | 0.43913 | 0.776939 | 0.736566 |
| Sherpa | INVALID | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Powheg+Pythia | INVALID | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Powheg+Herwig | INVALID | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |

LH/HL are strongly oriented. HH has enhanced cc and b; expose and support
check it rather than interpreting it as pure one-charm.

Scalar exact1c_vs_ll:

| Generator | Child | f_1c | f_cc | f_b | Sherpa→PP | PP→PH |
| --- | --- | --- | --- | --- | --- | --- |
| Sherpa | LOW | 0.285023 | 0.00200152 | 0.0213508 | 0.813488 | 0.952159 |
| Powheg+Pythia | LOW | 0.244512 | 0.00213028 | 0.0240023 | 0.813488 | 0.952159 |
| Powheg+Herwig | LOW | 0.235582 | 0.00146506 | 0.0249266 | 0.813488 | 0.952159 |
| Sherpa | HIGH | 0.778048 | 0.0124024 | 0.0993631 | 0.940577 | 0.916383 |
| Powheg+Pythia | HIGH | 0.747842 | 0.0133579 | 0.126201 | 0.940577 | 0.916383 |
| Powheg+Herwig | HIGH | 0.732066 | 0.0101625 | 0.13749 | 0.940577 | 0.916383 |
| Sherpa | INVALID | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Powheg+Pythia | INVALID | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |
| Powheg+Herwig | INVALID | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE | UNAVAILABLE |

It can discriminate but cannot orient jets.

Ordered SV validity:

| Generator | State | N_eff | f_lc | f_cl | f_cc | f_b | R_1c |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Sherpa | NONE | 166876 | 0.151938 | 0.184383 | 0.00293073 | 0.010274 | 0.517041 |
| Powheg+Pythia | NONE | 2.98339e+06 | 0.132756 | 0.159972 | 0.00292126 | 0.01229 | 0.422979 |
| Powheg+Herwig | NONE | 1.58521e+06 | 0.126112 | 0.156507 | 0.00211443 | 0.0130971 | 0.402493 |
| Sherpa | W1_ONLY | 31185.9 | 0.0373897 | 0.648121 | 0.00846563 | 0.143699 | 4.22307 |
| Powheg+Pythia | W1_ONLY | 514540 | 0.0297618 | 0.601441 | 0.00918228 | 0.174407 | 3.40808 |
| Powheg+Herwig | W1_ONLY | 267138 | 0.0300724 | 0.579371 | 0.00709376 | 0.189244 | 3.13792 |
| Sherpa | W2_ONLY | 17258.7 | 0.658491 | 0.0415871 | 0.0101215 | 0.138825 | 4.63704 |
| Powheg+Pythia | W2_ONLY | 273818 | 0.619399 | 0.0352394 | 0.011899 | 0.162168 | 3.82171 |
| Powheg+Herwig | W2_ONLY | 138140 | 0.600426 | 0.0375686 | 0.00807293 | 0.171132 | 3.49012 |
| Sherpa | BOTH | 2292.76 | 0.24967 | 0.256845 | 0.0606576 | 0.358152 | 6.78295 |
| Powheg+Pythia | BOTH | 32897.4 | 0.226152 | 0.219841 | 0.0542016 | 0.422241 | 5.75002 |
| Powheg+Herwig | BOTH | 17368.8 | 0.221673 | 0.213703 | 0.040638 | 0.440593 | 5.22084 |

W1_ONLY is dominantly cl and W2_ONLY dominantly lc.
The current likelihood merges the two single states and both-valid mass order.
On identical supported cells:

| SV representation | 1c/ll | lc/cl | 1c/b |
| --- | --- | --- | --- |
| S2 | 0.216588 | 0.284318 | 0.069327 |
| msv_2000 | 0.216764 | 0.284611 | 0.0968663 |
| msv_2000_6000 | 0.216764 | 0.284611 | 0.0968663 |

Eligible weight is respectively
63.0%,
47.8%,
40.0%.
It is mainly added bottom-contamination information with a substantial
support penalty, not evidence for finer charm-calibration mass binning.

## Required SV × score factorial

S0=current SV, S1=S0×exact1c_vs_ll .625,
S2=ordered validity, S3=S2×exact1c_vs_ll .625.

| Representation | 1c/ll contrast | lc/cl contrast |
| --- | --- | --- |
| S0 | 0.209192 | 0.128832 |
| S1 | 0.321524 | 0.156375 |
| S2 | 0.20962 | 0.26593 |
| S3 | 0.321784 | 0.290281 |

Common supported weight is 95.5%
for 1c/ll and 83.3% for lc/cl.
The scalar 1c/ll gain is 0.11233 before and 0.11216 after
ordered validity: unchanged.
Ordered validity improves orientation by itself. Therefore coarse validity
merging does not explain the scalar score's weakness. This factorial cannot
test actual individual-mass × score interactions: that joint parent is absent.

The direct probe-family comparison also uses an identical support intersection,
rather than comparing effect sizes from different eligibility masks:

| Observation family | 1c/ll contrast | lc/cl contrast |
| --- | --- | --- |
| S0 | 0.205705 | 0.125317 |
| S2 | 0.206047 | 0.263795 |
| S3 | 0.318975 | 0.287758 |
| ORDERED_CVSLIGHT_0.7 | 0.284243 | 0.34939 |

Common weight fractions are 93.1%
for 1c/ll and 82.1% for lc/cl.

## Local robustness of the reconstruction candidates

| Coordinate | Candidate | Child | R_1c | sigma | R status | Sherpa→PP | PP→PH |
| --- | --- | --- | --- | --- | --- | --- | --- |
| C77_20_40 | mjj_60_100 | GOOD | 8.48947954644072 | 0.90423023875905 | HEALTHY | 0.571927 | 0.895159 |
| C77_20_40 | mjj_60_100 | BAD | 4.368389236927877 | 0.8167842892113643 | HEALTHY | 0.412103 | 0.952945 |
| C65_20_40 | mjj_60_100 | GOOD | 9.226599906749778 | 2.504196903102413 | WARN_LOW_NEFF | 0.890753 | 0.850503 |
| C65_20_40 | mjj_60_100 | BAD | 4.399225648887676 | 1.9482681898563554 | WARN_LOW_NEFF | 0.835082 | 0.790349 |
| C65_60_140 | mjj_60_100 | GOOD | 24.034429495635674 | 6.070144265092855 | WARN_LOW_NEFF | 0.654143 | 0.796962 |
| C65_60_140 | mjj_60_100 | BAD | 4.651566288069884 | 2.4348750980799347 | WARN_LOW_NEFF | 2.06799 | 1.21367 |
| C77_20_40 | mult3_0.5 | HIGH | 7.682207712153002 | 1.2892290727015907 | HEALTHY | 0.595832 | 0.90552 |
| C77_20_40 | mult3_0.5 | LOW | 7.44042794501236 | 0.8143833954838808 | HEALTHY | 0.471818 | 0.901289 |
| C65_20_40 | mult3_0.5 | HIGH | 17.498331159763346 | 7.263829352815167 | WARN_LOW_NEFF | 0.496334 | 0.836246 |
| C65_20_40 | mult3_0.5 | LOW | 5.804853235765305 | 1.5417058444564098 | WARN_LOW_NEFF | 1.04809 | 0.828447 |
| C65_60_140 | mult3_0.5 | HIGH | 12.231709661349349 | 4.374777040956442 | WARN_LOW_NEFF | 1.39879 | 0.640752 |
| C65_60_140 | mult3_0.5 | LOW | 25.238984277369745 | 5.986091156111756 | WARN_LOW_NEFF | 0.497527 | 1.11331 |

The inclusive purity ordering does NOT imply uniform transfer improvement.
C65 at 60–140 GeV has a small ll denominator: the table flags low-effective-
statistics denominators. mult3 HIGH and LOW likewise give opposite, uncertain
transfer shifts there. Do not choose a universal quality threshold by these
ratios or call a proxy generator-stable in every calibration cell. PH supports
the qualitative proxy interpretation, not removal of local composition mismatch.

## Explicit explanations A–F for the weak scalar-score fit gain

* A (PCBT redundancy): partly, but not fully. The fixed-pT/PCBT common-support
  scalar gain in 1c/ll contrast is material. No source result establishes
  profiled SF information after parent rates/gammas.
* B (ordering loss): supported. Scalar scores are symmetric under jet exchange;
  ordered CvsLight's conditional lc/cl effect is substantially larger.
* C (cc omission): algebraically supported; high-score cc leakage exists, but
  its small inclusive rate does not establish it as the main global cause.
* D (coarse SV blocks score): not supported for validity; factorial score gain
  is unchanged. Actual mass × score unlocking is unavailable, not disproved.
* E (generator instability): partly supported. Even a high-purity scalar
  category has non-unity source transfers, with strong local variation.
* F (only some cells): supported as heterogeneity, not a precision claim.
  Tables show conditional support, contrasts and differing local transfers;
  a fit/covariance study is needed to quantify where information survives.

## Answers to the 25 physics questions

1. Sherpa/PP inclusive R1c is 0.77125/0.63316;
   transfer 0.82096±0.00378.
2. The transfer ranges 0.676–0.895 across ordered pT cells; PCBT-local results
   are preserved in r1c_by_pcbt.csv and r1c_by_pt_pcbt.csv. Global agreement
   cannot replace a local source reference.
3. It is not confined to bad coordinates. C77 low-pT has transfer ≈0.511;
   C65 low/high ≈0.900/0.880 but is ≈86–91% b-containing. Their couplings differ.
4. Yes: mjj BAD exposes lower R1c, greater b contamination and a larger source transfer.
5. Yes: LOW mult3 exposes greater b contamination and a larger transfer.
6. mjj gives the stronger good/bad transfer contrast; mult3 is the stronger
   b-purity/match-quality handle. Both merit separate matched trials.
7. Yes in both proxies. This is association, not a Sherpa matched-truth proof.
8. SV0 merges W1-only/W2-only and discards all SV information when both probes
   are tagged; averaging also loses the both-valid ordered mass relationship.
9. Yes: the single-probe states reveal which probe is charm-like.
10. Mass adds b discrimination; little additional 1c/ll or lc/cl separation.
11. No first-stage mass refinement: nine children worsen signed support;
    the ≥6000 MeV source tail is empty in content and SumW2 for both probes.
12. The scalar is symmetric in probes; useful 1c/ll contrast does not resolve
    flavour ordering and rate/SFc coupling. Generator dependence remains.
13. Not wholly redundant: conditional fixed-pT/PCBT 1c/ll contrast improves
    0.209→0.322. Its prior weak fit improvement is not proof of no information.
14. cc is omitted from its denominator by construction. Inclusive cc leakage
    is small, so it is not the dominant global explanation; HH reveals local cc/b.
15. Yes: scalar lc/cl contrast 0.135 versus ordered CvsLight 0.359 on common cells.
16. Ordered validity does not unlock extra scalar gain. Actual mass unlocking
    is untested because the necessary joint source is unavailable.
17. Yes for lc/cl ordering, not for every separation: 1c/ll is 0.289 ordered
    versus 0.311 scalar on common cells. No unique 'best' scalar metric is claimed.
18. Useful but not generator-invariant. LH/HL Sherpa→PP R1c transfers are
    0.893/0.935; HH is less stable (≈0.777, PP→PH≈0.737) and statistically rare.
19. No: muon top-b responses were not retained jointly before tag selection.
20. Not constructible, so no tag-side purity claim or future tag trial is retained.
21. PH shows the same qualitative purity ordering and smaller overall R1c;
    it also flags rare HH as a robustness limitation. No PH tuning was performed.
22. MIXED: reconstruction-associated composition differences plus missing ordered
    probe response. Visible quality fractions alone explain little of the
    inclusive transfer. Source evidence does not uniquely attribute fitted SF bias.
23. Ordered CvsLight for resolving the specific lc/cl ambiguity; ordered SV
    validity is the lower-category complementary/control representation.
24. Physically plausible later, not currently constructible as a joint
    reco×probe observation. Do not invent a join of marginal parents or W40 now.
25. Preserve an exhaustive ordered-probe count partition in selected PCBT parents,
    inheriting the same W rate/SFs. Implement W31 plus the W20 validity control
    with explicit template support gates; do not add composition freedom.

## Signed support, execution and limits

SOURCE_SUPPORT_AUDIT.csv retains signed net yields and SumW2. Event-level
positive/negative sums are NOT recoverable from merged THnSparse contents;
those columns are blank with a reason, while net-cell sign sums are labelled
separately as lower bounds on cancellation. N_eff<25 warns of >20% relative
source error; it is not a promotion/significance threshold.

| Candidate | Cells with no negative integrated components | Pilot cells |
| --- | --- | --- |
| mjj_60_100 | 19 | 40 |
| mult3_0.5 | 23 | 40 |
| sv_validity | 5 | 40 |
| EXACT1C_VS_LL_0.625 | 24 | 40 |
| ORDERED_CVSLIGHT_0.7 | 9 | 40 |
| ORDERED_PLUS_CURRENT | 0 | 40 |

These integrated counts are warning diagnostics, not an automatic fit-region
whitelist. In particular, ordered score × current SV has negative components
in every pilot cell. Audit the exact source-to-template preprocessing and
allowed total expectations before claiming it can enter an unchanged
HistFactory likelihood. Source information alone does not solve signed support.

Rare truth children have negative net yields, especially in Sherpa. A zero
individual component does not imply a zero total likelihood bin. No clipping,
discarding, nominal filling or changed gamma model was used. Fine/joint
observations need a separately demonstrated support treatment; these source
definitions are frozen, not certified fit-ready. Background support awaits
the focused candidate implementation, not a broad inventory rebuild here.

W00 config generation was attempted without rebuilding. It fails on a missing
published electron WMax90/CvsB histogram needed for the light truth reference;
the exact path is in logs/W00_availability.log. No W00 or candidate fit ran.
This publication blocker does not invalidate the three-signal source diagnosis.

RECONSTRUCTION_DECISION=BOTH_WORTH_TESTING
SV_DECISION=ORDERED_VALIDITY_PREFERRED
SCORE_DECISION=ORDERED_CVSLIGHT
SV_SCORE_INTERACTION=SCORE_GAIN_UNCHANGED
LEADING_SOURCE_MECHANISM=MIXED

Tests and rerun commands are in README.md. The next implementation plan lists
the retained and deliberately deferred trials; no production physics changed.
