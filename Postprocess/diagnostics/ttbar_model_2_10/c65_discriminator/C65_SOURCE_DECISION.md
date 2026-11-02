# C65 discriminator source decision

C65_DISCRIMINATOR_DECISION=RAW_GN2
CURRENT_RAW_GN2_SOURCE=AVAILABLE_USEFUL
CVSB_SOURCE=UNAVAILABLE_EXACT_JOINT_INFORMATION

The authoritative three 1_10 merged Run 3 ROOT files were opened and every Muon-region object key inspected (`MUON_ROOT_OBJECT_INVENTORY.csv`). The 16-dimensional `MuonCalibrationRawGN2TruthParent` contains the encoded SV observable, ordered W pT/ranks, ordered raw b-discriminants, ordered c-vs-light scores/statuses, event charm scores/status and ordered truth pair flavour. Exact actual-axis edges are recorded in `RAW_GN2_PARENT_SCHEMA.csv`. Muon D1c diagnostics also contain c-vs-light, not native pb/pc/pu/ptau. CvsB and logC/B appear only in electron bLep diagnostics and cannot provide a muon W population comparison.

The maintained raw discriminator is `jet_GN2v01_b_discriminant_NOSYS`, transported into `probe_W{1,2}_HyPER_GN2`. Higher is more b-like. The exact threshold is 6, and this is an actual edge on both ordered axes. The 65-slot discriminant selects the child; the 100 slot is unchanged. Child definitions match maintained Postprocess: `GN2lt6` includes lower flow, `GN2ge6` includes upper flow. No bin-centre cut or new classifier was used. Probabilities/statuses are not an extra acceptance cut.

`RAW_GN2_VS_CVSB.csv` contains 198 raw-source rows: three generators × two orientations × 11 pT scopes (inclusive and ten triangular physical cells) × parent/low/high. Physical pT intervals are half-open 20–40,40–60,60–140,140–400 GeV for both probes. All SV flow categories are included. Signed source weights and SumW2 are preserved; net-positive/negative filled-cell sums identify component support. Such sums describe net histogram cells, not underlying positive/negative event counts. All nine ordered flavour classes remain separate; pair-level charm-containing and b-containing fractions overlap for cb/bc.

|Generator|Orientation|b fraction below 6|b fraction at/above 6|N_eff below 6|N_eff at/above 6|
|---|---|---:|---:|---:|---:|
|Sherpa|100 x 65|0.6357|0.9872|1118|1797|
|PP|100 x 65|0.6820|0.9938|19490|26347|
|PH|100 x 65|0.7127|0.9940|10054|13702|
|Sherpa|65 x 100|0.7000|0.9899|1584|2910|
|PP|65 x 100|0.7529|0.9951|30436|55498|
|PH|65 x 100|0.7911|0.9966|16614|30880|

The existing threshold 6 makes an almost pure b-containing high child and a materially less b-rich low child in every generator. The low children still have large b contamination and visible generator dependence. The CSV provides charm and bottom yields, ll/1c and lb/bl/cb/bc/bb composition, effective statistics, raw-child yield transfers and fraction transfers. Independent-generator yield-transfer uncertainties and covariance-aware b-fraction source uncertainties are included. The selected 65-probe probability-invalid fraction is zero in these source scopes; this does not imply all broader parents have zero invalid occupancy.

CvsB is `pc/(pc+pb)` and logC/B requires pc/pb. No exact joint source axis stores these values or required probabilities for muon W probes. Reconstruction from b-discriminant plus c-vs-light would in any case lose the independent pu/ptau mixture: the maintained b-discriminant helper uses `.20 pc+.01 ptau+.79 pu`, whereas c-vs-light uses `pc/(pc+pu+ptau)`. Finite score bins lose additional precision. Therefore neither a transformed bin centre nor electron truth composition can supply an exact CvsB threshold source study.

The matched K1 fit confirms useful profiled information from the existing raw
GN2 split at 6. Against W00, the maximum SFc65 pull falls from 57.50 to 3.35,
the median SFc65 pull from 18.78 to 2.48, and the mean absolute SFc65 bias
from about 1.97 to 0.44. All four SFc65 coordinates move off their upper fit
boundary. Their median reported error increases from 0.121 to 0.215; the
baseline errors were evaluated at boundary-saturated values, so this increase
is not a clean loss-of-precision comparison. Across all floating SFs, median
uncertainty is unchanged (0.02720 versus 0.02712). The maximum SFc65–lb/bl
correlation is moderate (0.37), up from 0.05, and the split high-score
regional residuals are within 0.8 observation-SumW2 units. Low-score regions
retain residuals up to about 2 units. The exact CvsB alternative remains
unavailable, so the fit supports raw GN2 without claiming superiority to an
unmeasured discriminator.

Conditional truth-SF stability and the independent tag-selection scan remain
open. No new FastFrames axes were added by this fit.

Reproduction in the native FastFrames environment:

```bash
PYTHONPATH=.:Postprocess:Fit/src:$PYTHONPATH PYTHONDONTWRITEBYTECODE=1 \
python3 Postprocess/diagnostics/ttbar_model_2_10/c65_discriminator/source_scan.py
```
