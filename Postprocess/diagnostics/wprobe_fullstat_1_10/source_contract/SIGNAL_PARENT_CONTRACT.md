# Full-stat signal source contract

Authoritative inputs are the three exact files under `/data/leet/FFTutorial/sim_cali_postprocess_1_10/all`. The CSV
contains the exact ROOT keys, classes, dimensions, axis names/titles/edges,
entries, SumW and SumW2; no parent substitution or file discovery was used.
`source_contract/RUN.json` records sizes, mtimes, ROOT version and elapsed time.

| Sample | Parent | D | Entries | sumW | sumW2 |
| --- | --- | --- | --- | --- | --- |
| Sherpa | MuonCalibrationTruthParent | 6 | 5614917.0 | 557189.5940851334 | 1423935.599768254 |
| Sherpa | MuonCalibrationReconstructionTruthParent | 9 | 5614917.0 | 557189.5940851334 | 1423935.5997682542 |
| Sherpa | MuonCalibrationSVPairTruthParent | 8 | 5614917.0 | 557189.5940851334 | 1423935.5997682537 |
| Sherpa | MuonCalibrationRawGN2TruthParent | 16 | 5614917.0 | 557189.5940851334 | 1423935.599768254 |
| Sherpa | MuonCalibrationParent | 5 | 5614917.0 | 557189.5940851334 | 1423935.5997682544 |
| Sherpa | MuonCalibrationReconstructionParent | 7 | 5614917.0 | 557189.5940851334 | 1423935.5997682542 |
| Sherpa | MuonCalibrationSVPairParent | 7 | 5614917.0 | 557189.5940851334 | 1423935.5997682542 |
| Sherpa | MuonCalibrationRawGN2Parent | 15 | 5614917.0 | 557189.5940851334 | 1423935.599768254 |
| Powheg+Pythia | MuonCalibrationTruthParent | 6 | 8300591.0 | 635293.5263775964 | 105814.0310879253 |
| Powheg+Pythia | MuonCalibrationReconstructionTruthParent | 9 | 8300591.0 | 635293.5263775963 | 105814.0310879253 |
| Powheg+Pythia | MuonCalibrationSVPairTruthParent | 8 | 8300591.0 | 635293.5263775964 | 105814.0310879253 |
| Powheg+Pythia | MuonCalibrationRawGN2TruthParent | 16 | 8300591.0 | 635293.5263775964 | 105814.03108792528 |
| Powheg+Pythia | MuonCalibrationParent | 5 | 8300591.0 | 635293.5263775963 | 105814.0310879253 |
| Powheg+Pythia | MuonCalibrationReconstructionParent | 7 | 8300591.0 | 635293.5263775963 | 105814.03108792531 |
| Powheg+Pythia | MuonCalibrationSVPairParent | 7 | 8300591.0 | 635293.5263775963 | 105814.03108792531 |
| Powheg+Pythia | MuonCalibrationRawGN2Parent | 15 | 8300591.0 | 635293.5263775964 | 105814.03108792531 |
| Powheg+Herwig | MuonCalibrationTruthParent | 6 | 4478716.0 | 577717.1857876858 | 165852.4640552539 |
| Powheg+Herwig | MuonCalibrationReconstructionTruthParent | 9 | 4478716.0 | 577717.1857876858 | 165852.4640552539 |
| Powheg+Herwig | MuonCalibrationSVPairTruthParent | 8 | 4478716.0 | 577717.1857876858 | 165852.46405525386 |
| Powheg+Herwig | MuonCalibrationRawGN2TruthParent | 16 | 4478716.0 | 577717.1857876859 | 165852.4640552539 |
| Powheg+Herwig | MuonCalibrationParent | 5 | 4478716.0 | 577717.185787686 | 165852.46405525392 |
| Powheg+Herwig | MuonCalibrationReconstructionParent | 7 | 4478716.0 | 577717.1857876858 | 165852.4640552539 |
| Powheg+Herwig | MuonCalibrationSVPairParent | 7 | 4478716.0 | 577717.1857876858 | 165852.4640552539 |
| Powheg+Herwig | MuonCalibrationRawGN2Parent | 15 | 4478716.0 | 577717.1857876859 | 165852.4640552539 |

All 24 required signal objects exist. The four truth parents have dimensions
6 (baseline), 9 (reconstruction), 8 (SV pair), 16 (raw/ordered GN2).
Their reco counterparts are data-safe schemas of dimensions 5, 7, 7, 15;
data files were not needed or read for this source study.

All families share the baseline selection and match flavour/pT/PCBT marginals
in contents and SumW2. Maximum absolute difference is 6.781192496e-9; the
existing scaled tolerance is 1e-9 times the maximum baseline content/variance.
The analysis uses half-open [20,40), [40,60), [60,140), [140,400) GeV bins,
ordered W1≥W2 pT cells and all six physical PCBT ranks. Excluded pT/flow
support is explicitly tabulated in OUTSIDE_CALIBRATION_SUPPORT.csv.

Reconstruction has mjj, mult3 and MC match-count jointly with baseline
coordinates. SV pair has individual masses jointly with baseline coordinates.
Raw GN2 has primitive ordered scores, statuses, scalar scores and encoded SV
jointly. No parent contains individual mSV1/mSV2 jointly with charm scores,
or reconstruction proxies jointly with individual masses/charm scores.
Separate marginal parents cannot be joined into an event-level cross-product.

Sherpa has ordered fitted truth flavour but lacks usable upstream W matching:
its match count is unavailable. PP/PH provide partial match-count information.
Unknown matching is not counted as wrong assignment.
