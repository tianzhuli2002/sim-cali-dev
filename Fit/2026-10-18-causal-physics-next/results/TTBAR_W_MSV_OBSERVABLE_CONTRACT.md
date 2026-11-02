# W-side mSV observable contract

## Observation

The W-probe fit histogram is named `jet_bLep_SV_mass`, but the W-probe projection does **not** use the selected bLep jet's SV mass. In `Postprocess/ttbar_projection.py`, `_ttbar_w` reads `average_SV_mass_Wjets_HyPER` from `MuonCalibrationTruthParent` and writes its projection to a ROOT key named `jet_bLep_SV_mass_ptW1_..._ptW2_...`. The output name is a legacy label and is physically misleading for this W-probe family.

The generated fit templates therefore use an event-level W-pair SV observable built from the two HyPER-selected W jets. It is not a candidate-level W1 or W2 mass, and it is not the bLep SV mass.

## Definition

`Root/TtbarSingleLeptonCalibrationFrame.cc` defines `ljets_SV_Mass_average_HyPER_NOSYS` from the SV-mass vector and `W1_indexHyPER_NOSYS`, `W2_indexHyPER_NOSYS`. `Root/Variables.cc::averageLightJetsSVMass` applies this encoding:

- both W jets have finite positive SV mass: return their arithmetic mean, capped at 9.9 GeV;
- only W1 has a valid SV: return `10 GeV + mSV(W1)`, capped at 19.9 GeV;
- only W2 has a valid SV: return `20 GeV + mSV(W2)`, capped at 29.9 GeV;
- neither has a valid SV, either index is negative, or either index is out of range: return `−1000 MeV`.

An SV is valid when its mass is finite and strictly positive. The one-valid-SV encoding makes SV availability and which ordered W leg has the SV part of the fit observable. A conditional shape mode can therefore absorb changes in this discrete reconstruction state as well as changes in the mass distribution when both vertices are present.

## Selection and axes

The source parent is selected with the muon calibration requirements, including the HyPER event selection, bLep tag requirement at 85, and bHad tag requirement at 77. The Postprocess W projection then selects the ordered W1 and W2 pT cells, their exclusive PCBT ranks, and (for simulated samples) the ordered fit-flavour pair. The projected observable is the encoded W-pair SV value above.

The configured source axis has 80 edges (79 regular bins) from `−1000` to `30000 MeV`, including the 0–6 GeV region in 250 MeV steps and the encoded one-valid-jet regions. The retained response-vector comparison reads the 79 regular bins and ROOT underflow, for 80 coordinates per template; overflow is excluded by that diagnostic. No averaging or leg ordering is performed by Postprocess beyond the explicit two-mass encoding above.

## Consequence for the causal study

The existing conditional-mSV fit and common-mode results are measurements of this encoded W-pair observable, not a single-jet fragmentation/SV response. Their marginal response may contain W reconstruction and SV-availability mixture. The existing cosine (`0.305`, covariance-weighted) still tests whether the two generator differences share a marginal direction, but it does not establish a common response at fixed `2W × hard W flavour × tag state`.

The exact observable contract is now established from the live C++ definition, FastFrames variable mapping, Postprocess source-to-output projection, and retained fit-template reader. The fixed-state conditional comparison remains blocked by the missing truth-enabled single-lepton event inputs. No likelihood parameter was changed.
