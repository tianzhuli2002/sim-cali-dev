# Muon top-b tag-side feasibility

MUON_TAG_VARIANT_FEASIBILITY=REQUIRES_NEW_FASTFRAMES

Root/TtbarSingleLeptonCalibrationFrame.cc and the live YAML apply the muon
HyPER bLep85+bHad77 selection before all W baseline, reconstruction, SV-pair,
raw-score and W-origin parents are filled. Their audited axes contain W
coordinates, not the joint bLep/bHad PCBT responses. Tightening bLep85→77
requires event-by-event bLep rank jointly with the W coordinates; this was not
stored. A fail85 complement also requires events rejected before these parents.

Electron_basic_final_HyPER_BQualityDiagnosticsReco/Truth does contain detailed
tag-side information, but is an ELECTRON population. It cannot stand in for
the muon W-probe population. Selected 1D controls cannot reconstruct the joint
alternative muon likelihood.

No tag-side source scan is performed. No tag-side candidate is retained.
For a later dedicated tag study the exact missing input is a pre-tag MUON
HyPER parent with bLep and bHad PCBT ranks jointly with ordered W pT/PCBT,
flavour and reconstruction coordinates, including fail-tag events. This task
requires no new FastFrames for its retained observation candidates.
