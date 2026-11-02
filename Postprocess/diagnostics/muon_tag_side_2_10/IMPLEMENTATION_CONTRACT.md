# Additive pre-tag muon transport

FastFrames adds eight `MuonCalibrationPreTag...Parent` regions to the maintained YAML and defines `jet_bLep_HyPER_PCBT_rank_NOSYS` and `jet_bHad_HyPER_PCBT_rank_NOSYS` in `Root/TtbarSingleLeptonCalibrationFrame.cc`. The current selected parents and weights are unchanged. The existing `TopHad_HyPER_mbjj_NOSYS` already computes assigned bHad+W1+W2 mass in GeV, so no new physics calculation was introduced.

The selection is exactly the current muon baseline, transverse-mass, MET, muon-pT, and HyPER requirements, with both top-b tag requirements removed. Each family copies its current joint W coordinates and adds two categorical top-b ranks. Reconstruction also retains mbjj. Truth parents retain ordered W flavour and add assigned bLep/bHad flavour plus W daughter match count. Truth parents are excluded from data. Missing matching remains the existing -1 category; assigned flavour does not substitute for matching.

Ranks 1..6 denote 100–90, 90–85, 85–77, 77–70, 70–65, 65–0; -1 is invalid and 0 is unused. Downstream nested requirements: WP85 rank>=3, WP77 rank>=4, WP70 rank>=5, WP65 rank>=6. Current85/77 requires bLep>=3 and bHad>=4. bHad77–65 is ranks 4,5; bLep85–77 is rank3. Flavours are light=0, c=1, b=2. Ordered W flavour remains 3*W1+W2.

PARENT_SCHEMA.csv records every axis and exact edge. Existing RawGN2, SVPair, and Reconstruction information each remains joint with the tag state; no auxiliary Cartesian product is created. Each event adds at most one occupied cell per family. Storage is driven by increased acceptance and occupied cells, rather than the product of nominal bins. Tag ranks add eight packed coordinate bits including flow and invalid categories; assigned flavours add six truth bits including flows; mbjj adds six reconstruction bits. Actual bytes and runtime are measured before production.

Current-selection equivalence compares every legacy-family sparse cell after selecting ranks>=3/>=4 and marginalising added coordinates, including flows and SumW2. Full production is forbidden until four sample smoke tests and downstream projection pass. Preflight reports record measured evidence, not assumed compatibility.
