# W and top reconstruction variables in the C65 tag shells

The exact 14D `MuonCalibrationPreTagReconstructionTruthParent` was projected
for C65 ordered W pairs in the bHad and bLep tag-shell selections. The
projection integrates over the raw-GN2 child because that axis is absent from
this parent. It includes W-pair mass (`W_HyPER_mjj`), the HyPER three-jet score
(`hyper_mult3`), and hadronic-top mass (`TopHad_HyPER_mbjj`).

The projection contains 67,702 observable-bin rows. All 26,238 tight-plus-shell
closure rows pass independently in SumW and SumW2. The CSV also records each
bin's effective count, component integral, normalized component-bin yield,
and `ll+lc+cl` versus `bl+lb` integrals.

`W_HyPER_mjj` uses 10 GeV bins, so the 60.4 and 100.4 GeV edges for
`|mjj−80.4 GeV|<20 GeV` cannot be represented exactly. No W-mass cut is frozen
from this parent. These variables can support source diagnostics, but this
projection does not establish a raw-GN2-child fit split or justify a new
candidate fit.

Machine-readable outputs:

- `B_CONTROL_RECONSTRUCTION.csv`
- `B_CONTROL_RECONSTRUCTION_CLOSURE.csv`
