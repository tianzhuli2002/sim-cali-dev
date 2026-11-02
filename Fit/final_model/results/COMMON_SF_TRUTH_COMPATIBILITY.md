# Common-SF truth compatibility audit

Status: **NOT EVALUATED: exact comparison coordinates are unavailable**

The existing truth table was checked before any combined fit. `K1_REFERENCE`
provides b, c, and light C65 truth coordinates on the common ttbar bins
`[20,40)`, `[40,60)`, `[60,140)`, and `[140,400)` GeV. `Z3_REFERENCE`
provides light C65 coordinates on the Zll-native bins `[20,50)`, `[50,100)`,
`[100,150)`, and `[150,300)` GeV; it has no b or c truth coordinates in the
consolidated table. There are no exact common pT intervals, and the stored
truth table has no sub-bin numerator/denominator yields for a valid rebinning.

Therefore no `R_f^tt / R_f^Z` compatibility ratio can be formed without
changing the pT definition or inventing a weighting prescription. Nearest-bin
pairing and arithmetic averaging are not valid substitutes. A future combined
common-SF injection must first provide exact matched pT truth projections for
each shared flavour, including b and c if those SFs are floated jointly.

| Quantity | K1 ttbar | Z3 Zll | Result |
|---|---|---|---|
| C65 light truth pT bins | 20–40, 40–60, 60–140, 140–400 GeV | 20–50, 50–100, 100–150, 150–300 GeV | No exact interval match |
| C65 b/c truth coordinates | Available | Not present in consolidated Z3 truth table | Cannot compare |
| Transfer compatibility | — | — | Deferred until exact common-grid truth exists |

Machine status: `COMMON_SF_TRUTH_COMPATIBILITY=NOT_EVALUATED_INCOMPATIBLE_PT_GRIDS`.
This audit does not run or authorize the combined fit.
