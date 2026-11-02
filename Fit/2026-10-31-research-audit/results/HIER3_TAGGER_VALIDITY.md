# HIER3 parent-tagging validity finding

**Observation (verified in code):** `region_splits.zll_hier3_histoname` reads
`pTSplits/ZllCalibrationJoint65/...`; Postprocess builds this path from
`ZllCalibrationGN2NominalPtJointTruth`, selecting nominal GN2 rank 6 (the
exclusive 65–0 interval). In contrast, the maintained Z renderer chooses its
parent sample/region tagger from `[zll].tagger`, which was `GN2Flip` in the
combined and standalone canonical settings. HIER3 is defined by CvsLight/raw
GN2 categories inside nominal-GN2 PCBT65, so those three children do not cover
the GN2Flip PCBT65 parent and cannot replace it in a Flip calibration.

**Interpretation:** treating these templates as a HIER3 split of GN2Flip
PCBT65 would break the intended exhaustive/disjoint PCBT partition and make
the 65 AntiSF complement/source ownership physically inconsistent. This is a
source/selection mismatch, not an SF-boundary or minimizer issue.

**Decision implemented:** the canonical settings that enable this particular
HIER3 source now explicitly select `GN2v01`: `settings_combined.ini`,
`settings_zll.ini`, and `settings_zll_factorised.ini`. The canonical parser
also rejects `hier3=true` with `tagger=GN2Flip` until a correctly routed Flip
joint parent and data projection exist. This intentionally changes the Zll
PCBT parent selection in those three settings; it is not a silent template
fallback. The combined-alt setting has `hier3=false` and remains GN2Flip.

This establishes consistency with the currently implemented HIER3 parent. It
does **not** establish that the final scientific calibration must use nominal
GN2 rather than GN2Flip. A future Flip HIER3 fit requires a separate joint
parent carrying the Flip PCBT rank and auxiliary HIER3 variables, plus data
projection and closure. The current observed-data HIER3 projection is still
missing, so no fit using these settings is validated by this audit alone.
