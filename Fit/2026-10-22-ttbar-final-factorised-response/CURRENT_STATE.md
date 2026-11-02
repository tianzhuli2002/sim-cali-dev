# Live state verified

Branch: `refactor/p2-full-architecture`. The repository contained extensive
modified and untracked work before this investigation. It was preserved.
Only this continuation campaign directory is written by this task.

`Fit/reference/current` resolves to `2026-10-20`. Its `FITS.csv` explicitly
identifies corrected Sherpa SL + fixed Pythia DL and labels the old partial-file
conditional-SV fit invalid. The October 22 final report is reused as historical
evidence, not assumed to have tested composition plus conditional SV.

The BNF3 serialized workspaces contain 868 likelihood bins and respectively
784/884 floating coordinates (Herwig/corrected Sherpa). Both baseline fit
results have status 0 and covariance quality 3. No exact workspace or production
configuration is changed. Zll remains frozen.

Source inputs: October 20 v2 `W_ROLE_SOURCE_*SL.csv`, and exact nominal pTSplits
histograms in `/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt`.
No ntuple production or event rescan is needed. Source selections/provenance
are recorded in the existing `W_ROLE_SOURCE_*_PROVENANCE.json` files.
