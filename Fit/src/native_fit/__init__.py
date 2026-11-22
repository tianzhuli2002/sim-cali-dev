"""Fit of a TREx-built workspace without the TREx minimiser.

The maintained fit of a settings file (``python -m native_fit.run --settings S``):

    genconfig -> TREx h -> (alt_mc) Asimov pseudo-data -> TREx w -> workspace/pseudo-data validation
    -> exact numpy clone fit (likeclone, validated against RooFit) -> native RooFit/Minuit2 refit started at the clone
    optimum (TREx FitPDF NLL with the job's tau constraints) -> accepted result in the TREx result format.

The clone reproduces the RooFit expectations to 1e-9 and the native optimum agrees with the clone within 1e-5 sigma.
The native HESSE errors are not used: in Sherpa-nominal workspaces they are up to 37 % low, while the clone's profile
covariance agrees with profile-likelihood scans. Everything is written inside the fit's
output_root (configs/ and trex-output/<fit tag>/).
"""
