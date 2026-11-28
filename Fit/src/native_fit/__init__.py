"""Research cross-check of a TREx-built workspace without the TREx minimiser (``runfit --settings S --fitter native``).

    exact numpy clone fit (likeclone, validated against RooFit) -> native RooFit/Minuit2 refit started at the clone
    optimum (TREx FitPDF NLL with the job's tau constraints) -> accepted result in the TREx result format.

The clone reproduces the RooFit expectations to 1e-9 and the native optimum agrees with the clone within 1e-5 sigma.
The accepted covariance is the clone's profile covariance (it agrees with profile-likelihood scans); the native HESSE
errors are not used. The ordinary fit is TRExFitter itself (``runfit``, workflow_tools.run_fit).
"""
