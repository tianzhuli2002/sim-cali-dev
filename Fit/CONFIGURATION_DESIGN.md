# Implemented configuration direction

INI → strict parser → immutable typed `FitSettings` → existing resolved
`FitModel` source roles → statistical blocks → validation → TREx text.
The parser constructs objects directly. The old INI translator is available
only through an explicitly invoked legacy loader; production never calls it.

Public sections: `[fit]`, `[paths]`, `[samples]`, `[scale_factors]`, `[ttbar]`,
`[zll]`, plus the genuinely separate `[cdi]` and `[plotting]` concepts.
`fit.profile = ttbar|zll|combined` selects topology scope only. `target` is
`data|alt_mc|asimov`; it does not select SF policies or generators.

All active source roles live in `[samples]` with topology prefixes. Zll
`zll_yields` owns yields and the calibration denominator; `zll_templates` owns
conditional auxiliary shapes. Both default to the explicit nominal source.
Distinct owners resolve through one shared, exact mapped-source contract;
there is no filename inference or source-directory search.

`[scale_factors] b,c,l` remains mandatory: float, cdi, truth, fixed:<number>,
Gaussian:<percent>% (lowercase `gaussian`). These are existing policies.
`[zll] light_65 = inherit|free|fixed|constrain|tie_to_70` is independent of profile.
Fixed defaults to unity. Constrain requires a positive fractional sigma and
uses the generic INI generator's existing Gaussian-on-SF mathematics. The
October RooFit log constraint remains a separate campaign implementation;
no interface rename silently substitutes a different prior distribution.

`*_bins` contains explicit increasing edges, comma-separated without Python
literals. Booleans have exactly the values `true|false`. Missing, irrelevant,
unknown or contradictory choices fail. Validated mLB/score boundaries remain
validated constants, rather than accepting arbitrary unsupported projections.

Normal config generation is `genconfig --settings FILE`; fitting and
alternative pseudo-data preparation use a thin workflow front-end over the
existing protected implementations. Existing deterministic TREx names and
paths remain unchanged. No settings hashes enter paths.

Generated `settings.ini` is the exact input; `model.json` contains resolved
choices and complete statistical blocks; the existing `configs/config_*.config`
remains the TREx input. Model equality includes numeric AntiSF coefficients,
attachments, input mapping, MC-stat and all rendered statistical blocks.
No schema version or migration framework is introduced.

Postprocess keeps `python3 Postprocess/runPostprocessing.py JOB TOPOLOGY`.
Its production YAML describes sources and required projection products;
diagnostic configuration remains separate. Existing merge/projection and
atomic publication implementations are reused. Yield/template mapping is an
explicit product with tested per-parent yield/error contracts.

Historical settings retain their bytes and mathematical meaning. Old syntax
requires `config_tools.legacy_settings` explicitly; archived relative paths
require their recorded original base directory. Diagnostic models remain
recoverable but are not accepted by the normal production parser.
