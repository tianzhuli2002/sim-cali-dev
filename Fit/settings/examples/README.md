# Current examples

The maintained, executable examples are the actual canonical settings:

- Combined data: `Fit/settings_combined.ini`.
- ttbar closure with frozen BNF3: `Fit/settings/ttbar_herwig_validation.ini`
  and `Fit/settings/ttbar_sherpa_validation.ini`.
- Zll closure: `Fit/settings_zll_alt.ini`.

Paths and exact source orientation are explicit in each file; update operator
paths before production. Read `Fit/SETTINGS.md` for the full supported grammar.
The pre-existing `physics_models/` examples describe the previous nested syntax
and remain historical fixtures for the explicit legacy loader. They are not
normal production-parser inputs.
