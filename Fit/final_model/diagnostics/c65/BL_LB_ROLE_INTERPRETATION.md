# C65 b-pair role interpretation

Ordered pair labels are W1 then W2. The exact PCBT rank axes identify which coordinate carries the active probe:

- `65x100`: W1 is active; `bl` has b active and `lb` has b companion.
- `100x65`: W2 is active; `lb` has b active and `bl` has b companion.

This mapping follows the ordered category axis and rank bins in the raw-GN2 parent. It is not inferred from the `bl`/`lb` spelling.

## Integrated role fractions

Fractions below aggregate selected C65 cells over active and companion pT, the three fitted mSV bins, and each raw-GN2 child. Signed SumW is preserved.

| generator | parent | raw child | b active fraction in bl+lb | b companion fraction | SumW(bl+lb) |
|---|---|---|---:|---:|---:|
| alternative | `100x65` | ge6 | 0.9999 | 0.0001 | 3462.32 |
| alternative | `100x65` | inclusive | 0.9998 | 0.0002 | 5280.88 |
| alternative | `100x65` | lt6 | 0.9997 | 0.0003 | 1818.56 |
| alternative | `65x100` | ge6 | 1.0000 | 0.0000 | 7355.95 |
| alternative | `65x100` | inclusive | 0.9999 | 0.0001 | 10572.1 |
| alternative | `65x100` | lt6 | 0.9998 | 0.0002 | 3216.2 |
| nominal | `100x65` | ge6 | 1.0000 | 0.0000 | 2733.06 |
| nominal | `100x65` | inclusive | 1.0000 | 0.0000 | 4023.32 |
| nominal | `100x65` | lt6 | 0.9999 | 0.0001 | 1290.26 |
| nominal | `65x100` | ge6 | 1.0000 | 0.0000 | 5565.87 |
| nominal | `65x100` | inclusive | 1.0000 | 0.0000 | 7890.1 |
| nominal | `65x100` | lt6 | 0.9999 | 0.0001 | 2324.23 |

A dominant b-active fraction means b-containing templates directly occupy the SFc-sensitive probe coordinate. A dominant b-companion fraction means the active probe is light in those pairs, so the pair-average mSV can transmit companion-jet b-shape changes into the charm-sensitive observable.
The ordered pair fractions do not identify top-b leakage versus additional b. See `W_MATCH_ORIGIN_AUDIT.md` for the truth-link limits.
