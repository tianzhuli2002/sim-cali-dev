# Finite-upper-edge check

This compares the maintained half-open projection with the old calculation
emulated directly on the same Run-3 parent histograms. The old value integrates
from the lower edge through every remaining visible pT bin and overflow. The new
value stops below the stated finite upper edge.

| topology | region / flavour | pT | old | new | relative change |
| --- | --- | ---: | ---: | ---: | ---: |
| ttbar | Electron pass70 / inclusive | 140–400 | 3140.263 | 3115.252 | -0.80% |
| ttbar | Electron pass70 / b | 140–400 | 3111.434 | 3088.259 | -0.74% |
| ttbar | Electron pass70 / c | 140–400 | 23.503 | 22.222 | -5.45% |
| ttbar | Electron pass70 / light | 140–400 | 5.326 | 4.770 | -10.43% |
| Zll | GN2Flip pass70 / inclusive | 150–300 | 1302.593 | 1068.366 | -17.98% |
| Zll | GN2Flip pass70 / b | 150–300 | 1023.113 | 875.987 | -14.38% |
| Zll | GN2Flip pass70 / c | 150–300 | 89.060 | 70.175 | -21.21% |
| Zll | GN2Flip pass70 / light | 150–300 | 190.420 | 122.205 | -35.82% |

These are physics-visible template-yield changes, especially for the Zll native
tail and its light component. They are explained by excluding pT at or above 400
GeV (ttbar common) or 300 GeV (Zll native), including overflow. The full numeric
table is in `pt_interval_comparison.csv`.
