# C65/C77 W-probe observable separation ranking

`S_sep = 0.5 Σ (p_i-q_i)^2/(p_i+q_i)` compares normalized ll+lc+cl with bl+lb distributions. Non-finite, signed-bin, and non-positive-integral distributions are marked unusable in the CSV; no clipping or threshold scan is applied.
The ranked cells include the exact available C65/C77 pT support. C65 raw-GN2 child is not used for this ranking because the reconstruction and SV parents do not contain the raw child jointly.
Truth-only `wprobe_W_daughter_match_count` is retained in its audit table but excluded from candidate ranking because it is not observable in data.

| rank | variable | WP | active pT | S_sep nominal | S_sep alternative | absolute generator difference | N_eff signal nominal | N_eff b nominal |
|---:|---|---|---|---:|---:|---:|---:|---:|
| 1 | pair_max_CvsLight | C65 | 60-140 | 0.28123 | 0.23896 | 0.042271 | 310.04 | 2550.6 |
| 2 | active_CvsLight | C65 | 60-140 | 0.27994 | 0.23767 | 0.042274 | 310.04 | 2550.6 |
| 3 | P_one_c_vs_ll | C65 | 60-140 | 0.27253 | 0.23979 | 0.032748 | 310.04 | 2550.6 |
| 4 | P_one_c | C65 | 60-140 | 0.22346 | 0.16757 | 0.05589 | 310.04 | 2550.6 |
| 5 | active_CvsLight | C65 | 20-40 | 0.23099 | 0.15409 | 0.076894 | 206.2 | 1334.7 |
| 6 | hyper_mult3 | C77 | 140-400 | 0.22187 | 0.16142 | 0.060447 | 216.35 | 120.31 |
| 7 | active_CvsLight | C65 | 140-400 | 0.21111 | 0.14816 | 0.062951 | 65.123 | 586.19 |
| 8 | P_one_c_vs_ll | C65 | 140-400 | 0.20281 | 0.15279 | 0.050019 | 65.123 | 586.19 |
| 9 | W1_mSV | C65 | 60-140 | 0.17611 | 0.15427 | 0.021839 | 310.04 | 2550.6 |
| 10 | hyper_mult3 | C65 | 140-400 | 0.16404 | 0.15311 | 0.010936 | 65.123 | 586.19 |
| 11 | W1_mSV | C65 | 140-400 | 0.17139 | 0.12864 | 0.042752 | 65.123 | 586.19 |
| 12 | hyper_mult3 | C65 | 60-140 | 0.16472 | 0.12732 | 0.037396 | 310.04 | 2550.6 |

`W_HyPER_mjj` is stored in 10 GeV bins, so the requested |mjj−80.4 GeV|<20 GeV window has nonrepresentable 60.4 and 100.4 GeV edges. No GOOD_W threshold is frozen from this parent.
Individual per-jet GN2 probabilities, W-probe CvsB, and log(pc/pb) are not stored in the compact W-probe parents. The available CvsLight, pair-level charm-probability, W mass, three-jet score, per-jet SV mass, and SV state do not all share the raw-child axis.
