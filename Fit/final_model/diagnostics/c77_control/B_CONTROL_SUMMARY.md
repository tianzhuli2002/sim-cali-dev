# Tag-shell source control summary

The controls use the full-stat tag-side merged pretag raw-GN2 parents. The 85/77 selection is rank(bLep)>=3 and rank(bHad)>=4; 70 is rank>=5 and 77 is rank>=4. Shell and tight are disjoint rank categories and are projected from the same sparse parent.

Internal shell closure: 1228/1228 component cells pass both SumW and SumW2.
Exact C65 T0 closure to the archived K1 templates: 2160/2160 fit-bin rows pass both SumW and SumW2.
The external tag-side merge was independently validated against the prior 1_10 selected parents by exact sparse-cell comparison and 85/77 reproduction; evidence is `Postprocess/diagnostics/muon_tag_side_2_10/FULLSTAT_MERGE_STATUS.md`.

Usable effective statistics is predeclared as shell N_eff(total)>=100, shell N_eff(bl+lb)>=25, and relative uncertainty on the shell bl+lb fraction below 100%. This uses effective counts and weighted uncertainty, not raw entries alone.

| tag side | generator | active pT | f(bl+lb) tight | f(bl+lb) shell | R_enrich ± stat | shell N_eff total | shell N_eff bl+lb | stats usable |
|---|---|---|---:|---:|---:|---:|---:|---|
| BHAD | nominal | all | 0.73361 | 0.87792 | 1.197 ± 0.0143 | 1688.51 | 1460.4 | yes |
| BLEP | nominal | all | 0.72839 | 0.86482 | 1.187 ± 0.0148 | 1943.48 | 1687.24 | yes |
| BHAD | alternative | all | 0.78399 | 0.89918 | 1.147 ± 0.00303 | 30144.1 | 27308 | yes |
| BLEP | alternative | all | 0.7774 | 0.89223 | 1.148 ± 0.00299 | 40000.9 | 36280.3 | yes |

BHAD_SHELL_CONTROL=NOT_INFORMATIVE

BLEP_SHELL_CONTROL=NOT_INFORMATIVE

The archived Sherpa tag-side parent still stores W-daughter match -1 because its producer required event_jet_truth_idx; its output has not been rewritten. The source contains scalar index/count links and the corrected adapter uses them in the separate full-support C65 truth-origin parent. This tag-side parent itself stores assigned bLep/bHad fit flavour but no ancestry link from those candidates to the W pair, so it cannot label top-b versus additional-b origin.
The full-stat parent adds b-tag rank, raw-GN2 child, ordered W flavour, mSV and W-match count jointly; no new FastFrames production is required for these shell gates.
