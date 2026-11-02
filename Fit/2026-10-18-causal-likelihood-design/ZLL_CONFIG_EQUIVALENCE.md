# Zll generator config equivalence audit

The six settings use one common template and campaign-local overlay of explicit Postprocess inputs. Each MadGraph/Powheg pair shares the same start, nominal Sherpa, six backgrounds, region model, direct-truth policy, normalisations, minimiser, MC-stat/pruning and systematics. Only fit name/output root and the alternative Z+jets sample differ in the INIs.

The generated TREx configs were compared line-by-line after normalising `Job`, `OutputDir`, the alternative sample token, and generator-derived fixed `SFb`/`SFc` `Nominal` values. Direct-truth values are expected to differ because each alternative is fixed to its own source truth and are independently checked by `audit_zll_direct_truth.py`.

| Start | TREx lines | Regions | Sample blocks | Fixed direct-truth SFs | Derived SF values differing | Unexplained config lines | Result |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.75 | 2724 | 52 | 208 | 40 | 40 | 0 | PASS |
| 1 | 2724 | 52 | 208 | 40 | 40 | 0 | PASS |
| 1.5 | 2724 | 52 | 208 | 40 | 40 | 0 | PASS |

This certifies generated TREx configuration symmetry; it does not certify that the staged ROOT files share a complete production lineage. The generated `HistoPath` points to the campaign `splitByPt` overlay. The Sherpa and MadGraph fit ROOTs resolve to the 16_10 split directory, while their staged `all` aliases resolve to 1_10. The live Postprocess config declares `output_root=/home/leet/FF/sim_cali_postprocess_16_10` and a FastFrames merge source under `output_histograms_sim_cali_Zll_16_9`, but the corresponding Sherpa/MadGraph `all` roots are not present under that declared output root. No archived merge manifest links those all/split files. The prior fit snapshot has matching path, byte count and recorded SHA256 for the current Sherpa nominal and six common-background split ROOTs; it does not contain either alternative Z+jets ROOT. Powheg input PFNs and per-file sum weights are checked against their catalog, but its 200 FastFrames shards also lack a recorded shard-to-merged-ROOT manifest. See `results/ZLL_INPUT_LINEAGE.csv` and `results/ZLL_PROVENANCE_AUDIT.csv` for the observed paths, prior hash comparisons and remaining provenance gaps.
