# Downstream muon tag-side projection

`jobs.split.ttbar.muon_tag_side` is the sole normal Postprocess interface. It requires explicit `baseline`, `variants`, and `shells`. Baseline and variants name minimum nested PCBT WPs for assigned bLep/bHad; shells specify one baseline side and a strictly tighter WP. `selection_catalogue.muon_tag_side_selections` maps the exact exclusive rank domains and rejects unknown WPs, malformed settings, repeated names, and non-nested shells. Tight 65 inside hadronic77 is rank6; its exhaustive control is ranks4,5. Tight leptonic77 inside leptonic85 is ranks4,5,6; its control is rank3. Invalid/untagged assigned-b ranks never enter these tagged selections.

`Postprocess/muon_tag_side.py` reads the exact pre-tag Core, RawGN2, Reconstruction and SVPair schemas. It applies both assigned-b rank cuts once, then projects those axes (and extra assigned-b truth/mbjj axes) out into a transient ROOT TMemFile with the maintained selected-parent names. Existing W projection routines can then reset their remaining axes safely. The original pre-tag source retains the extra assigned-b truth, W-match and mbjj information for source diagnostics.

Existing W core, raw-GN2, optional ordered-score and reconstruction/SV projectors produce separate children under:

```
muonTagSide/<selection>/pTSplits/<existing-region>/<existing-histogram>
```

Muon efficiencyInputs are also retained in each selection tree. The ordinary current-selection output remains available. This adds selected source templates, not independent NFs or simultaneous control-region fits. No physical PCBT/pT definition changes.

Before any selected templates are accepted, a separate current85/77 reduction is compared with the old maintained selected parent in every active family. Sparse coordinates, all flows, contents, SumW2 and exact axes must agree, even if a future configured baseline is tighter. Requested tight+shell partitions must add back to the baseline sparse parent in every family. Signed weights are preserved.

Generation is integrated into the maintained isolated worker and temporary-output atomic-publication path. Full validation, resume-validation and `check --stage inputs` pass the exact tag settings through to a separate readback calculation. That readback reproduces all selection children in transient memory and checks the exact saved tree, axes, contents and SumW2. Missing, extra or malformed objects fail. ROOT live directory traversal is used for TMemFile validation; reading an early serialized directory key can expose stale keys before file close.

## Validation

Four exclusive-rank/nesting/invalid-input tests pass (`PYTHONPATH=. python3 tests/test_muon_tag_side.py`). Python compilation and `git diff --check` pass. Existing Postprocess config-alignment tests pass (2). The broader split-optimisation suite has two existing bLep fixture failures unrelated to tag-side logic: historical score closure 2.43 vs15.105 and an obsolete closure-check-count assertion 146>288; the remaining 18 tests pass.

The maintained runner single-Sherpa smoke passed full validation and published atomically: 28,556 histograms, 146 established compact closure checks plus tag-side sparse/readback gates, 84.5 seconds.

```bash
cd Fit
source setup.sh
PYTHONPATH="src:..:../Postprocess:$PYTHONPATH" python ../Postprocess/runPostprocessing.py make-inputs ttbar \
  --config ../Postprocess/diagnostics/muon_tag_side_2_10/postprocess_runner_preflight.yml --validation full
PYTHONPATH="src:..:../Postprocess:$PYTHONPATH" python ../Postprocess/runPostprocessing.py check ttbar \
  --config ../Postprocess/diagnostics/muon_tag_side_2_10/postprocess_runner_preflight.yml --stage inputs
```

The explicit four-source nine-selection preflight script writes diagnostics only; the normal production path uses `runPostprocessing.py`. Its pilot YAML points to the new dated source/output roots and does not modify the active 1_10 config. Full-stat source selections remain a physics question after these technical gates.

The actual `check --stage inputs` command also passed 1/1 after publication, confirming that the new tag-side settings reach the independent saved-template validator. Systematics remain off; this check explicitly reports NOSYS-only reduced validation.

All four real preflight sources passed current85/77 and tight+shell content/SumW2/flow closure: Sherpa 232.9 s, PP 239.3 s, PH 259.2 s, data 20.4 s. Nine selection trees per source contain 360 ordinary inclusive W pT/PCBT objects each. The final saved-output support inspection passed 36 finite source/selection rows, with nonzero baseline weights/variances and explicit `EMPTY_TINY_VARIANT` for any unsupported tight tiny-sample selection. The full physical projected trees occupy about 233 MB per MC smoke source and 23 MB for data; these intentionally include empty Fit coordinates for all requested selections. This downstream template size is distinct from the modest FastFrames pre-tag-parent storage overhead measured by the production agent. Broader data/background production remains conditional on the full-stat signal source decision.
