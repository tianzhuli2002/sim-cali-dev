# Exact next implementation plan — no candidate fits in this task

## ALREADY_IMPLEMENTED_AND_REUSABLE

* Exact merged baseline, Reconstruction, SVPair and RawGN2 truth/reco parents.
* Postprocess/wprobe_auxiliary.py: family_axes and marginal validation.
* wprobe_candidate_catalogue.py: WObservation geometry, labels and validation.
* Postprocess/wprobe_candidates.py: project_w_candidates, complete contents/
  SumW2 closure, ROOT writing and saved-projection validation.
* Postprocess/ttbar_projection.py: existing scalar/ordered charm partition
  paths and score validity; do not reimplement GN2 formulas.
* Fit/src/config_tools/wprobe_observation.py: parse_observation and replacement
  of regions/samples with inherited existing NF/SF attachments.
* Fit/src/config_tools/arguments_utils.py: _parse_wprobe_charm_split returns
  one ScoreSplitSettings; existing scalar and ordered score geometry works.
* Existing shared physical SF/AntiSF resolution and W per-pT-pair parent rate.
* Validated W00 process-owned bLep Base A90⊕X90 architecture, mLB/CvsB,
  charm-rate gaussian20%, odds migration nominal_ttbar owner: unchanged.

## POSTPROCESS_CONFIG_CHANGES_REQUIRED

Do not change configs during source diagnosis. In the next task add only the
retained definitions to Postprocess/configs/postprocess.yml's
jobs.split.ttbar.wprobe_candidate_splits (validated by postprocess_context.py):

* W10: family=mjj_window (small extension below), parents=[100x77,77x100,
  100x65,65x100], edges=[60,100] GeV. GOOD/BAD/INVALID; original encoded SV.
* W11: family=mult3, same parents, edges=[0.5]. Existing invalid/bin0/bin1
  names correspond to INVALID/LOW/HIGH; retain those physical output names.
* W20: family=sv_state, same parents, edges=[]; neither/W1only/W2only/both;
  one count per child, aggregating the existing encoded-SV fit support.
* W30: jobs.split.ttbar.wprobe_score_splits, score=exact1c_vs_ll,
  mode=binary, edges=[0.625], invalid=separate, same parents.
* W31: jobs.split.ttbar.wprobe_score_splits, score=ordered_c_vs_light,
  mode=ordered, edges=[0.7], invalid=separate, same parents;
  one count per child, not the current-SV×score cross-product.

Score sections are currently driven by the maintained generic score projection
path, not auxiliary-family guessing. Do not route them through SVPair or
recompute stored scalar values from coarsely binned primitive probabilities.
No new mSV edges, score sweeps or nominal defaults are required.

Before projection publication, audit actual nine-flavour child templates,
current-SV bins, all required samples and expectation support. Record an
explicit per-trial pT/PCBT replacement whitelist. Preserve the unsplit parent
in every excluded cell; never omit population or fill missing samples. The
source definitions are fixed here, but a supported whitelist is a prerequisite
for creating runnable settings. Do not turn negative support into q=0.

## POSTPROCESS_CODE_CHANGES_REQUIRED

* wprobe_candidate_catalogue.py / WObservation: add only mjj_window to the
  existing reconstruction geometry. Categories good,bad,invalid; good
  60≤mjj<100, bad other nonnegative mjj including overflow, invalid<0.
  This prevents existing mjj's below/good/above bins from accidentally becoming
  a different four-child trial than the frozen three-child window.
* Postprocess/wprobe_candidates.py / project_w_candidates: resolve mjj_window
  to W_HyPER_mjj; use the existing complete partition/closure machinery.
* Catalogue + projector: add optional pt_cells (list of exact ordered-pT labels
  used in generator_transfer/r1c_by_pt.csv; default all ten cells). The frozen
  initial scope is all ten; any support-driven restriction must be explicitly
  recorded before fits. Allow this ordered-pT/PCBT whitelist and skip
  replacement for unsupported cells without changing their parent population.
  The current parent-only selection cannot safely express this support gate.
* Score projection path in Postprocess/ttbar_projection.py: carry the same
  explicit pT whitelist through scalar/ordered score generation if needed.
* selection_catalogue.py and Postprocess/postprocess_context.py /
  _validate_wprobe_score_splits: validate the retained score-parent scope.
  Current scalar validators omit 100x65/65x100; current ordered CvsLight uses
  the raw-PCBT65 parent validator and rejects 100x77/77x100. The full raw-score
  source actually contains all four. Extend only the selected score capability
  domains, not the independent RAW_GN2_PARENT_PAIRS discriminator model.

These are required small implementation gaps, not changes authorised here.
No implicit repair, silent fallback or new workflow is proposed. For other
retained geometry/formulas: NONE.

## FIT_INTERFACE_CHANGES_REQUIRED

Use the existing [ttbar.wprobe.observation] owner, not new physics decisions in
the renderer. family=mjj_window|mult3|sv_state, parents=the four pilot parents,
edges=[60,100]|[0.5]|[] respectively. Add the same optional pt_cells key,
using exact PT_LABELS rather than new pT boundaries. Carry the explicit whitelist
to parser/settings and apply_observation so unsupported parents remain intact.
Its labels must exactly match Postprocess; no category-specific rate factors.

For W30/W31 reuse [region_split.wprobe_charm] and its current settings object:
enabled=true, parents=100x77,77x100,100x65,65x100, score=exact1c_vs_ll or
ordered_c_vs_light, mode=binary or ordered, threshold=0.625 or0.7,
invalid=separate; add the same optional pt_cells key. If the canonical
[ttbar.wprobe.cvs_light] section is exposed,
translate it to this same object; currently it explicitly rejects enabled=true.
Do not leave two independently active definitions or redesign settings.
Carry the explicit support whitelist through sample/region replacement.
In arguments_utils.py / _parse_wprobe_charm_split replace the current
score-dependent D1/raw-PCBT65 domain checks with the validated score-parent
scope above. Test acceptance of all four retained parents and rejection of
unsupported/duplicate pairs. Existing split formulas/rendering are reusable;
the old domain restriction is a real interface gap, not missing production.
Add observation=counts for W20/W31 only (default current_sv), resolved before
rendering. Set each selected child to one bin [-1000,26000] MeV over its
encoded-SV histogram. Preserve the baseline's flow convention and prove
contents/SumW2 accounting on all enabled samples; no implicit truncation.
This is explicit observable coarsening, not a signed-bin clipping repair.

Renderer behaviour: exhaustive parent replacement, one occurrence of each
component, current encoded SV in W10/W11/W30, counts in W20/W31, universal SFs and
derived AntiSF expressions unchanged, ordered repeated-W factors retained.
NormFactor ownership: inherit every existing factor of the consumed sample.
Norm_W_lcl_* remains shared over ll/lc/cl at the ordered pT pair; Norm_W_lb_*
and Norm_W_bl_* retain their distinct owners; optional extra-pair factors remain
exactly W00's. Do not collapse these into a single all-flavour parent NF.
Same backgrounds and no independent child NF, new transfer or composition NP.
Physical SF policy, bounds, observations, truth reference and auxiliary
conventions stay W00's. Test exact old/default resolved-model equality.

## NEW_SETTINGS_FILES_REQUIRED

Under Fit/2026-10-01-wprobe-information-campaign/settings/:
W10_mjj.ini, W11_mult3.ini, W20_svState.ini,
W30_exact1cVsLL.ini, W31_orderedCvsLight.ini.
Create only after support and publication requirements pass. Clone W00's
physical model/population; change only the specified observation partition.
For each required Sherpa→PP and PP→PH trial change only declared generators,
retain the same partition, SF/reference policy and all W00 components.

W21_orderedMSV.ini: not retained (small additional charm information/support).
W32_orderedMSV_plus_exact1cVsLL.ini: not retained (joint input unavailable).
W40_bestReco_plus_bestProbe.ini: not retained (joint input unavailable).
No muon tag-side settings are retained.

## NEW_FASTFRAMES_REQUIRED

NONE for the retained trials. No new FastFrames or merge is needed.
Deferred tag-side study needs a pre-tag muon joint bLep/bHad PCBT parent;
deferred mass×score and reco×probe studies need joint coordinates absent from
this production. They are not prerequisites for the selected first trials.

## NEXT MATCHED-FIT CONTRACT

First restore only W00's missing published electron WMax90/CvsB input from
existing parents, with exact contents/SumW2 checks. Do not restart unrelated
Run-2/all-background inventory. Then implement and validate W31 and W20
replacement/support gates as the smallest ordered-information comparison.
The queued W10/W11/W30 trials use the exact frozen definitions above.

For every future fit: same samples, SFs, bLep complement/rates, W parent rate,
backgrounds, pT/PCBT bins, AntiSF, truth policy and nominal MC-stat constraints.
No child NF or migration freedom. Controls, nominal/non-unity recovery,
matched precision/covariance and generator closure are next-task requirements,
not inferred from these source effect sizes. Do not fit unsupported templates.
