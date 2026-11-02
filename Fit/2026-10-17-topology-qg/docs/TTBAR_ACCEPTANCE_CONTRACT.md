# ttbar integration contract

The common parent schema is the six-dimensional Zll parent in
`configs/ZllQGTruthSummary.yml`. A ttbar source adapter may use different
source column names, but it must write the same meanings and axes before its
rows enter the canonical aggregation:

```text
probe pT [GeV]
probe |eta|
raw GN2v01 PCBT rank, preserving invalid values
raw jet_TruthFlavour
raw jet_PartonTruthLabelID
GN2v01 probability status
```

The maintained ttbar frame marks both selected W jets through
`W1_indexHyPER_NOSYS`, `W2_indexHyPER_NOSYS`, and
`jet_is_selected_W_probe_NOSYS`. Preserve every selected W probe. Since one
accepted event can contribute two probes, object-level THnSparse SumW2 alone
does not provide the event-cluster covariance. The ttbar adapter must retain
event grouping and compute denominator/numerator second moments per event, or
bootstrap event groups, before reporting ratio uncertainties or aggregate
compatibility.

The maintained `jet_pt_NOSYS` vector is in MeV. The source adapter divides the
selected W-jet pT by 1000 before filling the common pT axes, which are in GeV.
`jet_eta` is dimensionless and is converted to `|eta|` without rescaling. The
adapter checks the selected-probe mask against the two W indices, checks each
scalar W rank against the rank vector at that same index, and requires all
jet-aligned vectors to have equal lengths. It fails on pT outside the common
axis and on `|eta| > 2.5` instead of silently dropping a probe. The exact eta
endpoint `|eta| = 2.5` is included in the final eta bin; because ROOT treats
the axis maximum as overflow, only the ROOT fill coordinate is moved one
floating-point step below 2.5. The stored axis edges and reported eta value
remain unchanged, and the adapter counts these probes in
`eta_upper_edge_probes`.

The required ttbar probe is the reconstructed W-probe/light-jet definition
used by the single-lepton calibration. Input acceptance requires all of the
following from the exact newly produced `CNF_1LS_X` source chain:

| Purpose | Required input |
|---|---|
| Probe kinematics | `W1_indexHyPER_NOSYS`, `W2_indexHyPER_NOSYS`, selected-probe mask, `jet_pt_NOSYS`, `jet_eta` |
| Tagger | GN2v01 probability inputs or the exact maintained PCBT rank, plus probability validity |
| Truth categories | `jet_TruthFlavour` and direct integer `jet_PartonTruthLabelID` vectors aligned to the same jet collection |
| Secondary selected-jet population | `jet_is_good_fiducial_NOSYS`, the maintained baseline-JVT mask with pT >= 20 GeV and |eta| < 2.5 |
| Normalization | nominal MC, pileup, JVT, lepton, trigger weights, event identifiers for clustering, and exact DSID×campaign sumweights/xsections |
| Event environment | `nJets` under the maintained ttbar jet definition |
| Secondary truth checks | W-daughter association and truth-role/matching fields, if the upstream ntuple contains them |

The minimal ntuple config also retains run/event/channel identifiers, the
selected-W mask, `nJets_good_NOSYS`, per-jet top-role and top-association
diagnostics, event-level W-daughter match count and top-side match state, all
nominal weight components, and `weight_total_NOSYS`. The normalization uses

```text
weight_mc_NOSYS * ttbar_triggerEffSF_NOSYS * weight_jvt_effSF_NOSYS
* weight_pileup_NOSYS * weight_leptonSF_tight_NOSYS
```

The maintained source files do not contain `weight_beamspot`; the q/g config
does not add it. `weight_total_squared_NOSYS` is checked against the square of
the event weight during adaptation.

The secondary adapter `tools/aggregate_ttbar_qg_secondary.py` uses the same
calibration-selected events. It compares valid-rank truth-light fiducial jets
by their producer-backed top association: a W role bit (1, 2, 4, or 5), a
non-top status (0), a top-associated non-W role, or unresolved status (-1).
Unresolved jets remain a separate category and are never counted as non-top.
`TTBAR_ASSOCIATION_CLOSURE.csv` checks both the association partition and the
raw `PartonTruthLabelID` partition in entries, SumW, and SumW2.

The same adapter classifies each selected W pair as 2W, 1W, or 0W only when
the W-role mask closes against `wprobe_W_daughter_match_count_NOSYS` and
`wprobe_top_side_match_state_NOSYS`. Nonunique, both-top-side-ambiguous, and
unavailable matches are retained separately. `TTBAR_W_MATCHING_EVENTS.csv`
reports P(M), and `TTBAR_W_MATCHING_ORIGIN.csv` reports P(raw origin | M) for
all W probes. The matching efficiency and transfer tables use truth-light,
valid-rank W probes, matching the primary efficiency denominator. Both tables
use event-cluster moments for the two probes from one event.

For each pT×eta×origin×rank cell, the adapter first sums both selected probe
weights within an event. With event-cluster denominator and numerator sums
`D_e` and `N_e`, it stores

```text
SumW2_cluster(D) = sum_e D_e^2
SumW2_cluster(N) = sum_e N_e^2
Cov_cluster(N,D) = sum_e N_e D_e
```

The shared efficiency uncertainty uses

```text
Var(N/D) = [Var(N) + (N/D)^2 Var(D) - 2 (N/D) Cov(N,D)] / D^2
```

and uses the cluster second moments for effective support. Object-level `SumW2`
remains in the sparse parent for the requested per-probe yields and closure.
Zll retains the exact one-probe-per-event subset covariance as before.

Before production, each PP8, Sherpa, and Herwig chain must pass a one-file
schema and value scan, selected-probe index alignment, finite nominal weights,
truth-partition closure, six-rank closure, and one supported generator-transfer
point. Any different source ABI is handled only in a small source adapter; the
origin categories, weighting, support rules, aggregation, and plots remain
common.

The expected hard-process source families are PP8 DSID 601229, Herwig7 DSID
601414, and Sherpa DSIDs 700809/700810. Their availability and exact produced
DIDs must be checked at integration time; this contract does not assert that
those outputs exist. Older files without the direct branch, alternate
selection regions, and guessed paths do not satisfy the contract.

The exact expected source containers are those ending in
`CNF_1LS_MCMC_7d7cf1c_output`, for all four DSIDs and mc23a/d/e. The focused
`tools/audit_ttbar_qg_sources.py` records their Rucio `is_open` and child-count
state. Full FastFrames config generation requires a status file with all twelve
containers closed, plus a filelist whose DSID×campaign counts exactly match
the full `ttbar_files.csv` catalog. The latest audit at 2026-10-17 12:33 UTC is
`/data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_source_status.csv`;
all twelve containers were still open at that time. Refresh the catalog from
the closed containers before preparing full configs.

The exact cross-sections come from the 2026-10-16 official CVMFS PMG database:
`inputs/PMGxsecDB_mc23_ttbar_qg.txt` contains only the four required DSID rows
with their e8514/e8562 tags. No x-section or sumweight fallback is allowed.

The primary denominator is the selected W-probe truth-light population with a
valid rank. The raw parent retains all selected W probes so the invalid-rank,
unavailable-label, and origin fractions can be checked independently. The
producer evidence and raw-ID contract are recorded in
`TRUTH_LABEL_SEMANTICS.md`.
