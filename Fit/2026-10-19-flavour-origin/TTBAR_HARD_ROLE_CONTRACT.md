# ttbar hard-process role contract

Frozen 2026-10-19. This contract defines `hard_origin`, the top-decay role of
a selected ttbar calibration probe. It is a separate axis from the jet-level
association `origin` of [`TRUTH_ORIGIN_CONTRACT.md`](TRUTH_ORIGIN_CONTRACT.md):

```text
hard_origin  where the jet started: which top-decay parton it is matched to
origin       which parton PartonTruthLabelID associates with the final jet
```

Every table and plot carries both labels; neither replaces the other.

## Saved-branch audit and why roles are rebuilt

Both compact probe ntuples (`tt_mu_wprobe`, topology_qg_18_10 production;
`tt_e_blep`, this campaign) contain `jet_top_role_mask_NOSYS` and
`jet_top_assoc_status_NOSYS`, but no role PDG IDs and no `dRmatched` indices.

The saved mask is only populated for Run-3 Sherpa (DSIDs 700809/700810).
For PP8, Herwig7 and Run-2 Sherpa every jet has `mask = 0, status = 0`, and
`wprobe_top_side_match_state_NOSYS = -1`. The cause is the production build:
all W-probe and electron batch libraries
(`BatchSubmission_*/CustomClassForBatch/install/lib/libCalibrator.so`) were
built on 2026-10-17 02:38, before the frame gained scalar six-role support
(`top_pair_parton_truth_indices_NOSYS`). Run-3 Sherpa reached the role code
through its Sherpa-specific path; the other samples took the frame's "no truth
input" branch. That branch writes indices `-1` and counts `0`, which
`jetTopAssociationStatus` turns into status `0`, the same value as a genuine
non-match. The saved PP8/Herwig/Run-2 Sherpa role columns are therefore
not usable and are not used. (The current frame source still maps "no truth
input" to status 0; only the role-supporting build changed.)

Run-2 Sherpa DSIDs 700661/700662 are absent from the frame's
`isTtbarSL`/`isSherpaTtbar` lists, so even the current frame would not
assign them roles. They are top-pair samples with the same upstream branches
and are treated identically here.

The upstream MCMC files (the identical 7,990-PFN set used by both
productions) contain, for every sample:

```text
jet_dRmatched_to_Ttbar_MC_<role>        closest selected jet within dR, or -1
n_jet_matched_to_Ttbar_MC_<role>        number of candidate jets
Ttbar_MC_Wdecay{1,2}_afterFSR_from_{t,tbar}_pdgId
```

for the six roles

```text
bit 0  b_afterFSR_from_t
bit 1  Wdecay1_afterFSR_from_t
bit 2  Wdecay2_afterFSR_from_t
bit 3  bbar_afterFSR_from_tbar
bit 4  Wdecay1_afterFSR_from_tbar
bit 5  Wdecay2_afterFSR_from_tbar
```

`tools/extract_ttbar_role_sidecar.py` copies these scalars for exactly the
events present in the compact shards. It joins on `(DSID, runNumber,
eventNumber)` and fails on any missing or duplicated event or on a different
jet multiplicity. The result is an entry-aligned sidecar per compact shard
under
`/data/leet/FF/campaign_outputs/flavour_origin_19_10/hard_role/aligned/`.

## Role semantics (frame-identical)

Per event and role, with `index` and `count` the two scalars:

```text
count < 0, or count == 0 with index != -1, or count > 0 with index outside the jet vector  -> hard failure
unique role jet = index if count == 1 else none            (topPairPartonTruthIndices)
jet mask bit r  = jet is the unique jet of role r          (jetTopRoleMask)
jet status      = 1 if the jet holds a role                (jetTopAssociationStatus)
                = -1 if not, and some role has candidates but no unique jet
                = 0 otherwise
```

For Run-3 Sherpa the rebuilt mask and status must equal the saved frame
columns for every jet of every shard; any difference is a hard failure. For
the other samples the saved columns must be all zero (the stale-build state).

## Hard-origin categories

Each selected probe gets exactly one primary category:

| `hard_origin` | definition |
|---|---|
| `top_b_matched` | unique jet of bit 0 or bit 3, and of no W-daughter role |
| `W_quark_matched` | unique jet of one or more W-daughter roles (bits 1,2,4,5), all with truth PDG ID a quark (1–5), and of no b role |
| `W_lepton_matched` | unique jet of W-daughter roles whose truth PDG ID is a lepton (11–16), mainly hadronic tau |
| `no_top_role_match` | status 0 |
| `ambiguous_or_incomplete` | status -1, or overlapping b and W roles, or mixed/invalid W-daughter PDG IDs |

`no_W_role_match` in the request is `top_b_matched ∪ W_lepton_matched ∪
no_top_role_match`; the parts are kept separate. Unmatched and ambiguous
probes are retained, never dropped.

The W-daughter bits apply to both W bosons, so a bit alone does not prove a
hard quark: a jet can hold the role of a leptonic-W tau. The truth PDG ID of
the role, never the jet's `TruthFlavour`, defines the hard identity.

Sub-categories:

| parent | sub-category | definition |
|---|---|---|
| `W_quark_matched` | `W_light_quark` | all matched W-daughter \|PDG\| in {1,2,3} |
| | `W_charm` | all matched W-daughter \|PDG\| = 4 |
| | `W_bottom` | all matched W-daughter \|PDG\| = 5 |
| | `W_quark_mixed` | jet matched to two W daughters of different flavour |
| `top_b_matched` | `top_b_leptonic_side` | the matched b role is on the top whose W decays to (charged lepton, neutrino) |
| | `top_b_hadronic_side` | the matched b role is on the top whose W decays to two quarks |
| | `top_b_side_undetermined` | dileptonic, all-hadronic or PDG-incomplete truth event, or both b roles on one jet |

The top side uses the frame's `leptonicTopSideFromWDecayPdgIds` rule (tau
counts as leptonic).

The matching is a `ΔR` role match of the reco jet to the after-FSR parton.
It establishes which top-decay parton the jet is associated with. It does not
prove the hadron-level origin of the jet's flavour label, and it carries the
usual merged-jet and wrong-jet limitations of a `ΔR` matcher.

## Statistics

The hard-origin tables use the canonical builder's `YieldStore` with the
population label extended to `<population>|<hard_origin>`. They retain
entries, SumW, SumW2, event-cluster moments and same-event cross moments,
with the same `VALID / LOW_SUPPORT / WEIGHT_STABILITY_UNVERIFIED /
ZERO_DENOMINATOR / SIGNED_WEIGHT_UNSTABLE` logic. The `all` hard-origin rows
must reproduce `FULL_FLAVOUR_ORIGIN_SF_TABLE.csv` exactly
(`TTBAR_HARD_ROLE_CANONICAL_CLOSURE.csv`). Primary categories must sum to
`all`, and sub-categories to their parent
(`TTBAR_HARD_ROLE_PARTITION_CLOSURE.csv`).

`SF(association)/SF(inclusive)` at fixed hard origin uses the same-generator
covariance between the subset and the inclusive efficiency from the
event-cluster cross moments; the two generators are independent samples.
