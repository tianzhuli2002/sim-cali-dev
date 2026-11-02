# bLep BNF physical-origin audit

## Decision

The live evidence still does not identify the physical cause of BNF2/BNF3 at
fixed truth b (p_T,eta). Retain the accepted references: corrected Sherpa
C2 uses BNF3, while full-process Herwig uses BNF2. The current stage evidence
supports two different *reconstructed-pT* patterns: Herwig's first measured
transfer is the unique-match reco-jet population, while Sherpa has a substantial
post-pretag correct-assignment transfer. Neither is yet a truth-kinematic R/A
causal result, nor does either have a new profiled likelihood direction.

The required event content is present in representative raw single-lepton
source files. The immediate blocker is that no current full event-linked stage
output contains that content. The configured
`/data/leet/FFTutorial/ttbar_blep_stage_ntuples_2026_10_17/` directory does not
exist. No full FastFrames production was launched in this audit.

## Existing measured stage chain

The three files in `/data/leet/FFTutorial/ttbar_blep_stage_2026_10_17/` open
successfully. Each contains the parent 2D sparse histogram and the pretag and
selected 5D origin parents (9/9 exact required objects). The parent and stage
bins use the **reconstructed pT of the uniquely matched leptonic-b jet**.
These roots do not contain the configured 3D truth-pT × truth-eta × matched-pT
histogram, and they do not contain event ntuples.

The conditional transfer ratios below are copied by the included audit script
from the existing `TTBAR_BLEP_PHYSICAL_CANDIDATE_SCREEN_AVAILABLE.csv` table.
They are alternative/Pythia ratios inside reconstructed-pT bins, not fixed
truth-pT efficiencies.

| Reconstructed pT [GeV] | Generator | Unique-match population / parent | Pretag selection / unique match | Correct assignment / pretag | Final b-tag selection / pretag |
|---|---|---:|---:|---:|---:|
| 20–40 | Herwig/Pythia | 0.9200 | 0.9751 | 0.9881 | 0.9562 |
| 40–60 | Herwig/Pythia | 0.9215 | 0.9766 | 0.9884 | 0.9614 |
| 60–140 | Herwig/Pythia | 0.9141 | 0.9732 | 0.9905 | 0.9612 |
| 140–400 | Herwig/Pythia | 0.9100 | 0.9657 | 0.9966 | 0.9613 |
| 20–40 | Sherpa/Pythia | 0.8959 | 1.0527 | 1.0114 | 1.0012 |
| 40–60 | Sherpa/Pythia | 1.0127 | 1.0430 | 0.9442 | 0.9913 |
| 60–140 | Sherpa/Pythia | 1.0422 | 1.0301 | 0.9323 | 0.9957 |
| 140–400 | Sherpa/Pythia | 0.9828 | 1.0085 | 0.9394 | 0.9898 |

In the 60–140 bin, the Herwig transfer is already `0.9141` at the first
measured unique-match-population step; later conditional transfers are smaller.
Sherpa's unique-match population is `1.0422`, followed by `1.0301` pretag
selection and `0.9323` correct assignment. The final tag transfer is close to
unity for Sherpa (`0.9957`). This is the strongest current R/A clue, but it
conditions on the reconstructed matched-jet pT and is not a measurement of
`P(reco | truth)` or `P(correct assignment | pretag, truth pT, truth eta)`.

The table also retains all bins and source efficiencies in
`TTBAR_BLEP_RECO_PT_STAGE_RATIOS.csv`.

## Current truth-enabled inputs and bounded mapping pilot

Three representative 2024 raw source files are accessible from the configured
single-lepton filelist: DSIDs 601229 (Pythia), 601414 (Herwig), and 700809
(Sherpa SL). The audit script opened the `reco` tree and read only the first
100 entries per file. These checks are schema and event-link checks only; the
100 entries are not selected-stage physics rates and were not used for a
generator comparison.

All three raw files contain the needed truth leptonic-b after-FSR pT/eta,
W-daughter PDGs and kinematics, event weight inputs, reconstructed jet
four-vectors, HyPER role indices, GN2 tag decisions, SV mass, and the inputs
needed to derive `m_lb` and W `m_jj`. The six truth-to-reco role slots and
indices are valid against the reco-jet vector in all 300 pilot events. The W
daughter PDGs identify one leptonic top side in all 300 events; its b pT/eta
are finite in all 300. The selected bLep index is the first
`hyper_TtbarLJets_TopLep_Indices_NOSYS` entry by the current helper definition,
and both selected W-leg indices are valid in all 300 pilot events.

Pythia and Herwig use the six-slot vector branches
`event_jet_truth_idx`/`event_jet_truth_candidates`. Sherpa uses the supported
scalar role-index and match-count branches `jet_dRmatched_to_Ttbar_MC_*` and
`n_jet_matched_to_Ttbar_MC_*`; the live frame code explicitly handles both
schemas. This distinction matters for future event mapping and should be kept
in the production validator.

The `jet_bLep` identity can be compared with the unique leptonic-b match on
these source events: among the first 100 rows there are 85/78/76 unique b
matches for Pythia/Herwig/Sherpa respectively, and the selected HyPER bLep
index equals that unique match in 56/59/41 rows. These are unweighted
first-entry schema-pilot counts, before the analysis selection; they are not
assignment efficiencies and do not establish an R/A generator difference.

The separate reduced ntuples in
`/data/leet/FFTutorial/truth_sf_2d_signal_only/ttbar/ntuples/` have 49.6M
Pythia and 56.5M Sherpa rows, with selected bLep/W indices and top-role masks,
but omit direct truth b pT/eta and W-daughter PDGs; no Herwig file exists at
the corresponding path. They cannot replace the missing complete event-linked
stage chain. Their filenames also use the historical `nonallhad` naming; the
Sherpa files are SL while nominal Pythia `nonallhad` includes SL+DL, so they
are not a sample-matched substitute for this single-lepton comparison.

## Bounded FastFrames output pilot

A Pythia-only FastFrames pilot was run with the maintained stage config copied
to `pilot/TtbarBlepStageStudy_pilot.yml`, one exact truth-enabled input ROOT
file, and `--max_event 2000`. Histogram output was written only to
`pilot/histograms/`; the event ntuple was written only to `pilot/ntuples/`.
The 3D `truth b pT × truth b eta × uniquely matched reco-jet pT` sparse
histogram was produced with the right ROOT class and 2,000 fills. The 2,000
entries are from a single early-file Pythia pilot and have no electron pretag
or selected events, so they validate config execution and coordinate mapping,
not the stage efficiencies.

The configured ntuple step succeeds for the first 50 entries and writes 50
event-linked rows. All 50 have finite truth b pT/eta, valid bLep and truth
match indices (or the explicit unmatched value), event identity, and event
weight. At the first offending vector-match event later in the file (entry 64,
eventNumber 445924679), the leptonic-b role reports one candidate but index
`-1`. Extending the ntuple pilot to 2,000 entries fails with
`Unique direct leptonic-b match has no reco-jet index`. This is a live input
contract violation for the current C++ derivation and blocks a larger ntuple
stage chain until the producer interpretation is resolved. The older filelist
DAOD also fails earlier because it has no complete top-pair truth-kinematic
schema; use the exact audited truth-enabled input when reproducing this pilot.

The 50-row ntuple remains incomplete for event-linked causal staging. The
configured list omits the six role indices, W1/W2 HyPER indices, per-jet truth
flavour, GN2 decision/category, SV mass, `m_lb`, `m_jj`, and the classification
score. Thus the histogram output proves the requested truth-pT/eta sparse is
currently executable on this Pythia file, while the ntuple does not preserve
the inputs needed to join assignment, tag and reconstructed-control states on
the same event. The bounded output audit is in
`pilot/TTBAR_BLEP_FASTFRAMES_PILOT_AUDIT.csv`.

## BNF fit context and R/A data controls

Existing standalone fits remain healthy. Corrected-Sherpa BNF3 has
fit-error-only SFb RMS 1.122; its BNF2 bridge has RMS 1.804. Full-process
Herwig BNF2 has SFb RMS 1.026; the BNF3 bridge has RMS 0.934, a small change
that does not establish a physical interpretation. Existing covariance audits
show max bLep-NF/SFb absolute correlation 0.891 for Sherpa BNF3 and 0.703 for
Herwig BNF2. These fits show the empirical rate model is entangled with SFb;
they do not identify which truth stage BNF absorbs. The rate+tilt and
rate+tilt+curvature candidates did not resolve closure/stability problems, so
there is no evidence to raise polynomial order.

An older selected-sample study reported that pT × |eta| × jet-multiplicity
standardisation removed a bLep/bHad role-specific transfer. It is not a
fixed-truth-pT/eta stage closure and does not provide a corrected-C2 likelihood
projection. It reinforces the need to measure the parent, acceptance,
reconstruction, assignment, and final selection stages with a shared truth
coordinate before naming R or A.

The reconstructed A handle already exists: `m_lb` is split at 0, 60, 100,
150, and 500 GeV (overflow retained in the last bin) in the maintained bLep
untagged model. The same variable is defined in
`FastFramesConfig/TtbarSingleLeptonCalibration.yml`. Its endpoint near
153 GeV makes it a plausible correct/wrong-assignment control. The fit has not
yet tested whether these bins constrain the truth-defined assignment mixture
independently of SFb.

For an R-like response, the current event source has jet multiplicity,
selected W mass `W_HyPER_mjj`, hadronic-top mass and HyPER classification / role
scores. These are available reconstructed control handles. No data-control fit
of them against a truth-defined reconstruction/matching mode has been done.
No R, A, or R+A candidate has been profiled or exact-fit tested in this
campaign.

## Remaining executable step and exact gate

The raw branch mapping and 3D truth-pT/eta parent are executable, but the
event-linked ntuple exposes a count/index inconsistency and lacks enough
branches to construct the origin chain. Before extending to Herwig and
Sherpa, resolve this exact producer contract violation and add the following
branches to the pilot ntuple list:

- event weight and truth b pT/eta/fiducial state;
- b truth match index/count and selected HyPER bLep identity;
- pretag and correct/wrong assignment state;
- selected W indices and W daughter match state;
- six truth-role indices/counts, and selected W indices/truth-match state;
- final tag/PCBT, SV status/mass, and reconstructed `m_lb`/`m_jj` handles.

The existing `TtbarBlepStageStudy.yml` config requests truth-pT and truth-eta
variables, and the bounded output pilot confirms the 3D truth b pT × eta ×
matched reco-pT parent is now producible from the audited Pythia source. The
existing reco-pT stage ROOT files still do not contain that truth sparse, and
the configured ntuple output path remains absent. After the index/count
contract and ntuple branch list are repaired and validated, the full
comparison can use truth b `[20,40,60,140,400)` GeV with coarse absolute-eta
bins, keeping Sherpa SL, Pythia SL and Herwig SL distinct.

## Reproduction and validation

From `Fit/` after sourcing the repository setup:

```bash
source setup.sh
python3 -m py_compile 2026-10-18-causal-physics-next/continuation/ttbar_b/audit_ttbar_blep_live.py
python3 2026-10-18-causal-physics-next/continuation/ttbar_b/audit_ttbar_blep_live.py
source /home/leet/FF/build/setup.sh
python3 2026-10-18-causal-physics-next/continuation/ttbar_b/pilot/validate_fastframes_pilot.py
```

The run reads at most 300 raw events total and checks the 9 required stage
ROOT objects. The separate pilot used the command below after sourcing Fit
setup and `/home/leet/FF/build/setup.sh`:

```bash
cd /home/leet/FF/fastframes/python
python3 FastFrames.py \
  --config /home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next/continuation/ttbar_b/pilot/TtbarBlepStageStudy_pilot.yml \
  --samples ttbar_blep_stage_PythiaSL --step h --max_event 2000 --ncpus 1 --no_progress_bar
python3 FastFrames.py \
  --config /home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next/continuation/ttbar_b/pilot/TtbarBlepStageStudy_pilot.yml \
  --samples ttbar_blep_stage_PythiaSL --step n --max_event 50 --ncpus 1 --no_progress_bar
python3 FastFrames.py \
  --config /home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next/continuation/ttbar_b/pilot/TtbarBlepStageStudy_pilot.yml \
  --samples ttbar_blep_stage_PythiaSL --step n --max_event 2000 --ncpus 1 --no_progress_bar
```

The separate 2,000-entry ntuple attempt failed on the malformed vector-match
event described above. The audit script writes:

- `TTBAR_BLEP_RAW_INPUT_PILOT.csv`
- `TTBAR_BLEP_REDUCED_NTUPLE_AUDIT.csv`
- `TTBAR_BLEP_STAGE_ROOT_INVENTORY.csv`
- `TTBAR_BLEP_RECO_PT_STAGE_RATIOS.csv`
- `TTBAR_BLEP_CONFIGURED_NTUPLE_AUDIT.csv`

Observed validation: 300/300 raw pilot event mappings and truth coordinates
valid; 9/9 exact existing stage ROOT objects exist; the dedicated production
stage ntuple directory is absent; reduced Pythia/Sherpa ntuples lack truth b
coordinates/W-daughter PDGs and the reduced Herwig file is absent. Pilot
validation confirms the 3D sparse is 3D and non-empty (2,000 entries), the
50-row ntuple has 50/50 finite truth pT/eta values and valid indices, but its
stage/control branches are missing and the first 2,000-entry ntuple attempt
fails on the count=1/index=-1 truth-match state.
