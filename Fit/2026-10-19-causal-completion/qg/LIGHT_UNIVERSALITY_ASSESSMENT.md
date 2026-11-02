# Cross-topology light-SF assessment

## Observation

The full-stat source tables show a substantial q/g mixture difference at
60–140 GeV: the parent gluon fraction is 24.54% in Zll Sherpa and 7.44% in
ttbar-W Pythia. Powheg is more quark-rich than Sherpa by 7.55 percentage
points, while MadGraph and Sherpa differ by only 0.51 points.

The q/g-only exclusive-PCBT counterfactual is much smaller than the observed
inclusive transfer. The generator-response envelope gives a Zll/ttbar
effective-SFl shift of 1.53% (2.29 standalone fit errors) for MadGraph/Sherpa
at 40–60 GeV WP90, and 0.83% (1.54 errors) at 60–140 GeV WP90. The
Powheg/Sherpa shift at 60–140 GeV WP90 is 0.26% (0.51 errors); all WP85
shifts are below 0.60 fit errors. These are source-level stress estimates,
not exact TREx projections. Their MC errors omit uncertainty on the
efficiency-weighted gluon fractions.

The exclusive response direction is explicitly normalized: at 60–140 GeV in
Sherpa, `p_g-p_q` across `100–90` through `65–0` is
`[-0.005686, +0.004143, +0.001432, +0.000175, -0.000003, -0.000061]`,
which sums to zero within `3.5e-16`. Composition-only transfer is therefore
one amplitude per pT bin, `delta_f_g`, multiplying this measured direction.
That construction is valid as a source counterfactual, but it does not
describe generator-response differences with one global scalar `r_g/q` across
all PCBT intervals. For example, at 60–140 GeV the MadGraph/Sherpa `r_g/q`
values are 1.0444 in `90–85` and 0.9932 in `85–77`; the corresponding
Powheg/Sherpa values are 1.0139 and 1.0096. The low-support `65–0` estimate
also reaches 1.149 for Powheg/Sherpa. This interval dependence prevents
promoting a global scalar response without a demonstrated fit-level
approximation.

At 60–140 GeV, the q/g rate counterfactual does not reproduce the large
Powheg light-SF closure failure. The retained Zll products also lack the
joint origin × PCBT × CvsLight-child × SV-state response needed to test the
proposed auxiliary-shape pathway.

## Interpretation

The available q/g response suggests a possible topology transfer in a small
number of WP90 cells, but does not identify one low-rank response direction
or show that data can constrain it. The q/g-to-CvsLight×SV mechanism remains
inconclusive. A shared light SF is therefore not established by these
tables, and a constrained q/g nuisance is not justified.

## Model decision

Keep the current standalone ttbar and Zll likelihoods. Do not run a combined
shared-SFl fit with the current evidence. If a combined fit must be made
before the joint source response and data handle are available, use separate
topology-effective SFl parameters as the conservative L2 fallback. That is a
protection against transferring topology-specific bias; it is not evidence
that the underlying flavour-tag response is physically topology-dependent.

The minimum missing evidence for revisiting shared SFl is a retained
selected-probe Zll input (or equivalent source ROOT product) for Sherpa,
MadGraph, and Powheg with q/g origin, exclusive PCBT, CvsLight child, and SV
state jointly available. The source-derived C×V movement must then be
projected through the Zll likelihood before selecting L0, L1, or L2.

## Evidence

- q/g source tables and limitations: `DECISION_REPORT.md`
- Exclusive-PCBT response and topology stress: `results/QG_EXCLUSIVE_PCBT_RESPONSE.csv`, `results/QG_EFFECTIVE_TOPOLOGY_SFL_TRANSFER_ENVELOPE.csv`
- Corrected V candidate and exact fits: `../z_v/ZLL_V_DECISION.md`
- Topology stress plot: `plots/QG_TOPOLOGY_TRANSFER.png`
