# Pass 5 — bounded anomaly investigations

This pass used the verified Pass 3 definitions and Pass 4 tables. No fit,
configuration generation or Postprocess production was run. The new numerical
evidence is in targeted_diagnostics.csv; the rows below point back to the
full tables rather than duplicating them.

## A. Direct-Zll closure versus collision-data behaviour

### Observation

The alternative-MC direct-GN2v01 light-SF bias RMS changes from 0.3556
(base) to 0.1819 (WP65 fixed only), 0.2653 (CvsLight only) and 0.0671
(both changes), over 16 independently floating light points. The
fixed-WP65-only fit has Pass 1's invalidNLL=12 flag. These values are in
audit/pass4/model_change_comparisons.md and the point-level source is
audit/pass4/physical_sf_results.csv.

The two selected points in audit/pass5/targeted_diagnostics.csv show that
the effect is not uniform:

| direct light point | base | fixed-WP65 only | CvsLight only | optimal | truth |
|---|---:|---:|---:|---:|---:|
| 70–65, 20–50 | 1.4791 | 1.0694 | 1.4756 | 1.0612 | 0.9479 |
| 90–85, 20–50 | 0.9100 | 0.9091 | 0.9113 | 0.9109 | 0.9052 |

Thus, in the selected 70–65 low-pT cell, most of the change is associated
with the WP65 policy: the CvsLight-only result is almost the base result,
whereas fixing WP65 moves the point substantially. In the selected 90–85
cell, neither isolated change is large. This is a confirmed point-level
finding, not a general causal statement for every WP and pT cell.

The collision-data light values move less in the same physical coordinates:
70–65, 20–50 changes from 2.7202 +/- 0.1174 to 2.6316 +/- 0.1179, while
90–85, 20–50 changes from 1.4517 +/- 0.0059 to 1.4672 +/- 0.0052. The
corresponding direct data effective NFs change from
(b,c,l)=(0.8571,1.0796,1.2402) to (0.8735,0.9987,1.2478) in the 20–50
bin. In particular, the light NF is nearly unchanged while the charm NF
decreases and the bottom NF increases. These values are in
audit/pass4/effective_nf_results.csv.

### Targeted data-description check

The selected direct optimal 90–85/CvsLight-low, 20–50 region has data yield
144,367 and a NormFactor-scaled nominal-template total of 144,437
(relative difference -0.049%). Its three observable-bin values are data
(122,278, 22,019, 70) and NormFactor-scaled values
(122,749.8, 21,626.4, 61.1). This is a local template/data check; it is
not a full post-fit prediction because MC-statistical nuisance shifts (and
any other workspace nuisance response) were not reconstructed from the
saved workspace. The second and third bins retain visible shape differences.

The direct base 90–85 parent also has a close integrated total (167,836 data
versus 167,580 after NormFactor scaling, -0.152%). The optimal model's changed child
composition is therefore not needed merely to obtain an acceptable total in
this representative population.

### Findings

**CONFIRMED:** The alternative-MC improvement is concentrated in particular
physical WP/pT directions and is not equivalent to a uniform CvsLight
effect. The data comparison is not a truth closure test and has no
score-enabled data counterpart for the ttbar case.

**SUPPORTED INTERPRETATION:** Collision data can absorb a model change
through the flavour NFs and the fixed b/c assumptions, leaving some floating
light SFs closer together than their alternative-MC closure values. The
20–50 direct NF changes and the strong Pass 4 SF–NF correlations are
consistent with this explanation.

**UNRESOLVED:** The existing campaign has no collision-data intermediate
fit that changes only WP65 or only CvsLight. The smallest discriminating
future execution would be two isolated direct-data variants with the same
mapped input and all other optimal settings fixed; this is not run here.

## B. Direct GN2v01 versus GN2Flip data light SFs

### Observation and population check

The same printed WP label does not select the same physical coordinate.
At 90–85, 20–50, the data light SFs are:

| model | base | optimal |
|---|---:|---:|
| direct GN2v01 | 1.4517 +/- 0.0059 | 1.4672 +/- 0.0052 |
| GN2Flip | 1.3647 +/- 0.0049 | 1.3728 +/- 0.0047 |

At 70–65, 20–50, the corresponding values are direct
2.7202 +/- 0.1174 and 2.6316 +/- 0.1179, versus Flip
1.4829 +/- 0.0739 and 1.5130 +/- 0.0725. The complete point comparison is
in audit/pass4/physical_sf_results.csv.

The representative nominal light efficiencies are also tagger-specific.
At 90–85, 20–50 they are 0.026106 (direct) and 0.025672 (Flip), with
alternative efficiencies 0.023630 and 0.024007. At 70–65, 20–50 they are
0.000365 (direct) and 0.000299 (Flip). The independent truth-SF values are
0.9052 versus 0.9351 at 90–85 and 0.9479 versus 1.0334 at 70–65. These
values come from the GN2v01 and GN2Flip rows in
audit/pass3/zll_truth_references.csv.

The selected nominal flavour fractions in the representative physical
90–85 parent are:

| model | b | c | light |
|---|---:|---:|---:|
| direct base | 0.127 | 0.394 | 0.479 |
| Flip base | 0.387 | 0.169 | 0.444 |

In the optimal CvsLight-low child they are direct (0.125, 0.296, 0.579)
and Flip (0.319, 0.123, 0.558). The absolute yields and the
NormFactor-scaled template values are in audit/pass5/targeted_diagnostics.csv.

### Findings

**CONFIRMED:** Direct and Flip have different physical populations and
different fitted NF solutions. In the optimal 20–50 bin the effective
data NFs are direct (b,c,l)=(0.8735,0.9987,1.2478) and Flip
(0.8428,1.0525,1.2450). Both representative integrated regions are
described closely at the NormFactor-scaled template level: direct
data/scaled is 144,367/144,437 and Flip is 143,422/143,684. These are not
full post-fit predictions because the saved workspace nuisance values were
not reconstructed in this bounded extraction.

**SUPPORTED INTERPRETATION:** The large low-WP direct-versus-Flip light-SF
difference is compatible with different heavy-flavour contamination and
different b/c parameter assumptions, rather than requiring a plotting error.
The common mapped-nominal contract does not make the physical tagger
populations equivalent.

**UNRESOLVED:** Existing fit-ready products do not provide a common
data-applicable physical efficiency coordinate in which direct and Flip can
be compared as the same calibration parameter. The nominal-GN2 CDI curve
remains only a plotting reference for Flip; it is not Flip truth or a
constraint. A future matched-population study would require an explicitly
defined common selected-jet population, not relabelling the WP rows.

## C. Original ttbar optimal data failure

Pass 2's failure evidence was re-used rather than re-run. The original
score-enabled p20_ttbar_optimal_data has no final RooFitResult, text result
or correlation matrix. p20_ttbar_optimal_data_nod is valid with status=0,
covQual=3, EDM=3.1610e-08 and invalidNLL=0. The generated configs differ
only in the intended wprobe_charm replacement: 90 score-child regions are
replaced by 30 unsplit ordered parents, with the same 187 NormFactor
coordinates.

The score-child inputs close in Sumw and Sumw2 for all checked parent/pT
cells, and all invalid children are empty. The score-enabled alternative-MC
fit is valid. In the controlled alternative-MC pair,
factorised_w -> factorised_wscore, the SFc bias RMS is 0.1693 versus
0.1696, while the one-charm ratio values change and their fitted errors
decrease. Existing data score-child ratios are nonuniform, so real-data
modelling stress is plausible, but these facts do not identify the terminal
failure stage.

**CONFIRMED:** Disabling wprobe_charm changes the observation decomposition
and permits a valid data result. It does not remove a declared physical
SF/NF coordinate.

**SUPPORTED HYPOTHESIS:** The score-enabled real-data child response or
its numerical conditioning may be involved. A universal score-construction
failure is not supported by the valid alternative-MC fit and partition
closure.

**UNRESOLVED:** It is not known whether the original job failed in
minimisation, HESSE/covariance, error decomposition or a later plotting
stage because the complete launcher/TREx terminal log is absent. The
minimum discriminating action is one isolated unchanged score-enabled data
execution with complete stdout/stderr and minimiser/HESSE diagnostics. It
must reuse the existing optimal settings and inputs and must not be
replaced by a threshold, prior or physics-policy change.
