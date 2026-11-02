# Historical one-charm algebra (live-code audit, 22 October)

**Observation.** `exact1c` names a reconstructed two-jet score, not an exact
ll↔1c migration. For per-leg CvsLight scores c1,c2, the maintained definitions
in `Root/Variables.cc:803` are

- `exact1c = (1-c1)c2 + c1(1-c2)`;
- `exact1c_vs_ll = exact1c / [(1-c1)(1-c2) + exact1c]`.

Invalid per-leg scores produce a separate invalid observation child. Binary
thresholds split the observed score and keep each child's own SV template.
They do not introduce flavour NFs, move ll oppositely, or predict a generator
variation. Different parent lists and thresholds change the information in the
observation, not the composition transformation.

The CSV records each retained configuration and exact result separately.
Algebraic families are:

| Family | Transformation | Conserved quantity / scope |
|---|---|---|
| Shared lcl parent | `(ll,lc,cl) -> B_cell*(ll,lc,cl)` | Internal composition fixed |
| Factorised one charm / free1c | `ll -> B_cell ll`, `lc -> B_cell R(pT_c2) lc`, `cl -> B_cell R(pT_c1) cl` | No lcl conservation at fixed B; lc/cl tied by charm-leg pT |
| Inclusive R1c / C1 | denominator `d=1-f+r f`; ll weight `1/d`, lc/cl weight `r/d` | Exact ll+lc+cl total per native pair-pT cell; r=exp(theta) global |
| D1c low/high migration | `w_low=1/(1-f+mu f)`, `w_high=mu/(1-f+mu f)` | Valid low+high per flavour/pT/PCBT parent; invalid fixed; global or per-PCBT-parent mu |
| exact1c / exact1c_vs_ll / max-D1c observation | Replace selected observation parent by exhaustive score children | No nuisance movement; joint score×SV information changes |
| Truth/fixed/constraint variants | Same transformations with parameter fixed to truth or Gaussian constrained | Different inference assumptions, not new mechanisms |

D1c migration reweights observed low/high children at fixed flavour yield. It is
an auxiliary-response freedom, **not** R1c. The existing implementation excludes
unsupported low/high cells explicitly using Sumw2/Neff and writes an audit.
Its priors (10/20/30%, free, and per-parent with bLep control variants) are
recorded in the CSV. It keeps the within-child SV shape fixed.

With ONE global R and freely floating per-cell B, ordinary multiplicative 1c
and total-preserving R1c span the same yield family by redefining B. Constraints,
bounds, pT-local R and the lc/cl attachments break that equivalence. Do not
count the inverse denominator alone as new information. The old three charm-pT
R factors, newer four-bin free1c, score partitions, and conditional D1c odds
are therefore distinguished.

**Observation.** The exact1c score studies recovered here were principally
Pythia-model→Herwig-data fits using September inputs. Their good scores cannot
be compared directly with October BNF3, which has a different baseline and
closure orientation. Their composition–SFc correlations reach about 0.85.
A retained September Sherpa source study exists, but predates the corrected
Sherpa-SL/fixed-Pythia-DL routing. It is explicitly excluded from corrected
Sherpa closure claims. No corrected-Sherpa exact1c result was found in the
specified October campaign settings/configs or configured retained output paths.

**Interpretation.** The useful distinct ingredient of exact1c is additional
observed charm-sensitive information. It is neither an improved C1 odds formula
nor an implicit generator-source C1+C2 response. The D1c migration family is
closer to a conditional response but its fitted amplitude requires a source
check, and the historical results do not supply corrected-Sherpa validation.

**Decision.** Do not rerun algebraic R1c equivalents. No historical result
justifies promoting an exact1c score/migration to a universal ttbar model.
Pure inclusive 1c freedom remains rejected by the corrected October result.
This does not claim that every unrun observation partition has been disproved.
