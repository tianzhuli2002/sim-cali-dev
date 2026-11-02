# Joint-variable availability

This audit uses the validated current 1_10 parent inventory in
`diagnostics/wprobe_fullstat_1_10/input_audit/root_parent_inventory.csv`, the
maintained new tag-side shard schema in
`diagnostics/muon_tag_side_2_10/PARENT_SCHEMA.csv`, and the exact Zll parent
contract in `diagnostics/zll_tight_wp_2_10/DISCRIMINATOR_FEASIBILITY.md`.
The tag-side merged-parent check and full-stat 85/77 reproduction are still
pending; tag-side combinations below are available in its production schema,
not yet cleared for physics interpretation.

For ttbar, the ordered-score parent jointly contains the average W-pair SV
mass, W1/W2 pT and PCBT, ordered raw GN2, ordered CvsLight probabilities, and
truth W flavour in its truth counterpart. The separate SV-pair parent contains
individual W1 and W2 mSV with W pT/PCBT and truth W flavour. No existing parent
contains individual active-probe mSV together with either score family. Those
observations must therefore be fit independently. The new tag-side pretag
production adds bLep/bHad PCBT to its RawGN2 score parent, and its separate
SVPair parent carries active mSV plus bHad PCBT. It still does not provide a
joint active-mSV + score parent.

Zll is better covered: the existing tagger-truth parents store mSV, pT, PCBT,
CvsLight, and truth flavour together; the raw-GN2 truth parent stores mSV, pT,
PCBT, raw GN2, probability status, and truth flavour together. Exact Zll
observation splits and direct topology-truth oracles do not need a new
FastFrames variable.

**Joint-parent gate:** if a later preferred ttbar model needs active-probe
mSV together with ordered CvsLight or raw GN2, first require independent fit
gains from both sides. Only then write a minimal joint-parent production
justification; do not construct a product of the separate marginal
histograms.
