# Zll generator-fit configuration equivalence

The MadGraph+Pythia8 and Powheg+Pythia8 alternative fits were compared at the
same starts (`0.75`, `1.0`, `1.5`) against Sherpa nominal. The generated-config
audit is recorded in `ZLL_GENERATOR_SYMMETRY_AUDIT.csv`.

For each start, the audit normalised away job/output identifiers, output paths,
alternative Z+jets sample identity/path, and the expected generator-specific
direct-truth values. It compared the remaining generated TREx configuration.
Each pair has 52 regions, 208 sample blocks, and 2,724 normalized lines, with
zero unexplained differences. The 40 fixed SFb/SFc values per alternative
were independently checked against direct truth; the largest absolute
difference is below `5.1e-6`, consistent with five-decimal config rounding.
The SFl reference uses exclusive PCBT intervals at normal working points and
the configured interval union for HIER3 `65–0`.

The local execution runner then changed only `HistoPath` and `OutputDir` in
each source config. It checks that restoring those two fields reproduces the
source text exactly. The alternative sample and direct-truth differences
remain intentional. The local Powheg run uses the fresh re-lineaged composite
input directory; its shared inputs have matching SHA256 values and only the
Powheg split ROOT is replaced by the fresh Postprocess output.

This establishes fit-configuration symmetry for the tested staged roots. It
does not close the historical upstream FastFrames-shard → merged ROOT →
splitByPt lineage for the Sherpa and MadGraph alternative/nominal samples;
that remaining provenance limit is documented in `ZLL_INPUT_LINEAGE_FINAL.csv`.
