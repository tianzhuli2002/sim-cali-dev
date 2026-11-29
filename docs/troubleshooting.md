# Troubleshooting

## A configured ROOT file is missing

Run the postprocessing command with `--dry-run`. The error names the sample set, selector,
and full expected path. Fix `paths.results_dir`, the job `input_subdir`, or the explicit
file list. Do not replace a production list with `*.root`.

## `hadd` failed

The merge helper prints the exact command and source files. Check the first unreadable or
missing input and rerun. The final output is not replaced on failure; remove only the
temporary path named in the error after confirming no merge is running.

## pT axis mismatch

Inspect `nbins`, `xmin`, `xmax`, and every requested edge in the parent ROOT histogram.
Regenerate the parent histogram or correct the explicitly selected split scheme. Do not
use overflow or edge snapping to make unlike schemes appear compatible.

## A fit output cannot be found

Run `genconfig --settings <file> --dry-run` and use the printed fit name and exact paths.
TREx directories are not selected by wildcard or first-match discovery.

## A fitted parameter or reference is missing

Check the exact parameter name in the TREx fit-result text and the generated config.
Production plotting does not substitute `1 +/- 0` or truncate arrays. For CDI, add or fix
the reviewed mapping rather than enabling a nearby-bin heuristic.

## `map-templates` fails validation

The message identifies the object and its class, axis or parent problem. Fix the source pair: every template parent
needs the matching yield parent. A failed mapping leaves no output, and an existing mapped file is replaced only
with `--force`.

## `trexpseudodata` refuses a file

Embedded ROOT metadata, not backup presence, detects prior application. Verify that the
file belongs to the current fit name. Use `--force` only when intentionally regenerating from a known
clean input. Negative bins require an explicit reviewed policy; random toys are unsupported.
After workspace creation, use
`trexpseudodata --validate-only --validate-xml <RooStats> --workspace <model.root>`
to prove every HistFactory `<Data>` node reads a transformed `_regBin` object, every
recorded `_orig` fingerprint is unchanged, and workspace `obsData` contains the same
total. A mismatch requires a clean `h`, pseudo-data, `w` sequence.
