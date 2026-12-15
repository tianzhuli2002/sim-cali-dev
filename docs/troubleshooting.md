# Troubleshooting

## Missing input histograms

Check the FastFrames input directories and `output_root` in
`Postprocess/configs/postprocess.yml`. From the repository root, in the
Postprocess environment, inspect the merge plan:

```bash
python3 Postprocess/runPostprocessing.py merge ttbar --period run3 --dry-run
```

Use `zll` for Z+jets. Check `samples.<topology>.source_dir` and the input lists under `outputs`. Without `--period`
the files of both run periods are required. For a missing fit input, check the file or histogram named by `genconfig`
and the `[paths]` section of the settings: a fit reads `postprocess_root` (or `--postprocess-root`), else the
`output_root` of `Postprocess/configs/postprocess.yml`.

## A sample has no product for the run period

`genconfig` and `map-templates` refuse a source without a merged product for the requested period (for example the
Powheg+Pythia8 Z+jets or Sherpa ttbar samples in Run 2). The available periods are listed in
`sample_naming.SOURCE_REGISTRY`; a new product needs its merge output in `Postprocess/configs/postprocess.yml` and
its period in the registry.

## An input diagnostic is NOT_APPLICABLE

With `--settings`, generator comparisons are made only for MC-to-MC settings (nominal vs alternative), and requests
for populations outside the fit are skipped. Run without `--settings` for the comparisons of `diagnostics.yml`.

## `hadd` failed

The merge helper prints the exact command and source files. Check the first unreadable or
missing input and rerun. The final output is not replaced on failure; remove only the
temporary path named in the error after confirming no merge is running.

## pT axis mismatch

Inspect `nbins`, `xmin`, `xmax`, and every requested edge in the parent ROOT histogram.
Regenerate the parent histogram or correct the explicitly selected split scheme. Do not
use overflow or edge snapping to make unlike schemes appear compatible.

## TRExFitter does not start

Check that `ROOT_SETUP`, `TREX_BIN` and `TREX_RUNTIME` are set. The ROOT
installation must match the one used to build TRExFitter.

## The fit is not accepted

Check the stage logs and `configs/ACCEPTANCE.json` in the fit directory.
If a run was interrupted, rerun `runfit` with the same settings and
output directory. If the settings or inputs have changed, use a new
output directory.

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
