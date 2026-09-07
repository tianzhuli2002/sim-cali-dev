# Postprocess refactor, 30 July 2026

## Scope

This change simplifies the operator-facing Postprocess workflow while retaining
the established scientific protections and ROOT transaction model.

## Implemented phases

### Phase 1: configuration and command interface

- Replaced nested `defaults.paths.results_dir` with one top-level `output_root`.
- Kept job input and output directories explicit.
- Removed configurable merge mode and split flow pseudo-options.
- Made Condor the default merge execution; `--local` remains explicit.
- Made named jobs primary while retaining numeric aliases.
- Derived split input filenames from exact merge outputs.
- Moved resume, force and development-only missing-input behaviour to CLI flags.
- Changed the active configuration to the reproduced Run-3 ttbar and Zll inputs.

### Phase 2: b-enhanced physics workflow

- Unified fixed-WP and continuous raw-score diagnostics under
  `study-b-enhanced`.
- Made raw inequalities authoritative for every named selection.
- Retained WP90/WP85/WP77 as labelled raw-score reference profiles.
- Added mandatory discrete-rank versus raw-score Sumw/Sumw2 equivalence checks.
- Moved all fixed and raw single-/double-b projections to
  `build-b-enhanced-profiles`.
- Replaced `validation_only` filtering with explicit `project.single_b` and
  `project.double_b` lists.
- Rejects bHad-selected profiles for double-b projection.
- Separated baseline outputs (`splitByPt`) from final profile outputs
  (`fitInputs`).

### Phase 3: performance and memory

- Indexed each merge source directory once rather than rescanning it for every
  logical input.
- Validated physical ROOT headers concurrently.
- Reduced default merge output to logical-family summaries; `--verbose` prints
  every shard.
- Added truth-summary and reconstructed-yield indexes to avoid rebuilding
  denominator and category totals for every raw threshold.
- Fixed the mult3 denominator so retention is measured relative to the full
  preselection rather than the already-selected cells.
- Retained isolated ROOT workers and atomic publication.

The full cumulative-array rewrite of all fine THnSparse scans is intentionally
not included in this patch. The new cache layer removes repeated denominator and
category scans without replacing the proven sparse-cell semantics in one large
step. A cumulative implementation can now be compared against the synthetic and
ROOT equivalence tests in a separate change.

### Phase 4: physics outputs

- Renamed plots around the selected object and metric.
- Added weighted error bars to one-dimensional scan plots.
- Added WP reference lines to raw-score scans.
- Corrected the ttbar data/MC background inventory to include diboson, matching
  the maintained Fit model.
- Added `smplotlib` to the Fit package metadata, matching its runtime imports.

## Main commands

```bash
python Postprocess/runPostprocessing.py merge ttbar
python Postprocess/runPostprocessing.py merge zll
python Postprocess/runPostprocessing.py build-base ttbar
python Postprocess/runPostprocessing.py build-base zll
python Postprocess/runPostprocessing.py study-b-enhanced ttbar
python Postprocess/runPostprocessing.py build-b-enhanced-profiles ttbar
```

## Validation boundary

The repository tests validate configuration, merge inventory resolution,
selection semantics, weighted summary caching, Fit routing and synthetic
rank/raw equivalence without requiring ROOT. Tests marked for PyROOT continue to
validate real THnSparse projection and atomic ROOT publication when run inside
the configured Fit environment.
