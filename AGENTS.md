# sim_cali_test repository instructions

This repository implements an ATLAS FTAG simultaneous calibration using ttbar single-lepton and (Z\to\ell\ell+)jets regions with TRExFitter.

Read the root README and the relevant `Postprocess/README.md` or `Fit/README.md` before changing an active workflow.

## Environment

For Fit work, always initialise the environment with:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
```

`setup.sh`:

* initialises ATLASLocalRootBase;
* sets up StatAnalysis;
* loads the required ROOT release;
* creates or activates `Fit/.venv`;
* exports `VIRTUAL_ENV`, `PATH` and `PYTHONPATH`;
* installs the Fit package in editable mode.

Do not separately activate `.venv` or run `pip install -e .` unless diagnosing a specific setup problem.

The `rg`/ripgrep command is unavailable. Use:

* `grep`;
* `find`;
* `sed`;
* `awk`;
* Python.

## Analysis philosophy

This is a focused single-user physics analysis.

Prioritise:

1. scientific correctness;
2. explicit physics behaviour;
3. reproducibility;
4. performance;
5. human readability;
6. maintainability.

Do not treat it as a public framework.

## Physics-analysis code principles

- Prioritise scientific correctness, explicit reproducibility, production performance, physicist readability and maintainability, in that order.
- Prefer direct human-readable configuration and hard failures for missing, unknown, ambiguous or inconsistent physics inputs.
- Do not add typo tolerance, aliases, automatic discovery, path guessing, generator inference, broad fallbacks, compatibility layers, manifests or schema machinery.
- Keep abstractions only when they centralise genuinely shared scientific behaviour or prevent inconsistencies; limited channel-specific repetition is acceptable.
- Preserve intentional physics choices during cleanup. Separate mechanical renaming, correctness fixes and physics changes.
- Protect sample composition, binning, source routing, ROOT contents, fit parameters and pseudo-data/workspace consistency with focused validation.

Avoid:

* schema versions;
* split manifests;
* fit workflow manifests;
* migration layers;
* generic schemas;
* generic workflow engines;
* plugin registries;
* generated hash-based fit names;
* broad backwards compatibility;
* silent fallbacks;
* automatic stale-output discovery.

Keep only infrastructure that directly prevents a realistic physics or destructive-data error.

## Supported interfaces

Postprocessing should have one normal interface:

```bash
python3 Postprocess/runPostprocessing.py JOB TOPOLOGY
```

Do not reintroduce separate ttbar and Zll runners or YAML-defined recursive workflows.

Fit commands should be run from `Fit/` after sourcing `setup.sh`.

Use explicit human-readable fit names from the settings. Existing names and outputs must remain resolvable unless a deliberate physics change requires a new result.

Do not place settings hashes in normal fit directory names.

## ROOT and fit strictness

Required ROOT files and histograms must be explicit.

Fail on:

* missing files;
* missing histograms;
* incompatible ROOT classes;
* wrong axes;
* unavailable exact pT edges;
* non-finite contents or errors;
* failed content or error closure;
* missing fitted or explicitly fixed parameters;
* incompatible comparison grids;
* zero or invalid normalisation denominators.

Do not silently:

* substitute unity;
* substitute zero;
* use a nearby bin;
* fall back from `pTSplits` to `NOSYS`;
* use nominal in place of alternative MC;
* truncate arrays;
* skip required variables;
* select the first matching file.

## pT convention

The maintained interval convention is:

```text
[low, high)
```

The common scheme is:

```text
20–40
40–60
60–140
140–400
```

The Zll-native scheme is:

```text
20–50
50–100
100–150
150–300
```

ttbar produces common bins.

Zll produces common and Zll-native bins, with retained pT×absolute-eta templates inside `splitByPt`.

Do not produce a Zll 300–500 analysis bin unless explicitly requested by the physics configuration.

## Generated and legacy material

Keep generated output outside maintained source directories.

Remove generated:

* `__pycache__`;
* `.pyc`;
* ACLiC `.so`, `.d` and `.pcm`;
* temporary ROOT files;
* generated config fragments;
* stale backup files.

Move superseded settings to `Fit/settings/legacy/`.

Do not alter legacy settings merely to make them satisfy current validation.

Before deleting a file:

1. search all callers;
2. check shell scripts and settings;
3. identify any unique physics behaviour;
4. compare with its maintained replacement;
5. remove it only when superseded.

## Plotting

Plotting should focus on the fitted analysis range.

Reference CDI bins with partial overlap may remain visible but should be clipped by the fitted pT frame.

Large CDI uncertainties must remain numerically unchanged, but should not determine the main SF plot y-axis. The fitted SF values and fitted uncertainties should determine the displayed y-range.

Do not hide or alter reference uncertainties in CSV values, residuals or pulls.

## Tests

Run relevant focused tests first, then the wider suite.

Typical commands:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh

PYTHONPATH=src MPLCONFIGDIR=/tmp/matplotlib \
python tests/<relevant_test>.py

PYTHONPATH=src MPLCONFIGDIR=/tmp/matplotlib \
python -m unittest discover \
  -s tests \
  -p 'test_*.py' \
  -v
```

For Postprocess:

```bash
cd /home/leet/FF/sim_cali_test

PYTHONPATH=Postprocess:Fit/src \
MPLCONFIGDIR=/tmp/matplotlib \
python3 -m unittest discover \
  -s Postprocess/tests \
  -p 'test_*.py' \
  -v
```

Use `python -m py_compile` on changed Python modules and run:

```bash
git diff --check
```

Do not add CI unless explicitly requested.

## Documentation

Update documentation only after behaviour is stable.

Keep the existing practical, human style. Use tested commands and short explanations.

Do not add architecture prose, schema documentation or generic framework terminology unless it is required to operate the physics analysis.
