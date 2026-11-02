# Postprocess workflow

Use one production runner from the repository root, in the project ROOT/Python
environment (`cd Fit; source setup.sh; cd ..`):

```bash
python3 Postprocess/runPostprocessing.py merge ttbar
python3 Postprocess/runPostprocessing.py make-inputs ttbar
python3 Postprocess/runPostprocessing.py check ttbar --stage inputs
python3 Postprocess/runPostprocessing.py merge zll
python3 Postprocess/runPostprocessing.py make-inputs zll
python3 Postprocess/runPostprocessing.py check zll --stage inputs
# Only when distinct Zll yield/template owners are requested:
python3 Postprocess/runPostprocessing.py map-templates zll
```

Use `--config FILE` for an explicit operator YAML, `--dry-run` to inspect the
plan, and `--list-jobs` for supported operations. `--only` selects an exact
source filename for merge/projection or a mapping product key for map-templates.
`--force` replaces outputs; `--resume` skips existing validated products where
supported. `--compile-only` applies only to make-inputs. Merge alone supports
`--local`, `--ready-only`, and detailed `--verbose` input listing. Use
`--workers N` for bounded make-inputs or input-check workers. Full validation
is the default; reduced validation is an explicit make-inputs-only choice.
`--output-root DIR` overrides the configured root for an isolated release or
pilot. The maintained root is `/data/leet/FF/sim_cali_inputs/master`; production
should be staged elsewhere and promoted only after validation.

For a publishable bundle, stage into a new directory under
`/data/leet/FF/sim_cali_inputs/releases/`, run both topologies and the mapped
source there, then use
[`prepare_master_release.py`](prepare_master_release.py) to run the full release
checks and write matching evidence. The exact production and promotion commands,
including the current input blockers, are in
[`MASTER_INPUTS.md`](MASTER_INPUTS.md).

## Declarative configuration

`configs/postprocess.yml` has these roots:

- `output_root`: `/data/leet/FF/sim_cali_inputs/master`; `all/` holds merged parents and
  `splitByPt/` holds exact projected Fit inputs;
- `execution`: the existing explicit merge/runtime resource choices;
- `binning`: named pT edge sets;
- `samples`: topology source roots, exact family identities and periods;
- `projections`: topology selections, binning and required compact projections;
- `mappings`: explicit yield/template products.

The canonical configuration lists exact compact inputs and required
projections. The runner uses the maintained merge and compact-projection
kernels; relative paths resolve from the YAML. The configured pT grids retain
the native Zll and common simultaneous-fit intervals.
Unknown roots and missing required inputs fail. Historical job-oriented YAML
is read only via `postprocess_legacy.load_context`, explicitly, never through
the production loader.

## Yield/template ownership

A product declares, for example:

```yaml
mappings:
  zll_madgraph_sherpa:
    topology: zll
    yields: Zll_Z_jets_MadGraph
    templates: Zll_Z_jets_Sherpa
    statistics: yield_source
    periods: [run3]
    preserve: [flavour, pt, pcbt]
```

Fit expresses the same owners as `samples.zll_yields` and `zll_templates`.
Both sides use `template_mapping.MappedTemplate` and exact registered sources.
The mapped stem is derived once; users do not construct it in Fit settings.

The run-3 hybrid is `N_i = N_parent^MG × S_i^Sherpa / sum(S^Sherpa)`.
MadGraph owns the parent yield, PCBT efficiency denominator and statistical
source. Sherpa supplies the normalised conditional SV shape and auxiliary-
category fractions; its Sumw2 is not read into the mapped output. Each mapped
bin's variance is `V_parent^MG × S_i^Sherpa / sum(S^Sherpa)`, represented as an
independent per-bin MC-stat term for TREx. The mapped parent closes to the
MadGraph parent SumW and SumW2. The implementation does not encode the
correlations between bins induced by normalising the Sherpa shape. Calibration
denominator histograms and non-fit projections come directly from the MadGraph
yield owner.

Mapping rejects missing parents, inconsistent parent sets, non-finite/negative
bins, absent nontrivial Sumw2, invalid denominators and failed staged closure.
A proven both-empty parent remains empty. Publication is atomic and source
provenance is embedded in ROOT. No source globbing, nearby-bin substitution or
missing-source fallback is used. `tests/test_mapped_templates.py` checks the
contract on tiny ROOT files; the refactor validation also extracts a small real
Sherpa/MadGraph subset without modifying production inputs.

## Diagnostics and historical studies

`python3 Postprocess/runDiagnostics.py --list-jobs` exposes diagnostic jobs with
`configs/diagnostics.yml`. The score-study override is
`--config Postprocess/configs/score_study_run3.yml`. Diagnostic imports and job declarations are isolated
from the production registry. The old generic `root_tools.map_histo` remains an
explicit diagnostic module; its CLI entry point was removed. It is not the
production parent-preserving mapper. Historical and campaign-specific YAML is
kept under `configs/archive/`; only `configs/postprocess.yml` is the maintained
production configuration. The archived `postprocess_16_10.yml` names missing
Fit-campaign HIER3 files and is not a valid production route. For explicit
historical Python reproduction of job-oriented YAML use
`postprocess_legacy.load_context`; the normal runner does not translate it.

The canonical config projects HIER3 directly from the approved compact joint
parent for the Powheg+Pythia Z sample. Current MadGraph, Sherpa and Zll
background compact files do not contain that joint parent, so HIER3 fits using
those sources remain unavailable until the joint observable is present in their
compact inputs. No Fit-campaign output is used as a production dependency.
