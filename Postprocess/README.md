# Postprocessing

Run one configured job for one topology:

```bash
python3 Postprocess/runPostprocessing.py JOB TOPOLOGY
```

`TOPOLOGY` is `ttbar` or `zll`. The default configuration is
[configs/postprocess.yml](configs/postprocess.yml). Unknown keys are rejected rather
than guessed.

```bash
python3 Postprocess/runPostprocessing.py --list-jobs
python3 Postprocess/runPostprocessing.py 1 ttbar
python3 Postprocess/runPostprocessing.py 1 ttbar --local
python3 Postprocess/runPostprocessing.py 2 zll
python3 Postprocess/runPostprocessing.py 3 ttbar
python3 Postprocess/runPostprocessing.py pt-split zll
python3 Postprocess/runPostprocessing.py 4 zll
python3 Postprocess/runPostprocessing.py 5 ttbar
python3 Postprocess/runPostprocessing.py 6 zll
python3 Postprocess/runPostprocessing.py 7 ttbar
python3 Postprocess/runPostprocessing.py 8 zll
python3 Postprocess/runPostprocessing.py 8 zll --profile another_comparison
python3 Postprocess/runPostprocessing.py 10 zll
```

Use `--dry-run` to print the exact resolved paths and inputs without importing ROOT.
`--config PATH` is for a deliberate alternate configuration. `--compile-only` is useful
for compiling the ROOT splitter without publishing output.

## Jobs

| Job | Name | Topologies | Purpose |
|---:|---|---|---|
| 1 | `merge` | ttbar, Zll | Submit hardened `hadd` merge jobs to Condor. `--local` runs them locally. |
| 2 | `flavour-fractions` | ttbar, Zll | Write configured flavour fractions and batch bar/pie plots. |
| 3 | `pt-split` | ttbar, Zll | Produce validated, fresh fit templates. |
| 4 | `sv-mass` | ttbar, Zll | Focused SV-mass flavour diagnostics. |
| 5 | `plots` | ttbar, Zll | Generate TRExFitter pre-fit plots. |
| 6 | `check-outputs` | ttbar, Zll | Check the configured required merged samples. |
| 7 | `per-flavour` | ttbar, Zll | Broad topology-specific per-flavour diagnostics. |
| 8 | `alt-nom-plots` | ttbar, Zll | One configured nominal/alternative comparison profile. |
| 10 | `flavour-yields` | Zll | Zll flavour-yield comparisons. |

Job 9 was removed. pT-by-eta templates are produced with job 3.

## Inputs and outputs

Edit only [configs/postprocess.yml](configs/postprocess.yml) for normal operational
changes: `paths`, raw FastFrames directories, required merged samples, pT schemes, and
job-specific file/output/profile settings. Exact configured files are required; missing
ones fail production. Optional samples are listed explicitly. The runner never selects a
broad `*.root` default.

Job 1 is Condor by default. Its generated scripts and submit files go under the configured
Condor job directory and use temporary `hadd` outputs, readability checks, and atomic
rename. A failed merge does not publish a partial ROOT file.

Job 3 reads `all/` and writes fresh ROOT files to `splitByPt/`. pT intervals are strict
`[low, high)` and exclude both underflow and
overflow. ttbar produces the common scheme `[20,40)`, `[40,60)`, `[60,140)`, `[140,400)`.
Zll produces this common scheme as well as the Zll-native `[20,50)`, `[50,100)`,
`[100,150)`, `[150,300)` scheme in the same output. The two overlapping schemes are
validated separately and must not be summed together for closure.


Zll pT-by-eta templates are also part of job 3 and remain in `splitByPt/`. Their parent is
the `jet1_abs_eta` histogram, with absolute-eta bins `[0,0.8)`, `[0.8,1.6)`, and
`[1.6,2.5)`. A signed-eta parent is rejected rather than applying positive-only edges.

## TREx pre-fit plots

Job 5 generates its working files under the configured logs/working directory and runs
`trex-fitter hwd` with checked subprocess execution. For Zll, the extracted files
`Zll_basic_final_l.root`, `Zll_basic_final_c.root`, and `Zll_basic_final_b.root` are a
manual prerequisite. The job does not run extraction automatically. If they are missing,
it reports the configured `extract_lcb.py` command and stops.

## Troubleshooting

- Missing configured file: run the same command with `--dry-run`, then fix the exact path
  or sample list in the YAML.
- Failed `hadd`: inspect the configured Condor log directory. The worker command and every
  input file are printed; partial output is removed.
- pT-axis mismatch: fix the FastFrames parent histogram axis or choose only exact existing
  edges. The splitter does not snap boundaries or include overflow.
- Missing Zll pre-fit inputs: run the printed `extract_lcb.py` command manually, then rerun
  job 5.
- Missing comparison profile: inspect `jobs.alt_nom_plots.<topology>` and use
  `--profile NAME` only for an explicitly listed profile.
- Missing Zll per-flavour variable: job 7 lists the exact l/c/b histogram paths and stops;
  it never calls a partial diagnostic suite successful.
