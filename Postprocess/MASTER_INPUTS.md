# Master calibration inputs

The maintained production description is
[`configs/postprocess.yml`](configs/postprocess.yml). Its configured output root
is `/data/leet/FF/sim_cali_inputs/master`; a validated release must be produced
under `releases/` and promoted before Fit settings use that path. No master has
been published yet; see [MASTER_INPUT_VALIDATION.md](MASTER_INPUT_VALIDATION.md).

The configured merge inventory is exact. ttbar uses
`/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_1_10` for Run 2 and
Run 3 data, Powheg+Pythia, Herwig, Sherpa, W+jets, Z+jets, single top and
diboson parents. Zll uses
`/data/leet/FFTutorial/output_histograms_sim_cali_Zll_16_9` for Run 2 and
Run 3 data, Sherpa, MadGraph, VBS, W+jets, ttbar, single top, WZ and ZZ. The
Run 3 Powheg+Pythia Z parent is sourced from
`/home/leet/FF/output_histograms_sim_cali_Zll_Powheg_16_10`.

The ttbar projection contract retains the common pT grid
20–40, 40–60, 60–140 and 140–400 GeV; `base` and `WAnti90`; the configured
raw-GN2 pairs; b-lepton CvsB at PCBT90; W-probe Reconstruction and SVPair
auxiliaries; and the PCBT90 b-lepton W-max partition.

The Zll contract retains both native pT bins 20–50, 50–100, 100–150 and
150–300 GeV and the common simultaneous-fit bins. It projects the configured
CvsLight threshold-0.90 children on PCBT100–65 and the PCBT65 raw-GN2 split at
3.5. The run-3 MadGraph-yield/Sherpa-shape product is a first-class mapped
source. HIER3 is projected from a compact joint parent when configured; the
current canonical config can do this for Powheg+Pythia only.

For the hybrid source, MadGraph owns each flavour × pT × PCBT parent yield,
efficiency denominator and Sumw2. Sherpa supplies only its normalised
conditional shape. Mapped bin variances allocate the MadGraph parent Sumw2 in
proportion to the Sherpa bin yield and are represented as independent per-bin
MC-stat terms. The source-side Sherpa Sumw2 is not used. See
[`README.md`](README.md#yieldtemplate-ownership) and
[`tests/test_mapped_templates.py`](../tests/test_mapped_templates.py).

Zll SV rebinning is planned per unsplit fit parent from exact shared source
edges. It merges adjacent bins only, preserves SumW and SumW2, and never clips
negative bins. A release is not valid if a required source parent has a
negative total, since no non-negative binning can preserve that parent yield.
The shared plan must cover the complete configured Zll split inventory:
produce it with `make-inputs zll` without `--only`. The mapped-source job checks
the exact source-file inventory and matching binning metadata before writing,
and carries that binning provenance into the hybrid ROOT file. A single-file
`--only` projection is a pilot output and cannot be mapped into the full master.

All documented maintained Fit settings now point at the intended master root,
but input-based Fit generation must wait until that root is published. After
the input blockers are resolved, stage one exact release under `releases/`.
Choose a new release name, then run:

```bash
RELEASE=/data/leet/FF/sim_cali_inputs/releases/new-release
mkdir -p "$RELEASE"
python3 Postprocess/runPostprocessing.py merge ttbar --local --output-root "$RELEASE"
python3 Postprocess/runPostprocessing.py merge zll --local --output-root "$RELEASE"
python3 Postprocess/runPostprocessing.py make-inputs ttbar --output-root "$RELEASE"
python3 Postprocess/runPostprocessing.py make-inputs zll --output-root "$RELEASE"
python3 Postprocess/runPostprocessing.py map-templates zll --output-root "$RELEASE"
python3 Postprocess/prepare_master_release.py "$RELEASE"
```

`prepare_master_release.py` checks the exact `all/` and `splitByPt/` ROOT
inventories, runs full merged-parent and projection-closure validation for both
topologies, requires one shared Zll binning plan for every configured Zll file,
checks the compact-parent HIER3 outputs, and independently checks hybrid
contents and MG-only Sumw2 allocation. It writes `validation.json` and a
manifest bound to that report only after all checks pass. Promote only with:

```bash
python3 Postprocess/publish_master_inputs.py "$RELEASE"
```

The publisher requires both JSON files to identify that exact release and
report `passed`, and checks that the manifest names the exact validation-report
digest. It atomically replaces the `master` symlink and refuses to replace a
real directory. The current release cannot pass until the compact joint HIER3
parents and negative W+jets parent are resolved; the command sequence above is
the production route after those inputs are approved.

Historical and campaign-specific Postprocess YAML is kept under
[`configs/archive/`](configs/archive/). `diagnostics.yml` and
`score_study_run3.yml` remain diagnostic configurations, not alternate
production descriptions.
