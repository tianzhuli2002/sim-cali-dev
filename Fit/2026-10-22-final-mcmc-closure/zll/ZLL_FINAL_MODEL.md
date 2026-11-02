# Zll final MC→MC closure model (frozen 2026-10-22)

## Model

Sherpa Z+jets templates (existing `cvsl_all_hier3_sf65` structure) plus:

| Element | Definition | Status |
|---|---|---|
| `alpha_Zll_CharmCV_PowhegLogit` | existing exact charm CvsLight×SV mode, normal PCBT intervals, N(0,1) | retained, unchanged |
| `alpha_Zll_BottomCV65_PowhegLogit` | **new**: truth-b child×SV redistribution inside each b × pT × 65–0 (HIER3) parent, endpoint = Powheg+Py8 shape, parent total preserved, N(0,1), linear (code-0) interpolation | added |
| `SFl_pcbt65_<pt>` | free NormFactor with **log SFl65 ~ N(0, 0.2)** per pT bin | changed from fully free |

Architecture tag in the product runner: `AZBG`. Implementation: `tools/zmods.py`.

## Why the b mode, not a charm mode

`SFc_pcbt65_60_140` is biased only when the Z pseudo-data are Py8-showered. Released alone in the
exact standalone Zll fit, it moves by **+0.279 (Powheg) / +0.281 (MG), 4.4σ**. That reproduces the
1.26–1.39 seen in every combined fit with Py8 Z data.

Decomposing that shift by likelihood bin and truth flavour (`HIER3_65_CHARM_DIAGNOSIS.csv`,
`plots/zll_sfc65_60_140_decomposition.png`):

* **truth-b residuals: +0.288 (Powheg), +0.263 (MG)**: RAW_HIGH and RAW_LOW_C_HIGH;
* truth-c residuals: +0.012 / −0.043;
* truth-light residuals: +0.030 / +0.056.

Pre-fit (`HIER3_65_PREFIT.csv`), the Sherpa b template in 65–0 differs from both Py8 samples in the
same way. RAW_HIGH high-SV-mass is −5…−7%, RAW_HIGH no-SV is +10…+20% and RAW_LOW_C_HIGH low-SV-mass
is +2…3%. Significance reaches |z| 8–22 at 60–140 GeV. The b parent rate ratio is 1.00–1.01, and the
charm and light children are consistent with MC stat.

Because b dominates HIER3, a small b excess in the charm-like child RAW_LOW_C_HIGH is absorbed by
SFc65 when it floats (combined fit) or by SFl65 when SFc is fixed (standalone: SFl65 = 1.27, 1.73,
1.37, 1.14).

* **Classification:** conditional b child×SV shape response. It is not a parent rate, not the
  65–0 unitarity treatment, not MC stat, and not charm C×V.
* **Supported interpretation (not established):** a shower/hadronisation difference in b-hadron
  decay/SV reconstruction between Sherpa and Pythia8, since Powheg and MG (both Py8) agree.

The existing charm C×V never covered HIER3 (`Regions:` lists only `SCORE_*`). Extending charm C×V to
HIER3 (`cCV65`) was screened and gives β = 0.7 ± 0.55, with no closure change. It is not needed.

## Evidence

Standalone exact fits use the oracle SFb/SFc fixed at truth, as in the TREx references
(`ZLL_EXACT_STANDALONE_SUMMARY.csv`). All are 0/0/3. The M0 runner reproduces the TREx fit to 0.001.

| | Powheg normal SFl RMS (ind.) | Powheg SFl65 RMS | MG normal | MG SFl65 | β_b65 |
|---|---|---|---|---|---|
| current (C×V) | 0.390 | 2.45 | 0.802 | 2.53 | — |
| + bCV65, SFl65 free | 0.379 | 0.30 | 0.785 | 0.98 (**40–60 at the 0.5 bound**) | 0.99 ± 0.04 / 1.08 ± 0.03 |
| + bCV65, SFl65 = 1 | 0.373 | pulls up to 3.7σ | 0.784 | up to 1.7σ | |
| **+ bCV65, log SFl65 ~ N(0, 0.2)** | **0.374** | **0.53** | **0.786** | **0.56** | 0.99 ± 0.04 / 1.07 ± 0.03 |

Oracle-free product fits (ttbar Sherpa model + Zll Sherpa model; Py8 pseudo-data in both;
`exact/combined_zfinal/`) give independent-error pull RMS:

| | C6 tt SFc | C6 Z SFc | C6 Z SFl | C7 tt SFc | C7 Z SFc | C7 Z SFl | at limit |
|---|---|---|---|---|---|---|---|
| AZ (current) | 1.62 | 1.65 | 0.92 | 1.94 | 1.88 | 1.30 | 0 |
| AZB | 1.08 | 1.17 | 0.50 | 1.35 | 1.49 | 1.13 | **1 (C7 SFl65_40_60 = 0.500)** |
| **AZBG** | **1.07** | **1.17** | **0.54** | **1.33** | **1.48** | **1.13** | **0** |

* C0/AZBG: 0/0/3, Asimov closure equal to A0, median SF error ratio 1.004, max 1.10
  (`SFl_pcbt90_60_140`). AZT, for comparison, has max 2.84.
* β is 0.98 ± 0.04 (C6) and 1.08 ± 0.03 (C7), with max |ρ(β, SF)| = 0.16.
* The mode is derived from Powheg and closes MG within errors, so it is portable between the two Py8
  generators.

## SFl 65–0

Data-only information (C0 combined, everything else profiled) is σ = 0.34, 0.28, 0.15 and 0.18 at
20–40, 40–60, 60–140 and 140–400 GeV. Z therefore measures 65–0 light only above 60 GeV.

| Option | Verdict |
|---|---|
| A, free | Closes Powheg, but MG 40–60 runs to the 0.5 bound in standalone and in C7. Rejected (range-limit pathology). |
| B, fixed at 1 | Truths are 0.82–1.02, so this imposes 6–18% offsets with no uncertainty (Powheg 60–140: 3.7σ). Rejected. |
| **C, log-Gaussian 0.2** | **Selected.** The width is chosen *a priori*: generator spread of the exclusive 65–0 light truths (0.82–1.02, |log| ≤ 0.2), consistent with tight-WP light-calibration uncertainties. It is not tuned. Widths 0.1/0.3 give Powheg 1.00/0.38 and MG 0.67/0.63; 0.1 over-constrains, 0.3 is equivalent. |
| D, tied to 70–65, σ_smooth 0.1/0.2 | Worsens MG (40–60 at −2.2σ in the projector). MG's own 70–65 vs 65–0 light truths differ by 12%, so neighbour tying is not supported. Rejected. |

## Truth-definition note

Here SFl65 is scored against the **exclusive 65–0** truth, the interval the NormFactor acts on. The
2026-10-22 audit scorer, used for the combined tables, still uses the 70+65 union. It affects one
coordinate per pT bin.

## Frozen

Zll is frozen. Do not add further Z modes unless a new, specific residual requires one. The remaining
Z-side tensions are not addressed by this model:

* Z SFb (C6/C7 Z b RMS 1.8/2.2; worst `SFb_pcbt90_60_140`). This is the known Z b-production ME
  dependence: SFb is set by ttbar.
* ttbar SFl 1.5 (the low-pT loose-light topology transfer, AZT).
