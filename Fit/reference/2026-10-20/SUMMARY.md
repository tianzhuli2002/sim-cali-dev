# Standalone calibration references

| ID | Configuration | SFb RMS | SFc RMS | SFl RMS | Combined RMS | Status |
|---|---|---:|---:|---:|---:|---|
| `tt_sh_bnf3` | Corrected Sherpa SL + fixed Pythia DL; BNF3, shared/fixed `lcl`, AX0, `m_lb` split | 1.122 | 1.085 | — | 1.103 | REFERENCE |
| `tt_hw_bnf2` | Herwig vs Pythia; BNF2, shared/fixed `lcl`, AX0 | 1.026 | 1.743 | — | 1.430 | HISTORICAL_REFERENCE |
| `tt_hw_bnf3` | Herwig vs Pythia; BNF3, shared/fixed `lcl`, AX0, same `m_lb` structure | 0.934 | 1.749 | — | 1.402 | REFERENCE |
| `z_mg_base` | GN2v01 normal-WP CvsLight children + SV states; HIER3 65–0, MadGraph stress | — | — | 0.916 | — | REFERENCE |
| `z_pw_base` | Same Zll model as `z_mg_base`, Powheg stress | — | — | 2.878 | — | REFERENCE |

RMS values are fit-error-only closure pulls copied from the campaign result tables; the full precision values and fit health are in [`FITS.csv`](FITS.csv). The Zll number is the normal-WP light-flavour RMS. A dash means the campaign did not report that metric for the entry.

## Reading the references

The Sherpa result is the corrected closure: nominal `ttbar_nonallhad_SherpaSL_run3` plus fixed `ttbar_dilep_PPy8_fixed_run3`, compared with full Pythia pseudo-data (`ttbar_nonallhad_run3`). The exact split is part of the model. Do not substitute the historical pure-Sherpa-SL `ttbar_nonallhad_Sherpa` comparison.

For Herwig, BNF3 changes the SFb RMS from 1.026 to 0.934 relative to BNF2 while SFc remains effectively unchanged (1.743 to 1.749). The median SF uncertainty ratio is near one; one low-pT WP65 SFb coordinate is about 1.5 times larger. The accepted common-b structure remains BNF3 with the current bLep c/l normalisations, `m_lb` split, and AX0; the full truth-chain study did not establish a separate free R/A nuisance.

`AX0` is the campaign label, not an INI key. In the snapshots it is represented by the existing A90/X90 bLep odds-ratio complement transfer and fixed W-probe composition; there is no added ordered-W response.

Both Zll references use the same GN2v01 normal-WP CvsLight child model, SV-state structure, and HIER3 65–0 likelihood. MadGraph closes well. Powheg remains unresolved: its SFl RMS is 2.878, with the largest pulls near +5.94 sigma at 60–140 WP90 and +4.59 sigma at WP85.

## Diagnostics and rejected candidates

| ID | Result | Status | Why it is not a baseline |
|---|---|---|---|
| `tt_hw_sv` | Historical values 0.565 SFc / 0.877 combined are quantitatively invalid | INVALID | Both endpoints omitted four backgrounds from five-HistoFile W samples. Down differs from nominal in 648/1140 samples; approximately 28% of the low-pT SFc movement is artefactual. Corrected BNF3 W-B: `/data/leet/FF/campaign_outputs/causal_integration_20_10/tt_hw_bnf3_wb` (exact result pending). |
| `z_mg_v` | SFl RMS 0.916 → 1.047; fit status 0, covQual 3 | REJECTED | The bounded V candidate is technically valid and injections recover, but it worsens MadGraph. |
| `z_pw_v` | SFl RMS 2.878 → 2.634; fit status 0, covQual 3 | REJECTED | It improves Powheg only modestly and is not a portable common correction because MadGraph worsens. |
| `z_cv_oracle` | Fixed C+V source oracle: 0.0824 MadGraph and 0.0446 Powheg normal-WP SFl RMS | ORACLE | Source standardisation only; it is not a fitted or data-constrained likelihood model. |

The corrected V values and fit health are from the 19 October validated candidate. The exact C+V values are source-oracle scores from the 18 October study and must not be read as fit results.

## Historical CvsLight attempts

No Powheg-specific relaxed-CvsLight INI or accepted fit result was found. The only Powheg INI in the current 16 October fit settings is the common `cvsl_all_hier3_65` baseline. A source-level C-child migration oracle moves the Powheg score from 2.516 to 1.115 but moves MadGraph from 1.559 to 1.843; it did not pass the exact-fit, injection, precision, or data-control gates. The corresponding C-only endpoint fit gives 2.956 for Powheg and 0.925 for MadGraph, so it does not improve either baseline.

The older [`zll_direct_cvslight_only.ini`](../../20-9-Presentation/settings/alt_mc/zll_direct_cvslight_only.ini) is MadGraph-only, uses the older direct-flavour model and native Zll pT grid, and is not a Powheg solution. The 7 October standalone CvsLight residual-transfer attempt is also rejected: its saved minimizer snapshot had no healthy final RooFitResult, ended at status 3, and put two SFl coordinates at their configured bounds. The early raw C+V endpoint fit was later invalidated by missing endpoint histograms; the corrected bounded V candidate above supersedes it.

See [`provenance/HISTORY.md`](provenance/HISTORY.md) for the excluded comparisons and campaign records.
