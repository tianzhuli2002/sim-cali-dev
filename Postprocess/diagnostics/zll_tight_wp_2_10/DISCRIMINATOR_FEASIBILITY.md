# Zll tight-WP discriminator feasibility

The 1_10 merged Sherpa and MadGraph ROOT files have matching exact
`THnSparse` layouts for the primary Z+jets signal parents. The source scan uses
the explicit Sherpa and MadGraph files, the disjoint `[low,high)` pT bins, and
the maintained `70–65`/`65–0` PCBT selections. The low, high, and invalid
categories close in both SumW and SumW2 for every flavour and pT bin.

| Information | Exact current-input availability | Fit consequence |
|---|---|---|
| CvsLight | Stored as a scalar axis in `NOSYS/ZllCalibrationTaggerTruth`; 50 bins over `[0,1]`, including the exact 0.90 edge. | Exact binary split is available. At 0.90 it enriches charm in 70–65, but both sides remain bottom dominated. |
| Raw GN2 b discriminant | Stored in `NOSYS/ZllCalibrationTaggerRawTruth`; 600 bins over `[-30,30]` with 0.1 spacing, including exact 3.5. | Exact binary split is available in 65–0. It separates a lower-score slice with about 84% b from the high-score slice with about 99% b. This is the first fit candidate. |
| GN2 multiclass probabilities | `pb`, `pc`, `pu`, and `ptau` are stored as separate 25-bin probability axes in the diagnostics parent. | Binned probabilities are available, but no maintained exact three-class event definition is currently specified. Do not derive a continuous CvsB score from these coarse bins. |
| CvsB | No scalar CvsB axis is stored. The b and c probabilities are coarse-binned; their event-level ratio cannot be reconstructed exactly from these cells. | `NOT_AVAILABLE` for an exact CvsB fit. Do not approximate it or request a new FastFrames production in this stage. |
| SV mass | Probe SV mass is a joint axis in the tagger truth parents with edges `[-1000,0,250,...,6000]` MeV. | Coarse SV mass is available. The parent has no dedicated SV-validity axis, and the current source contract does not establish that negative mass is an exact no-SV sentinel. Do not label a mass bin as validity or build a valid/invalid split without that contract. |
| Jet eta | A probe-eta axis exists in the GN2Flip parent. | It is not jointly stored with the nominal GN2v01 CvsLight/raw-GN2 parents used for these fits, so it cannot form a matched nominal-GN2 observation split. |

The exact shared tagger-truth key is
`NOSYS/ZllCalibrationTaggerTruth/hist_nd_jet1_SV_mass_vs_jet1_pt_vs_jet_Zll_probe_GN2Flip_pcbt_rank_vs_jet_Zll_probe_GN2_pcbt_rank_vs_jet_Zll_probe_GN2_c_vs_light_vs_jet_Zll_probe_GN2_probability_status_vs_jet_Zll_probe_fit_flavour_ZllCalibrationTaggerTruth`.
The raw-GN2 key is
`NOSYS/ZllCalibrationTaggerRawTruth/hist_nd_jet1_SV_mass_vs_jet1_pt_vs_jet_Zll_probe_GN2Flip_pcbt_rank_vs_jet_Zll_probe_GN2_pcbt_rank_vs_jet_Zll_probe_GN2_b_discriminant_vs_jet_Zll_probe_GN2_probability_status_vs_jet_Zll_probe_fit_flavour_ZllCalibrationTaggerRawTruth`.

The maintained source threshold choices are exact stored edges already used
in the analysis settings: CvsLight 0.90 and raw GN2 3.5. The source results are
in `SOURCE_COMPOSITION.csv`, `TRUTH_SF_COMPARISON.csv`, and
`DISCRIMINATOR_SOURCE_SCAN.csv`.
