# Example fit settings

Seven fits, each in two versions with the same file name:

- `data/`: fit to Run-3 collision data; flavours not measured by the topology are fixed to the CDI.
- `mc-mc/`: fit to the Asimov pseudo-data of an alternative MC sample; those flavours are fixed to the
  generator truth (alternative/nominal efficiency ratio).

All fits measure GN2v01 PCBT scale factors (GN2Flip in `zll_flip_CDI`) for b, c and light jets in the exclusive
tagged intervals 90-85, 85-77, 77-70, 70-65 and 65-0, in jet pT bins 20-40, 40-60, 60-140 and 140-400 GeV.
That is 60 SFs in a combined fit. The 100-90 interval is not a parameter: its AntiSF follows from probability
conservation separately for each probe population (bLep, W1, W2, Z). All MC-stat gammas are kept
(`mcstat_threshold = 0`), and there are no experimental systematics.

| File | Model | Float | Fixed in `data/` | Fixed in `mc-mc/` |
|---|---|---|---|---|
| `ttbar.ini` | developed ttbar | b, c | l = CDI | l = truth |
| `zll.ini` | developed Z+jets | l | b, c = CDI | b, c = truth |
| `combined.ini` | developed ttbar + Z+jets | b, c, l | none | none |
| `ttbar_CDI.ini` | simple ttbar | b, c | l = CDI | l = truth |
| `zll_CDI.ini` | simple Z+jets, GN2v01 | l | b, c = CDI | b, c = truth |
| `zll_flip_CDI.ini` | simple Z+jets, GN2Flip | b, l | c = 1 | c = 1 |
| `combined_CDI.ini` | simple ttbar + simple Z+jets | b, c, l | none | none |

`zll_flip_CDI` fixes charm to 1 by construction, and there is no GN2Flip CDI to compare with. The Z MC-to-MC truth is
1 (see Sources), so in `mc-mc/` this convention coincides with the truth. With a Z nominal whose efficiencies
differ from the pseudo-data, it would not.

## Models

Developed (`ttbar`, `zll`, `combined`):

- bLep: electron channel, the HyPER leptonic b is the probe, the hadronic b passes WP65 and both HyPER W jets fail
  WP90. SV mass edges are -1000, 0, 2000, 6000 MeV in 90-85, with one bin in 85-77, 77-70 and 70-65. The 100-90
  interval is split in m_lb (0, 60, 100, 150, inf GeV). Rates: `Norm_bLep_b` in 20-60, 60-140 and 140-400 GeV
  (float), `Norm_bLep_c` per pT bin (20 % Gaussian) and `Norm_bLep_l` per pT bin (float).
- W probes: muon channel, ordered HyPER W1/W2 in 10 pT pairs x 36 PCBT pairs. The 65 x 100-90 pairs are split at
  raw D_b = 6. Rates: `Norm_W_lcl`, `Norm_W_lb` and `Norm_W_bl` per pT pair, and global `Norm_W_bb` and `Norm_W_cb`
  (one factor for cb and bc).
- Z: 90-85 to 70-65 are split at CvsLight 0.90, with SV mass edges -1000, 0, 3000, 6000 MeV. 65-0 uses the HIER3
  children (raw D_b >= 3.5; raw D_b < 3.5 x CvsLight high/low), and 100-90 is one bin. Rates are `Norm_Zll_{b,c,l}`
  per pT bin. The nominal uses Sherpa conditional shapes with MadGraph+Py8 flavour x pT x PCBT yields.
- `[bottom_subinterval]` sets the bottom D_b response inside 65-0. The bLep 65-0 regions become three D_b children
  (< 3.5, 3.5-6, >= 6). Their bottom fractions are `RbZ_p` and `RbW_p`. `RbW_p` moves the W 65 x 100-90 bottom
  templates (dW = 1), and in `combined` `RbZ_p` moves the Z HIER3 bottom templates through `dZ_p` (5 % Gaussian). The
  free tilt `Tmlb_lt_p` acts on the light bLep 100-90 m_lb templates.

`ttbar.ini` is the ttbar part of `combined.ini`, with the light SFs fixed. It keeps the bottom response without the
Z term, so `RbZ_p` is only the bLep D_b < 3.5 fraction. `zll.ini` is the Z part of `combined.ini`, without the
bottom response. `RbZ_p` can only be measured in bLep, and with b fixed externally the Z HIER3 bottom templates keep
their nominal D_b fractions.

Simple (`_CDI`):

- `ttbar_CDI`: the same bLep and W-probe selections, native SV mass bins in every tagged bLep region, and the m_lb
  and raw-D_b splits. No bottom response, no tilt, and no W bb or cb rates. `Norm_bLep_b` floats in the four pT bins,
  and `Norm_bLep_c` is fixed to 1.
- `zll_CDI`, `zll_flip_CDI`: the ordinary Z selection. One region per PCBT interval and pT bin has three SV-mass
  bins (`[zll] sv_mass_edges = -1000, 0, 2000, 6000` in MeV: no SV, 0–2 GeV, 2–6 GeV), with no CvsLight, HIER3 or D_b
  children. There are 12 independent `Norm_Zll_{b,c,l}` rates.
- `combined_CDI`: `ttbar_CDI` x `zll_CDI` with the 60 SFs shared and floating.

## Sources

All files read `/data/leet/FF/sim_cali_inputs/sim_cali_master_v1/splitByPt`.

| | ttbar nominal -> pseudo-data | Z nominal -> pseudo-data |
|---|---|---|
| `data/*` | Powheg+Py8 -> data | Sherpa shapes x MadGraph+Py8 yields -> data |
| `mc-mc/ttbar*` | Powheg+Py8 -> Powheg+Herwig7 | |
| `mc-mc/zll*` | | Sherpa shapes x MadGraph+Py8 yields -> MadGraph+Py8 |
| `mc-mc/combined*` | Powheg+Py8 -> Powheg+Py8 | Sherpa shapes x MadGraph+Py8 yields -> MadGraph+Py8 |

The Z MC-to-MC fits differ from the Z nominal only in the conditional shapes inside each flavour x pT x PCBT parent,
so their truth SFs are 1. The combined MC-to-MC fits therefore have one truth (1) for every probe population; a
shared SF has no single truth when the ttbar and Z populations have different generator ratios. The ttbar fits
compare Powheg+Py8 with Powheg+Herwig7 and have a direct truth. Each developed fit and its `_CDI` counterpart use
the same sources.

## Commands

```bash
cd Fit && source setup.sh
genconfig --settings settings/data/combined.ini --explain    # resolved model and sources, reads no ROOT input
genconfig --settings settings/data/combined.ini              # checks the inputs and writes the TREx config
python -m native_fit.run --settings settings/data/combined.ini
genconfig --settings settings/mc-mc/zll_CDI.ini --fit-plot
```

Use `native_fit.run` for the developed combined likelihood, where conventional TREx minimisation has stalled.
It builds the TREx workspace, prepares pseudo-data for `alt_mc` and uses a RooFit refit with profiled covariance.
The simple direct Z reference runs with the conventional TREx route. Each example writes to
`Fit/trex-output-sim/<data|mc-mc>/<name>/`. Generation refuses to replace an existing workspace or fit result.

## Limitations

- Run 3 only. The Run-2 inputs and FastFrames configurations are kept, but these models were not run on Run 2.
- The Z Sherpa, MadGraph and background HIER3 65-0 children in `sim_cali_master_v1` come from an earlier joint pass
  whose `*_JOINT65.root` templates are lost. `FastFramesConfig/ZllCalibration.yml` books the joint parent
  `ZllCalibrationGN2NominalPtJointTruth` for every MC sample. To rebuild the children, run FastFrames on the Z MC
  samples, then `merge zll`, then add the merged files to `projections.zll.joint_hier3.parent_files` in
  `Postprocess/configs/postprocess.yml` and run `make-inputs zll`. The simple Z fits do not use these children.
- A Sherpa SL + fixed Powheg+Py8 dilepton ttbar nominal (`ttbar_nonallhad_SherpaSL_PPy8DL`) has a truth only for the
  proven inclusive/dilepton pair of `mc_generators_16_10` (`sample_naming.EXACT_SUBSET_PROOF_FILES`). On
  `sim_cali_master_v1` the inclusive Powheg+Py8 is the 2023 electron-trigger-fixed production. The truth code then
  refuses, and such a fit is fit-only.
