# T0–T5 full-stat tag-side source scan checkpoint

## Exact command

From `/home/leet/FF/sim_cali_test`:

```bash
source Postprocess/hadd_setup.sh
PYTHONPATH=.:Postprocess:Fit/src:${PYTHONPATH:-} PYTHONDONTWRITEBYTECODE=1 \
python3 Postprocess/diagnostics/muon_tag_side_2_10/scan_tag_side.py \
  --sherpa /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Sherpa_run3.root \
  --pp /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_run3.root \
  --ph /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Herwig_run3.root \
  --output Postprocess/diagnostics/muon_tag_side_2_10
```

## Inputs and frozen choices

The three exact signal files passed all eight parent/schema checks and the
full-stat 85/77 equivalence gate. The scanner settings remain the existing
T0–T5 definitions and exhaustive shells in `scan_tag_side.py`; pT, PCBT, truth
flavour, working-point definitions and invalid-rank treatment are unchanged.

## Expected output and pass criteria

Write the ten full-stat `TAG_SELECTION_*.csv` tables at the campaign root and
an `UNRESOLVED` decision stub. Require all three generators, finite source
metrics, exact SumW/SumW2 closure for both exhaustive shells, and exact
reconstruction marginals before interpreting selection effects.

## Failure criteria

Stop selection interpretation on any missing parent/input, invalid sparse
cell, unrecognised category, non-finite result, failed SumW/SumW2 shell
closure, or failed pT/reconstruction closure. Do not infer a selection from
pilot occupancy and do not launch backgrounds/data from this scan.
