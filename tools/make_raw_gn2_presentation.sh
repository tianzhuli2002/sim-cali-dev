#!/usr/bin/env bash


# Thin presentation-facing wrapper around the maintained raw-GN2 diagnostics.
# It deliberately does not duplicate ROOT projection or plotting logic.

REPO="${REPO:-/home/leet/FF/sim_cali_test}"
TTBAR_POST="${TTBAR_POST:-/data/leet/FFTutorial/sim_cali_postprocess_5_9}"
ZLL_POST="${ZLL_POST:-/data/leet/FFTutorial/sim_cali_postprocess_16_9}"
OUT="${OUT:-$REPO/Postprocess/diagnostics_output/fullstat_run3/raw_gn2_presentation}"

cd "$REPO"
set +e
set +u
source Fit/setup.sh
setup_status=$?
if (( setup_status != 0 )); then exit "$setup_status"; fi
set -euo pipefail

export PYTHONPATH="$REPO:$REPO/Postprocess:$REPO/Fit/src:${PYTHONPATH:-}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib}"

mkdir -p "$OUT/ttbar" "$OUT/zll"

echo "=== ttbar W-probe raw-GN2 (cut = 6) ==="
python3 Postprocess/diagnostics/fullstat_charm_study.py \
  --ttbar-nominal "$TTBAR_POST/all/ttbar_nonallhad_run3.root" \
  --ttbar-alternative "$TTBAR_POST/all/ttbar_nonallhad_Herwig_run3.root" \
  --ttbar-data "$TTBAR_POST/all/data_run3.root" \
  --ttbar-background "$TTBAR_POST/all/W_jets_Sherpa_run3.root" \
  --ttbar-background "$TTBAR_POST/all/diboson_run3.root" \
  --ttbar-background "$TTBAR_POST/all/single_top_run3.root" \
  --output "$OUT/ttbar" \
  --section raw_gn2_presentation




echo "=== Z->ll PCBT65 raw-GN2 (cut = 3.5) ==="
python3 - "$ZLL_POST" "$OUT/zll" <<'PY'
from pathlib import Path
import sys

from diagnostics.fullstat_charm_study import build_zll_raw65_diagnostics

post = Path(sys.argv[1])
output = Path(sys.argv[2])

backgrounds = tuple(
    post / "all" / name
    for name in (
        "Zll_VBS_run3.root",
        "Zll_W_jets_Sherpa_run3.root",
        "Zll_ttbar_run3.root",
        "Zll_ZZ_run3.root",
        "Zll_WZ_run3.root",
        "Zll_single_top_run3.root",
    )
    if (post / "all" / name).is_file()
)

report = build_zll_raw65_diagnostics(
    post / "all/Zll_Z_jets_Sherpa_run3.root",
    post / "all/Zll_Z_jets_MadGraph_run3.root",
    output,
    data=post / "all/Zll_data_run3.root",
    backgrounds=backgrounds,
    physical_taggers=("GN2v01", "GN2Flip"),
)
print(report)
PY

echo
echo "Presentation products:"
echo "  ttbar: $OUT/ttbar/raw_gn2_wprobe/plots/"
echo "  Zll:   $OUT/zll/zll_raw65/"
find "$OUT" -type f \
  \( -name '*.png' -o -name '*.pdf' -o -name '*.csv' -o -name '*.json' \) \
  -print | sort
