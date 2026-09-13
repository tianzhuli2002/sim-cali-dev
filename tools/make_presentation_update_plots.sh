#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$SCRIPT_DIR/.." && pwd)}
POSTPROCESS_CONFIG=${POSTPROCESS_CONFIG:-$REPO/Postprocess/configs/postprocess.yml}

TTBAR_BASELINE_SETTINGS=${TTBAR_BASELINE_SETTINGS:-$REPO/Fit/settings/fullstat_run3/T0.ini}
TTBAR_CURRENT_SETTINGS=${TTBAR_CURRENT_SETTINGS:-$REPO/Fit/settings/fullstat_run3/T5.ini}
ZLL_BASELINE_SETTINGS=${ZLL_BASELINE_SETTINGS:-$REPO/Fit/settings/fullstat_run3/Z0.ini}
ZLL_CURRENT_SETTINGS=${ZLL_CURRENT_SETTINGS:-$REPO/Fit/settings/fullstat_run3/Z4.ini}

cd "$REPO"

if [[ ! -f "$POSTPROCESS_CONFIG" ]]; then
  echo "ERROR: missing Postprocess config: $POSTPROCESS_CONFIG" >&2
  exit 2
fi

OUTPUT_ROOT=$(
  python3 - "$POSTPROCESS_CONFIG" <<'PY'
from pathlib import Path
import sys
import yaml
path = Path(sys.argv[1]).resolve()
payload = yaml.safe_load(path.read_text())
print(Path(payload["output_root"]).expanduser().resolve())
PY
)

PRESENTATION_DIR=${PRESENTATION_DIR:-$OUTPUT_ROOT/diagnostics/presentation_update}

echo "Repository:        $REPO"
echo "Postprocess root:  $OUTPUT_ROOT"
echo "Presentation dir: $PRESENTATION_DIR"

echo
echo "=== 1/4 b-enhanced tables ==="
python3 Postprocess/runDiagnostics.py \
  --config "$POSTPROCESS_CONFIG" \
  b-enh-diagnostics ttbar \
  --tables-only

echo
echo "=== 2/4 ttbar score composition ==="
python3 Postprocess/runDiagnostics.py \
  --config "$POSTPROCESS_CONFIG" \
  probe-score-plots ttbar

echo
echo "=== 3/4 Zll score composition ==="
python3 Postprocess/runDiagnostics.py \
  --config "$POSTPROCESS_CONFIG" \
  probe-score-plots zll

echo
echo "=== 4/4 slide-ready summary products ==="
python3 Postprocess/diagnostics/presentation_update_plots.py \
  --postprocess-config "$POSTPROCESS_CONFIG" \
  --output-dir "$PRESENTATION_DIR"

cat <<EOF

Core presentation plots:
  $PRESENTATION_DIR/01_w_antitag_purity_vs_retention.png
  $PRESENTATION_DIR/02_wprobe_d1c_100x90.png
  $PRESENTATION_DIR/03_zll_c_vs_light_GN2Flip90to85.png

EOF

if [[ "${SKIP_FIT_PLOTS:-0}" == "1" ]]; then
  echo "Skipping Fit closure/NF plots because SKIP_FIT_PLOTS=1"
  exit 0
fi

for settings in \
  "$TTBAR_BASELINE_SETTINGS" "$TTBAR_CURRENT_SETTINGS" \
  "$ZLL_BASELINE_SETTINGS" "$ZLL_CURRENT_SETTINGS"
do
  if [[ ! -f "$settings" ]]; then
    echo "ERROR: missing Fit settings: $settings" >&2
    exit 2
  fi
done

echo
echo "=== Fit closure presentation products ==="
cd "$REPO/Fit"
# shellcheck disable=SC1091
source setup.sh

if [[ "${RUN_FITS:-0}" == "1" ]]; then
  echo "Rerunning T0/T5/Z0/Z4 closure fits because RUN_FITS=1"
  genconfigalt --settings "$TTBAR_BASELINE_SETTINGS" --fit-plot
  genconfigalt --settings "$TTBAR_CURRENT_SETTINGS" --fit-plot
  genconfigalt --settings "$ZLL_BASELINE_SETTINGS" --fit-plot
  genconfigalt --settings "$ZLL_CURRENT_SETTINGS" --fit-plot
else
  echo "Reusing existing Fit/TREx results (RUN_FITS != 1)."
fi

mkdir -p \
  "$PRESENTATION_DIR/04_ttbar_sf_closure" \
  "$PRESENTATION_DIR/05_zll_sf_closure" \
  "$PRESENTATION_DIR/06_ttbar_nf_truth" \
  "$PRESENTATION_DIR/07_zll_nf_truth"

plotsfcompare \
  --settings "$TTBAR_BASELINE_SETTINGS,$TTBAR_CURRENT_SETTINGS" \
  --labels "T0 baseline,T5 score-split" \
  --comparison truth \
  --flavours b,c \
  --formats png \
  --output-dir "$PRESENTATION_DIR/04_ttbar_sf_closure"

plotsfcompare \
  --settings "$ZLL_BASELINE_SETTINGS,$ZLL_CURRENT_SETTINGS" \
  --labels "Z0 baseline,Z4 c-vs-light split" \
  --comparison truth \
  --flavours l \
  --formats png \
  --output-dir "$PRESENTATION_DIR/05_zll_sf_closure"

plotnftruth \
  --settings "$TTBAR_CURRENT_SETTINGS" \
  --formats png \
  --plot-types overview,comparison \
  --output-dir "$PRESENTATION_DIR/06_ttbar_nf_truth"

plotnftruth \
  --settings "$ZLL_CURRENT_SETTINGS" \
  --formats png \
  --plot-types overview,comparison \
  --output-dir "$PRESENTATION_DIR/07_zll_nf_truth"

cat <<EOF

Fit presentation products:
  $PRESENTATION_DIR/04_ttbar_sf_closure
  $PRESENTATION_DIR/05_zll_sf_closure
  $PRESENTATION_DIR/06_ttbar_nf_truth
  $PRESENTATION_DIR/07_zll_nf_truth

Default comparisons:
  ttbar: T0 -> T5
  Zll:   Z0 -> Z4

Override with TTBAR_BASELINE_SETTINGS, TTBAR_CURRENT_SETTINGS,
ZLL_BASELINE_SETTINGS, ZLL_CURRENT_SETTINGS if you want another comparison.
Use RUN_FITS=1 only when you intentionally want to rerun the closure fits.
EOF
