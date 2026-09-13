#!/usr/bin/env bash
set -euo pipefail

REPO=${REPO:-/home/leet/FF/sim_cali_test}
POSTPROCESS_CONFIG=${POSTPROCESS_CONFIG:-$REPO/Postprocess/configs/postprocess.yml}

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
echo "=== 4/4 presentation-facing copies/summary ==="
python3 Postprocess/diagnostics/presentation_update_plots.py \
  --postprocess-config "$POSTPROCESS_CONFIG" \
  --output-dir "$PRESENTATION_DIR"

cat <<EOF

Core presentation plots:
  $PRESENTATION_DIR/01_w_antitag_purity_vs_retention.png
  $PRESENTATION_DIR/02_wprobe_d1c_100x90.png
  $PRESENTATION_DIR/03_zll_c_vs_light_GN2Flip90to85.png

EOF

# Fit closure is deliberately opt-in because the scientifically meaningful
# baseline/current settings depend on the presentation question. Set both:
#
#   BASELINE_SETTINGS=Fit/... CURRENT_SETTINGS=Fit/... \
#     tools/make_presentation_update_plots.sh
#
# Existing fit results are reused by default. Set RUN_FITS=1 only when you
# intentionally want to rerun the alt-MC closure fits.

if [[ -n "${BASELINE_SETTINGS:-}" || -n "${CURRENT_SETTINGS:-}" ]]; then
  if [[ -z "${BASELINE_SETTINGS:-}" || -z "${CURRENT_SETTINGS:-}" ]]; then
    echo "ERROR: set both BASELINE_SETTINGS and CURRENT_SETTINGS, or neither." >&2
    exit 2
  fi

  BASELINE_ABS=$(python3 -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$BASELINE_SETTINGS")
  CURRENT_ABS=$(python3 -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$CURRENT_SETTINGS")

  if [[ ! -f "$BASELINE_ABS" || ! -f "$CURRENT_ABS" ]]; then
    echo "ERROR: baseline/current Fit settings file is missing." >&2
    echo "  baseline: $BASELINE_ABS" >&2
    echo "  current:  $CURRENT_ABS" >&2
    exit 2
  fi

  echo
  echo "=== Optional Fit closure presentation products ==="
  cd "$REPO/Fit"
  # shellcheck disable=SC1091
  source setup.sh

  if [[ "${RUN_FITS:-0}" == "1" ]]; then
    echo "Rerunning closure fits because RUN_FITS=1"
    genconfigalt --settings "$BASELINE_ABS" --fit-plot
    genconfigalt --settings "$CURRENT_ABS" --fit-plot
  else
    echo "Reusing existing Fit/TREx results (RUN_FITS != 1)."
  fi

  mkdir -p "$PRESENTATION_DIR/04_sf_closure" "$PRESENTATION_DIR/05_nf_truth"

  plotsfcompare \
    --settings "$BASELINE_ABS,$CURRENT_ABS" \
    --labels "Baseline,Current" \
    --comparison truth \
    --formats png \
    --output-dir "$PRESENTATION_DIR/04_sf_closure"

  plotnftruth \
    --settings "$CURRENT_ABS" \
    --formats png \
    --plot-types overview,comparison \
    --output-dir "$PRESENTATION_DIR/05_nf_truth"

  echo
  echo "Fit presentation products:"
  echo "  $PRESENTATION_DIR/04_sf_closure"
  echo "  $PRESENTATION_DIR/05_nf_truth"
fi
