#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$SCRIPT_DIR/.." && pwd)}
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

payload = yaml.safe_load(Path(sys.argv[1]).read_text())
if not isinstance(payload, dict) or not payload.get("output_root"):
    raise SystemExit(f"No output_root in {sys.argv[1]}")
print(Path(payload["output_root"]).expanduser().resolve())
PY
)

if [[ -n "${OUTPUT_ROOT_OVERRIDE:-}" ]]; then
  OUTPUT_ROOT=$(python3 -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).expanduser().resolve())' "$OUTPUT_ROOT_OVERRIDE")
fi
SUMMARY_DIR=${SUMMARY_DIR:-$OUTPUT_ROOT/diagnostics/update_summary}
W_SCORE=${W_SCORE:-d1c}
W_PAIR=${W_PAIR:-100x90}
ZLL_PARENT=${ZLL_PARENT:-90-85}

summary_args=(
  --postprocess-config "$POSTPROCESS_CONFIG"
  --output-dir "$SUMMARY_DIR"
  --w-score "$W_SCORE"
  --w-pair "$W_PAIR"
  --zll-parent "$ZLL_PARENT"
)
if [[ -n "${OUTPUT_ROOT_OVERRIDE:-}" ]]; then
  summary_args+=(--output-root "$OUTPUT_ROOT")
fi
if [[ "${INCLUDE_ASYMMETRIC:-0}" == "1" ]]; then
  summary_args+=(--include-asymmetric)
fi
if [[ "${NO_SCORE_SCANS:-0}" == "1" ]]; then
  summary_args+=(--no-score-scans)
fi
if [[ "${INCLUDE_ZLL_TERNARY:-0}" == "1" ]]; then
  summary_args+=(--include-zll-ternary)
fi

printf '%s\n' \
  "Repository:       $REPO" \
  "Postprocess root: $OUTPUT_ROOT" \
  "Summary output:   $SUMMARY_DIR" \
  "W score/pair:     $W_SCORE / $W_PAIR" \
  "Zll parent:       $ZLL_PARENT"

if [[ "${REUSE_DIAGNOSTICS:-0}" == "1" ]]; then
  echo
  echo "Reusing existing b-enhanced and probe-score diagnostic products."
else
  echo
  echo "=== b-enhanced selection/composition tables ==="
  python3 Postprocess/runDiagnostics.py \
    b-enh-diagnostics ttbar \
    --config "$POSTPROCESS_CONFIG" \
    --tables-only

  echo
  echo "=== ttbar W-probe score plots ==="
  python3 Postprocess/runDiagnostics.py \
    probe-score-plots ttbar \
    --config "$POSTPROCESS_CONFIG"

  echo
  echo "=== Zll c-vs-light score plots ==="
  python3 Postprocess/runDiagnostics.py \
    probe-score-plots zll \
    --config "$POSTPROCESS_CONFIG"
fi

echo
echo "=== compact update-summary plots ==="
python3 Postprocess/diagnostics/update_summary_plots.py "${summary_args[@]}"

cat <<EOF

Core plots:
  $SUMMARY_DIR/w_antitag_purity_vs_retention.png
  $SUMMARY_DIR/wprobe_score.png
  $SUMMARY_DIR/wprobe_score_scan.png
  $SUMMARY_DIR/zll_c_vs_light.png
  $SUMMARY_DIR/zll_c_vs_light_scan.png
  $SUMMARY_DIR/summary_plot_manifest.json
EOF

if [[ "${MAKE_FIT_PLOTS:-0}" != "1" ]]; then
  exit 0
fi

if [[ ! -f "$REPO/Fit/settings/fullstat_run3/ttbar_base.ini" ]]; then
  echo "ERROR: descriptive full-statistics settings are not present." >&2
  echo "Run: python3 tools/rename_fullstat_settings.py --apply" >&2
  exit 2
fi

# Descriptive settings names are used throughout the presentation interface.
# Their internal [fit] names/output roots remain unchanged, so existing TREx
# results can still be reused.
TTBAR_BASE_SETTINGS=${TTBAR_BASE_SETTINGS:-$REPO/Fit/settings/fullstat_run3/ttbar_base.ini}
TTBAR_UPDATE_SETTINGS=${TTBAR_UPDATE_SETTINGS:-$REPO/Fit/settings/fullstat_run3/ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_100x90.ini}
TTBAR_BASE_LABEL=${TTBAR_BASE_LABEL:-Baseline}
TTBAR_UPDATE_LABEL=${TTBAR_UPDATE_LABEL:-+ factorised one-charm norm + D1c 100x90}
TTBAR_FLAVOURS=${TTBAR_FLAVOURS:-b,c}

ZLL_BASE_SETTINGS=${ZLL_BASE_SETTINGS:-$REPO/Fit/settings/fullstat_run3/zll_base_independent_norms.ini}
ZLL_UPDATE_SETTINGS=${ZLL_UPDATE_SETTINGS:-$REPO/Fit/settings/fullstat_run3/zll_base_independent_norms_plus_c_vs_light_90to85_85to77.ini}
ZLL_BASE_LABEL=${ZLL_BASE_LABEL:-Baseline}
ZLL_UPDATE_LABEL=${ZLL_UPDATE_LABEL:-+ c-vs-light split in 90-85 and 85-77}
ZLL_FLAVOURS=${ZLL_FLAVOURS:-l}

if [[ "${SKIP_TTBAR_FIT_PLOTS:-0}" != "1" ]]; then
  for settings in "$TTBAR_BASE_SETTINGS" "$TTBAR_UPDATE_SETTINGS"; do
    if [[ ! -f "$settings" ]]; then
      echo "ERROR: missing ttbar Fit settings: $settings" >&2
      exit 2
    fi
  done
fi
if [[ "${SKIP_ZLL_FIT_PLOTS:-0}" != "1" ]]; then
  for settings in "$ZLL_BASE_SETTINGS" "$ZLL_UPDATE_SETTINGS"; do
    if [[ ! -f "$settings" ]]; then
      echo "ERROR: missing Zll Fit settings: $settings" >&2
      exit 2
    fi
  done
fi

cd "$REPO/Fit"
# shellcheck disable=SC1091
source setup.sh

if [[ "${RUN_FITS:-0}" == "1" ]]; then
  if [[ "${SKIP_TTBAR_FIT_PLOTS:-0}" != "1" ]]; then
    echo "Rerunning requested ttbar closure fits"
    genconfigalt --settings "$TTBAR_BASE_SETTINGS" --fit-plot
    genconfigalt --settings "$TTBAR_UPDATE_SETTINGS" --fit-plot
  fi
  if [[ "${SKIP_ZLL_FIT_PLOTS:-0}" != "1" ]]; then
    echo "Rerunning requested Zll closure fits"
    genconfigalt --settings "$ZLL_BASE_SETTINGS" --fit-plot
    genconfigalt --settings "$ZLL_UPDATE_SETTINGS" --fit-plot
  fi
fi

if [[ "${SKIP_TTBAR_FIT_PLOTS:-0}" != "1" ]]; then
  mkdir -p "$SUMMARY_DIR/ttbar_sf_closure" "$SUMMARY_DIR/ttbar_nf_truth"
  plotsfcompare \
    --settings "$TTBAR_BASE_SETTINGS,$TTBAR_UPDATE_SETTINGS" \
    --labels "$TTBAR_BASE_LABEL,$TTBAR_UPDATE_LABEL" \
    --comparison truth \
    --flavours "$TTBAR_FLAVOURS" \
    --formats png \
    --output-dir "$SUMMARY_DIR/ttbar_sf_closure"

  plotnftruth \
    --settings "$TTBAR_UPDATE_SETTINGS" \
    --formats png \
    --plot-types overview,comparison \
    --output-dir "$SUMMARY_DIR/ttbar_nf_truth"
fi

if [[ "${SKIP_ZLL_FIT_PLOTS:-0}" != "1" ]]; then
  mkdir -p "$SUMMARY_DIR/zll_sf_closure" "$SUMMARY_DIR/zll_nf_truth"
  plotsfcompare \
    --settings "$ZLL_BASE_SETTINGS,$ZLL_UPDATE_SETTINGS" \
    --labels "$ZLL_BASE_LABEL,$ZLL_UPDATE_LABEL" \
    --comparison truth \
    --flavours "$ZLL_FLAVOURS" \
    --formats png \
    --output-dir "$SUMMARY_DIR/zll_sf_closure"

  plotnftruth \
    --settings "$ZLL_UPDATE_SETTINGS" \
    --formats png \
    --plot-types overview,comparison \
    --output-dir "$SUMMARY_DIR/zll_nf_truth"
fi

cat <<EOF

Optional Fit plot suites:
  $SUMMARY_DIR/ttbar_sf_closure
  $SUMMARY_DIR/ttbar_nf_truth
  $SUMMARY_DIR/zll_sf_closure
  $SUMMARY_DIR/zll_nf_truth

Override *_SETTINGS, *_LABEL and *_FLAVOURS for another comparison.
Use RUN_FITS=1 only when you intentionally want to rerun the closure fits.
EOF
