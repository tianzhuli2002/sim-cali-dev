#!/usr/bin/env bash
set -euo pipefail

COMMAND_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
FIT_DIR="$(cd -- "$COMMAND_DIR/../../.." && pwd -P)"
SETTINGS="$FIT_DIR/reference/current/settings/tt_sh_bnf3.ini"
OUTPUT_ROOT="/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/tt_sh_bnf3/trex"
JOB="SIM_CAL_GN2v01_PCBT_HyPER_tt_sh_bnf3"
GENERATED_CONFIG="$OUTPUT_ROOT/configs/config_${JOB}.config"
SPLIT_CONFIG="$OUTPUT_ROOT/configs/config_${JOB}_C2_SPLIT.config"
AUDIT="$OUTPUT_ROOT/configs/config_${JOB}_C2_SPLIT.audit.csv"
OUTPUT_DIR="$OUTPUT_ROOT/$JOB"
RESULT="$OUTPUT_DIR/Fits/$JOB.root"
SPLITTER="$FIT_DIR/2026-10-16-corrected-sherpa-closure/tools/split_corrected_sherpa_config.py"

for tool in genconfig plotsf python; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    echo "ERROR: $tool is unavailable; run 'source setup.sh' from Fit/ first." >&2
    exit 127
  fi
done

for path in "$GENERATED_CONFIG" "$SPLIT_CONFIG" "$AUDIT" "$OUTPUT_DIR/Histograms" "$OUTPUT_DIR/RooStats" "$RESULT"; do
  if [[ -e "$path" ]]; then
    echo "ERROR: refusing to overwrite existing corrected-Sherpa output: $path" >&2
    exit 1
  fi
done

genconfig --settings_file "$SETTINGS"
[[ -s "$GENERATED_CONFIG" ]] || { echo "ERROR: generated config missing: $GENERATED_CONFIG" >&2; exit 1; }
python "$SPLITTER" "$GENERATED_CONFIG" "$SPLIT_CONFIG" \
  --job-name "$JOB" \
  --output-dir "$OUTPUT_ROOT" \
  --audit "$AUDIT"

mkdir -p "$OUTPUT_DIR"
cd "$OUTPUT_DIR"
"$FIT_DIR/trex-fit.sh" "$SPLIT_CONFIG" h
python -m root_tools.trex_pseudodata \
  --histograms-dir "$OUTPUT_DIR/Histograms" \
  --config "$SPLIT_CONFIG" \
  --mode round
"$FIT_DIR/trex-fit.sh" "$SPLIT_CONFIG" w
python -m root_tools.trex_pseudodata \
  --validate-only \
  --validate-xml "$OUTPUT_DIR/RooStats" \
  --xml-base-dir "$FIT_DIR" \
  --workspace "$OUTPUT_DIR/RooStats/${JOB}_combined_${JOB}_model.root"
"$FIT_DIR/trex-fit.sh" "$SPLIT_CONFIG" f
plotsf --settings_file "$SETTINGS"

[[ -s "$RESULT" ]] || { echo "ERROR: expected fit result is missing: $RESULT" >&2; exit 1; }
echo "Corrected Sherpa fit and plots complete: $RESULT"
