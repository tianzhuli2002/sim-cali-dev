#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

INI_FILE="settings.ini"

get_ini_value() {
  local section="$1"
  local key="$2"
  python - "$INI_FILE" "$section" "$key" << 'PY'
import sys, configparser
ini_path, section, key = sys.argv[1:4]
cfg = configparser.ConfigParser()
cfg.read(ini_path)
print(cfg.get(section, key, fallback=""))
PY
}

fit_name=$(get_ini_value defaults fit_name)
reco_alg=$(get_ini_value defaults reco_alg)
fit_dir=$(get_ini_value defaults fit_dir)
fitHerwig=$(get_ini_value special fitHerwig)
fitAsimov=$(get_ini_value special fitAsimov)

fitHerwig=$(echo "$fitHerwig" | tr '[:upper:]' '[:lower:]')
fitAsimov=$(echo "$fitAsimov" | tr '[:upper:]' '[:lower:]')

fitSuffix="${reco_alg}_${fit_name}"

if [ "$fitAsimov" = "true" ]; then
  fitSuffix="${fitSuffix}_Asimov"
elif [ "$fitHerwig" = "true" ]; then
  fitSuffix="${fitSuffix}_altMC"
fi

HIST_DIR="${fit_dir}/SIM_CAL_GN2v01_PCBT_${fitSuffix}/Histograms"
SCRIPT="trexHist_altMCToData.py"

echo "---------------------------------------------------"
echo "Using settings from settings.ini"
echo "  fitSuffix = $fitSuffix"
echo "  HIST_DIR  = $HIST_DIR"
echo "---------------------------------------------------"

if [ ! -d "$HIST_DIR" ]; then
  echo "ERROR: Directory does not exist:"
  echo "  $HIST_DIR"
  exit 1
fi

files=( "$HIST_DIR"/SIM_CAL*.root )

if ((${#files[@]}==0)); then
  echo "No SIM_CAL*.root files found in:"
  echo "  $HIST_DIR"
  exit 1
fi

for f in "${files[@]}"; do
  echo ">>> Processing: $f"
  python "$SCRIPT" "$f"
done

echo "Done."