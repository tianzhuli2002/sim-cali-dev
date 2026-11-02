#!/usr/bin/env bash
set -euo pipefail

FIT_DIR="/home/leet/FF/sim_cali_test/Fit"
FINAL="$FIT_DIR/final_model"
cd "$FIT_DIR"
command -v genconfig >/dev/null || { echo "Run source setup.sh from Fit first." >&2; exit 2; }

generate_and_compare() {
    local model="$1" topology="$2" job="$3"
    local settings="$FINAL/settings/$topology/$model.ini"
    local frozen_config="$FINAL/configs/$topology/$model.config"
    local frozen_resolved="$FINAL/resolved/$topology/$model.yaml"
    [[ -s "$settings" && -s "$frozen_config" && -s "$frozen_resolved" ]] || {
        echo "Missing tracked settings/config/resolved snapshot for $model" >&2; return 2;
    }
    local original_output
    original_output="$(awk '
        /^\[paths\][[:space:]]*$/ { in_paths=1; next }
        /^\[/ { if (in_paths) exit; in_paths=0 }
        in_paths && /^[[:space:]]*output_root[[:space:]]*=/ {
            sub(/^[^=]*=[[:space:]]*/, ""); print; exit
        }
    ' "$settings")"
    [[ -n "$original_output" ]] || { echo "No exact paths.output_root in $settings" >&2; return 2; }
    local temp_root temp_settings temp_config temp_resolved
    temp_root="$(mktemp -d /tmp/final_model_${model}_XXXXXX)"
    temp_settings="$temp_root/$model.ini"
    python3 - "$settings" "$temp_settings" "$temp_root/output" <<'PY'
import configparser, sys
source, destination, output_root = sys.argv[1:]
text = open(source).read()
lines = text.splitlines(keepends=True)
in_paths = False
count = 0
for i, line in enumerate(lines):
    stripped = line.strip()
    if stripped == "[paths]":
        in_paths = True
        continue
    if stripped.startswith("[") and stripped.endswith("]"):
        in_paths = False
    if in_paths and stripped.startswith("output_root") and "=" in line:
        lines[i] = f"output_root = {output_root}\n"
        count += 1
if count != 1:
    raise SystemExit(f"expected one [paths] output_root, found {count}")
open(destination, "w").writelines(lines)
PY
    genconfig --settings "$temp_settings"
    temp_config="$temp_root/output/configs/config_${job}.config"
    temp_resolved="$temp_root/output/configs/config_${job}.resolved.yaml"
    [[ -s "$temp_config" && -s "$temp_resolved" ]] || {
        echo "Config generation did not produce expected outputs for $model" >&2
        rm -rf "$temp_root"; return 1;
    }
    python3 - "$temp_config" "$frozen_config" "$temp_root/output" "$original_output" <<'PY'
from pathlib import Path
import sys
generated, frozen, temporary_root, original_root = map(Path, sys.argv[1:])
actual = generated.read_text().replace(str(temporary_root), str(original_root))
expected = frozen.read_text()
if actual != expected:
    raise SystemExit(f"generated config differs from preserved config: {frozen}")
PY
    python3 - "$temp_resolved" "$frozen_resolved" "$temp_settings" "$settings" "$temp_root/output" "$original_output" "$temp_config" "$frozen_config" <<'PY'
from pathlib import Path
import sys
generated, frozen, temp_settings, settings, temp_root, original_root, temp_config, frozen_config = map(Path, sys.argv[1:])
actual = generated.read_text()
for old, new in ((str(temp_settings), str(settings)), (str(temp_root), str(original_root)), (str(temp_config), str(frozen_config))):
    actual = actual.replace(old, new)
if actual != frozen.read_text():
    raise SystemExit(f"resolved settings differ from preserved snapshot: {frozen}")
PY
    printf 'PASS %s config and resolved snapshot match preserved references\n' "$model"
    rm -rf "$temp_root"
}

generate_and_compare K1_REFERENCE ttbar SIM_CAL_GN2v01_PCBT_HyPER_K1_REFERENCE
generate_and_compare Z3_REFERENCE zll SIM_CAL_GN2v01_PCBT_HyPER_Z3_CvsLight70to65_rawGN2_65
generate_and_compare ZHF1_BC_TRUTH_ORACLE zll SIM_CAL_GN2v01_PCBT_HyPER_ZHF1_bcTruthContribution
