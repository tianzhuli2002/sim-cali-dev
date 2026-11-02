#!/usr/bin/env bash
set -euo pipefail

FIT_DIR="/home/leet/FF/sim_cali_test/Fit"
FINAL="$FIT_DIR/final_model"

usage() { echo "Usage: $0 ttbar|zll MODEL [--output-root NEW_EMPTY_PATH]" >&2; exit 2; }
[[ $# -ge 2 ]] || usage
topology="$1"; model="$2"; shift 2
output_override=""
if [[ $# -gt 0 ]]; then
    [[ $# -eq 2 && "$1" == "--output-root" ]] || usage
    output_override="$2"
fi

case "$topology/$model" in
    ttbar/K1_REFERENCE)
        job="SIM_CAL_GN2v01_PCBT_HyPER_K1_REFERENCE"
        ;;
    ttbar/TTBAR_REFERENCE)
        [[ -s "$FINAL/settings/ttbar/TTBAR_REFERENCE.ini" ]] || {
            echo "TTBAR_REFERENCE is not frozen; see final_model/PHYSICS_STATUS.md." >&2; exit 3;
        }
        job="SIM_CAL_GN2v01_PCBT_HyPER_TTBAR_REFERENCE"
        ;;
    zll/Z3_REFERENCE)
        job="SIM_CAL_GN2v01_PCBT_HyPER_Z3_CvsLight70to65_rawGN2_65"
        ;;
    zll/ZLL_REFERENCE)
        [[ -s "$FINAL/settings/zll/ZLL_REFERENCE.ini" ]] || {
            echo "ZLL_REFERENCE is not frozen; see final_model/PHYSICS_STATUS.md." >&2; exit 3;
        }
        job="SIM_CAL_GN2v01_PCBT_HyPER_ZLL_REFERENCE"
        ;;
    *) echo "Unknown or unsupported model: $topology/$model" >&2; usage ;;
esac

[[ -n "${VIRTUAL_ENV:-}" && -x "$(command -v genconfig || true)" ]] || {
    echo "Run 'cd $FIT_DIR && source setup.sh' first." >&2; exit 2;
}
settings="$FINAL/settings/$topology/$model.ini"
frozen_config="$FINAL/configs/$topology/$model.config"
[[ -s "$settings" ]] || { echo "Missing settings: $settings" >&2; exit 2; }

read_output_root() {
    awk '
        /^\[paths\][[:space:]]*$/ { in_paths=1; next }
        /^\[/ { if (in_paths) exit; in_paths=0 }
        in_paths && /^[[:space:]]*output_root[[:space:]]*=/ {
            sub(/^[^=]*=[[:space:]]*/, ""); print; exit
        }
    ' "$1"
}

temp_root=""
if [[ -n "$output_override" ]]; then
    output_root="$output_override"
    [[ ! -e "$output_root" ]] || { echo "Refusing existing output path: $output_root" >&2; exit 4; }
    temp_root="$(mktemp -d /tmp/final_model_fit_${model}_XXXXXX)"
    temp_settings="$temp_root/$model.ini"
    python3 - "$settings" "$temp_settings" "$output_root" <<'PY'
import sys
source, destination, output_root = sys.argv[1:]
lines = open(source).read().splitlines(keepends=True)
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
    config="$output_root/configs/config_${job}.config"
else
    output_root="$(read_output_root "$settings")"
    config="$frozen_config"
    [[ -s "$config" ]] || { echo "Missing frozen generated config: $config" >&2; exit 2; }
    fit_root="$output_root/$job/Fits/$job.root"
    [[ ! -s "$fit_root" ]] || {
        echo "Refusing to overwrite existing fit ROOT: $fit_root" >&2
        echo "Pass --output-root with a new empty path to reproduce safely." >&2
        exit 4
    }
    if [[ -d "$output_root" && -n "$(find "$output_root" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
        echo "Refusing non-empty output directory: $output_root" >&2
        echo "Pass --output-root with a new empty path to reproduce safely." >&2
        exit 4
    fi
fi

fit_root="$output_root/$job/Fits/$job.root"
summary="$FINAL/results/FIT_SUMMARY.csv"
plot_path="$FINAL/plots/$topology"
echo "Settings: $settings"
echo "Generated config: $config"
echo "Output root: $output_root"
echo "Fit ROOT: $fit_root"
echo "Summary table: $summary"
echo "Plot path: $plot_path"
[[ -s "$config" ]] || { echo "Missing generated config: $config" >&2; exit 2; }
mkdir -p "$output_root"
(
    cd "$output_root"
    "$FIT_DIR/trex-fit.sh" "$config" hwf
)
[[ -s "$fit_root" ]] || { echo "TREx completed without the expected fit ROOT: $fit_root" >&2; exit 5; }
[[ -z "$temp_root" ]] || rm -rf "$temp_root"
echo "PASS fit output exists: $fit_root"
