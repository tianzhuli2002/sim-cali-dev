#!/usr/bin/env bash
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$repo_root"

export PYTHONPATH="$repo_root/Fit/src:$repo_root/Postprocess:$repo_root${PYTHONPATH:+:$PYTHONPATH}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib}"

python3 -m py_compile \
  Postprocess/*.py \
  Postprocess/diagnostics/*.py \
  Fit/src/config_tools/*.py \
  Fit/src/plot_tools/*.py \
  Fit/src/workflow_tools/*.py \
  tests/test_*.py
python3 -m unittest discover -s tests -p 'test_*.py' -v

find Fit/settings/data Fit/settings/mc-mc -name '*.ini' | sort | while read -r settings; do
  python3 -m config_tools.generate_config --settings "$settings" --dry-run
done
