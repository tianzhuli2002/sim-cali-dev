#!/usr/bin/env bash
# Source-level checks: compile the Python sources, run the unit tests and resolve every maintained settings file.
# POSTPROCESS_ROOT: the Postprocess output directory used to resolve the settings (genconfig --dry-run).
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$repo_root"

export PYTHONPATH="$repo_root/Fit/src:$repo_root/Postprocess:$repo_root${PYTHONPATH:+:$PYTHONPATH}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib}"

python3 -m py_compile \
  *.py \
  Postprocess/*.py \
  Postprocess/production/*.py \
  Postprocess/projections/*.py \
  Postprocess/diagnostics/*.py \
  Fit/src/config_tools/*.py \
  Fit/src/plot_tools/*.py \
  Fit/src/root_tools/*.py \
  Fit/src/workflow_tools/*.py \
  tests/test_*.py
python3 -m unittest discover -s tests -p 'test_*.py' -v

cd Fit
find settings/data settings/mc-mc -name '*.ini' | sort | while read -r settings; do
  python3 -m config_tools.generate_config --settings "$settings" --postprocess-root "${POSTPROCESS_ROOT:?set POSTPROCESS_ROOT}" --dry-run
done
