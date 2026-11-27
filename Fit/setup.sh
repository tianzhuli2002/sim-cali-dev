# Initialise ATLASLocalRootBase (asetup below needs it in this shell).
FIT_SETUP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
export ALRB_localConfigDir=$HOME/localConfig
if [ ! -f "${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh" ]; then
    echo "ERROR: Cannot find ATLASLocalRootBase setup script: ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh" >&2
    return 1 2>/dev/null || exit 1
fi
# Setup has no CLI of its own: do not forward the caller's flags.
source ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh -- || return 1 2>/dev/null || exit 1
# Pin the coherent release used by the nominal-pipeline validation.  Failing
# asetup must stop here: continuing would leave a misleading partially
# configured shell with neither ROOT nor TRExFitter available.
asetup StatAnalysis,0.8.0 || return 1 2>/dev/null || exit 1

# Optional: update submodules only when explicitly requested.
# Running this by default can reset `comb_CDI` to the commit pinned by the parent repo.
# if [ "${FIT_UPDATE_SUBMODULES:-0}" = "1" ]; then
#     echo "Updating git submodules (FIT_UPDATE_SUBMODULES=1)"
#     git submodule update --init --recursive
# else
#     echo "Skipping git submodule update (set FIT_UPDATE_SUBMODULES=1 to enable)"
# fi

FIT_PYTHON_VERSION="$(python3 -c 'import sys; print(f"{sys.version_info.major}.{sys.version_info.minor}")')"
FIT_VENV_VERSION=""
if [ -x "$FIT_SETUP_DIR/.venv/bin/python" ]; then
    FIT_VENV_VERSION="$("$FIT_SETUP_DIR/.venv/bin/python" -c 'import sys; print(f"{sys.version_info.major}.{sys.version_info.minor}")' 2>/dev/null || true)"
fi

if [ ! -d "$FIT_SETUP_DIR/.venv" ] || [ "$FIT_VENV_VERSION" != "$FIT_PYTHON_VERSION" ]; then
    echo "setting up virtual environment and activating it"
    python3 -m venv --clear --system-site-packages "$FIT_SETUP_DIR/.venv" || return 1
    source "$FIT_SETUP_DIR/.venv/bin/activate"
    python -m pip install -r "$FIT_SETUP_DIR/requirements" || return 1
else
    echo "virtual environment already set, activating it"
    source "$FIT_SETUP_DIR/.venv/bin/activate"
fi

if ! python -c 'import ROOT' >/dev/null 2>&1; then
    echo "ERROR: Fit environment cannot import the StatAnalysis PyROOT module" >&2
    return 1 2>/dev/null || exit 1
fi

# The Fit tree is sometimes copied between work areas, leaving the venv's
# activation metadata and editable-install .pth pointed at the old checkout.
# Keep command-line tools such as `genconfig` bound to the checkout whose
# setup.sh was sourced.
export VIRTUAL_ENV="$FIT_SETUP_DIR/.venv"
export PATH="$VIRTUAL_ENV/bin:$PATH"
export PYTHONPATH="$FIT_SETUP_DIR/src:$(dirname "$FIT_SETUP_DIR"):${PYTHONPATH:-}"

if [ -f "$FIT_SETUP_DIR/pyproject.toml" ]; then
    python - <<'PY' || return 1
import setuptools
import setuptools.build_meta as backend

if not hasattr(backend, "build_editable"):
    raise RuntimeError(
        "The active setuptools backend does not support editable installs: "
        f"setuptools={setuptools.__version__}, path={setuptools.__file__}"
    )
PY

    # The editable install only provides the console scripts (imports resolve through PYTHONPATH above). Reinstall
    # when this checkout or pyproject.toml changed since the last install, not on every source. Batch workers share
    # this venv: concurrent installs can remove each other's metadata, so installation is serialized.
    FIT_INSTALL_STAMP="$FIT_SETUP_DIR/.venv/.editable-install.stamp"
    FIT_INSTALL_KEY="$FIT_SETUP_DIR $(sha256sum "$FIT_SETUP_DIR/pyproject.toml" | cut -d' ' -f1)"
    if [ ! -x "$VIRTUAL_ENV/bin/genconfig" ] || [ "$(cat "$FIT_INSTALL_STAMP" 2>/dev/null)" != "$FIT_INSTALL_KEY" ]; then
        flock --exclusive "$FIT_SETUP_DIR/.venv/.editable-install.lock" \
            python -m pip install -e "$FIT_SETUP_DIR" --no-build-isolation >/dev/null || return 1
        echo "$FIT_INSTALL_KEY" > "$FIT_INSTALL_STAMP"
    fi
fi

unset FIT_SETUP_DIR FIT_PYTHON_VERSION FIT_VENV_VERSION FIT_INSTALL_STAMP FIT_INSTALL_KEY
