# Initialise ATLASLocalRootBase if setupATLAS/lsetup are not already available.
if ! command -v setupATLAS >/dev/null 2>&1 || ! command -v lsetup >/dev/null 2>&1; then
    ALRB_SETUP="/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh"
    if [ -f "$ALRB_SETUP" ]; then
        source "$ALRB_SETUP"
    else
        echo "ERROR: Cannot find ATLASLocalRootBase setup script: $ALRB_SETUP" >&2
        return 1 2>/dev/null || exit 1
    fi
fi

setupATLAS
asetup StatAnalysis,0.7,latest
lsetup "root 6.34.04-x86_64-el9-gcc13-opt" #on chicago for creating config, remove when fitting

#lsetup "python 3.9.18-x86_64-el9" #only on lxplus
# Optional: update submodules only when explicitly requested.
# Running this by default can reset `comb_CDI` to the commit pinned by the parent repo.
# if [ "${FIT_UPDATE_SUBMODULES:-0}" = "1" ]; then
#     echo "Updating git submodules (FIT_UPDATE_SUBMODULES=1)"
#     git submodule update --init --recursive
# else
#     echo "Skipping git submodule update (set FIT_UPDATE_SUBMODULES=1 to enable)"
# fi

if [ ! -d ".venv" ]; then
    echo "setting up virtual environment and activating it"
    python3 -m venv .venv && source .venv/bin/activate
    pip install -r requirements
else
    echo "virtual environment already set, activating it"
    source .venv/bin/activate
fi

# The Fit tree is sometimes copied between work areas, leaving the venv's
# activation metadata and editable-install .pth pointed at the old checkout.
# Keep command-line tools such as `genconfig` bound to the checkout whose
# setup.sh was sourced.
export VIRTUAL_ENV="$PWD/.venv"
export PATH="$VIRTUAL_ENV/bin:$PATH"
export PYTHONPATH="$PWD/src:${PYTHONPATH:-}"

if [ -f "pyproject.toml" ]; then
    python -m pip install -e . >/dev/null
fi
