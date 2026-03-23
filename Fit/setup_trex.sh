setupATLAS
asetup StatAnalysis,0.6,latest
# asetup StatAnalysis,0.3,latest
# lsetup "root 6.34.04-x86_64-el9-gcc13-opt" #on chicago for creating config, remove when fitting

#lsetup "python 3.9.18-x86_64-el9" #only on lxplus
# Optional: update submodules only when explicitly requested.
# Running this by default can reset `comb_CDI` to the commit pinned by the parent repo.
if [ "${FIT_UPDATE_SUBMODULES:-0}" = "1" ]; then
    echo "Updating git submodules (FIT_UPDATE_SUBMODULES=1)"
    git submodule update --init --recursive
else
    echo "Skipping git submodule update (set FIT_UPDATE_SUBMODULES=1 to enable)"
fi

if [ ! -d ".venv" ]; then
    echo "setting up virtual environment and activating it"
    python3 -m venv .venv && source .venv/bin/activate
    pip install -r requirements
else
    echo "virtual environment already set, activating it"
    source .venv/bin/activate
fi

