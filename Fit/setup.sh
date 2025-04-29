setupATLAS
asetup StatAnalysis,0.4,latest
#asetup StatAnalysis,0.4.0
#asetup StatAnalysis,0.3,latest

lsetup "python 3.9.18-x86_64-el9"
git submodule update --init --recursive

if [ ! -d ".venv" ]; then
    echo "setting up virtual environment and activating it"
    python3 -m venv .venv && source .venv/bin/activate
    pip install -r requirements
else
    echo "virtual environment already set, activating it"
    source .venv/bin/activate
fi

