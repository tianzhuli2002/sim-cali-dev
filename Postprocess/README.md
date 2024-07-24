## Postprocess

This directory contains a set of scripts (C++ or Python) used to process the outputs from FastFrames.

### Scripts 

- `Postprocessing.cpp` : This script contains the tools to:
    - Calculate the flavour fractions for a sample.
    - Split the SV_mass histogramas by pT of the jets.
    -- How to run: `root Postprocessing.cpp`.
- `mergeFiles.py`: This script merges the outputs from different years into a single file per physics process.
    -- How to run: modify the input parameters in the main function and do: `python mergeFiles.py`.