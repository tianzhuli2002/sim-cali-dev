## Postprocess

This directory contains a set of scripts (C++ and Python) used to process the outputs from FastFrames. There is a master script (`runPostprocessing.py`) that allows to execute the different jobs in sequence or standalone.

## Beforehand

Please make sure to have the following structure for the directories containing the histograms:

```
yourFavDirectory
|-- all
|-- splitByPt
```

### Project structure

As mentioned above, we organised this project into three pieces:
- `runPostprocessing.py` is the master script that controls the execution of jobs.
- `PostprocessingCpp` is where all the jobs defined in C++ are located.
- `PostprocessingPython` is where all the jobs defined in Python are located.

### Project usage

Running 

```
python3 runPostprocessing.py --help
```

will give you the following description:

```
usage: runPostprocessing.py [-h] [--jobs JOBS | --print-jobs]

options:
  -h, --help    show this help message and exit
  --jobs JOBS   A list of comma separated numbers representing the jobs to be run. If a jobs needs parameters pass them with a hyphen after the job
                number. Like 1,2-true-abc,3-false .
  --print-jobs  Input file
```

If you pass the `--print-jobs` flag the script will give you a list of available jobs:

```
python3 runPostprocessing.py --print-jobs

The list of possible jobs to run are:
1. Merge output files.
2. Produce the flavour fractions histograms.
3. Split output files in pT bins. Parameters: CreateNewFiles->True/False
4. Produce the plots showing SV mass split by flavour for final selection.
5. Make plots (using TRexFitter) with the settings defined under PostprocessingPython/Plotter.
6. Check the outputs from condor jobs to see which samples are missing from the results directory. Parameters: Path to the .root results
```

it will also warn you about which jobs need input parameters. To run certain jobs from the list just pass the jobs numbers separated by commas:

```
python3 runPostprocessing.py --jobs 1,2
```

when parameters are need you should pass them separated by hyphens (`-`) to the job number, like:


```
python3 runPostprocessing.py --jobs 1,2,3-true,4-/your/fav/path
```

- `Postprocessing.cpp` : This script contains the tools to:
    - Calculate the flavour fractions for a sample.
    - Split the SV_mass histogramas by pT of the jets.
    -- How to run: `root Postprocessing.cpp`.
- `mergeFiles.py`: This script merges the outputs from different years into a single file per physics process.
    -- How to run: modify the input parameters in the main function and do: `python mergeFiles.py`.

### Brief job description

1. Merge the output files into campaings/runs/physics process. For instance, this job combines data_2015, data_2016, data_2017 and data_2018 into data_run2.
2. Produce a root file containing a histogram with the flavour fractions for each jet in the ttbar topology.
3. After file merging, go to the samples that are used in the fit and split the SV mass histograms by pT ranges.
4. Produce plots of the fitting observables (SV mass and average SV mass) split by jet flavour.
5. Make plots for the regions and variables defined under PostprocessingPython/Plotter.
6. Check the outputs in the results directory and compare this list with the samples defined in the FastFrames configuration. Returns a list of the .root samples missing.


--- 
### NOTE

All the jobs can be internally changed in their corresponding scripts, but be careful when doing this. You can expose more parameters to the jobs as well by modifying both the individual job scripts and the master executing script.

---