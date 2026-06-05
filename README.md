# Running the simultaneous calibration

This repository contains all the necessary code to create the simultaneous calibration histograms using FastFrames, and derive the GN2 scale factors by fitting MC to data with TRexFitter.

This code was run using the UChicago ATLAS Facilities, so slight changes might be necessary to run it somewhere else, e.g. on lxplus.

## Building the custom frame

This repository is a custom FastFrames class, it should be located at the same level as the FastFrames code. 

```
mkdir SimCalibFrame
```

Inside the main directory, create the build and install directories.

```
mkdir build install
```

You can now clone the repository

```
git clone ssh://git@gitlab.cern.ch:7999/dbaronmo/myanalysis-fastframes.git
```

Now you need to compile the code. For the cmake step, you need to tell the code where you want to install the library, so that ROOT can find it during run time and also where you installed `FastFrames`.

```
cd build
cmake -DCMAKE_PREFIX_PATH=~/Path/to/your/fastframes/install -DCMAKE_INSTALL_PREFIX=../install ../
```

Now, compile and install the code:
```
make
make install
```

Finally, you need to export `LD_LIBRARY_PATH` to tell ROOT where to look for the library by running:
```
source setup.sh
```

## Creating the histograms

To merge empty files and remove them using FastFrames, go to your FastFrames directory and run (only run this command once):
```
python3 python/merge_empty_grid_files.py --root_files_folder <path to the folder with ROOT files>
```

Create your metadata files using:
```
python3 python/produce_metadata_files.py --root_files_folder <path_to_root_files_folder> --output_path <path_to_output_folder>
```

Before creating your histograms, make sure you have the correct paths in `SimCalibFrame/FastFramesConfig/sim_calib_config.yml`.

In particular, set `output_path_histograms` to `/your/histograms/path/all` and create an `all` and a `splitByPt` directories in `/your/histogram/path`:
```
cd /your/histogram/path
mkdir all splitByPt
```

You can now submit your histograms jobs in `FastFrames/python` using a command similar to:
```
python3 batch_submit.py --config /path/to/batch_submit.yml
```
The details on how to write your batch submission config can be found in the [FastFrames documentation](https://atlas-project-topreconstruction.web.cern.ch/fastframesdocumentation/latest/documentation/distributed_computing/).

If the jobs are held because of a lack of memory, split them using the `split_n_jobs` argument, then merge the resulting files.

## Postprocessing the histograms

In `SimCalibFrame/Fit/settings.ini`, set the `input_dir` parameter to `/your/histograms/path/all`.

Then, go to the `SimCalibFrame/Postprocess` directory and setup the environment you need by running:
``` bash
setupATLAS
asetup StatAnalysis <latest version>
```

You can then merge your histograms ROOT files into a single file per physics process by running:
```
python3 runPostprocessing.py --jobs 1
```
, it will create a HTCondor job for every file to be created.

To create the histograms TRexFitter uses in the fit, you need to split the SV mass (and average SV mass histograms) by pT range. If you want to modify the pT bins, change the values in `PostProcess/PostprocessingCpp/RunPtSplit.cpp`, else just run 
```
python3 runPostprocessing.py --jobs 4-true
```

Read the `Postprocessing/README.md` for further information about this section.

## Fitting

The next step is to derive the scale factors with the simultaneous fit. There are three main configuration available: Asimov fit, alternative MC fit, data fit. Read the `Fit/README.md` for more information about this section.

### Setup

This setup was experimented on Chicago, slight changes might be necessary in other platforms.

Go to your `Fit` directory, and run:
```bash
source setup.sh
pip install -e .
```

### Asimov fit 

To run the Asimov fit, i.e. fitting Pythia ttbar + backgrounds to itself, set the `fitAsimov` parameter in your `Fit/settings.ini` file to `true`. You should also ensure that every `fix_<parameter>` variable is set to false and that all the paths are set as you want them.

You can then create the TRexFitter configuration file by running:
```
genconfig --settings_file settings.ini 
```

To be in the right environment to run TRexFitter, open a new terminal, go to your `Fit` repository, and run: 
```
source setup_trex.sh
```

You can then create the histograms, the workspace and run the fit to derive the SFs:
```
trex-fitter hwf <yourTRexFitterConfig>
```

### Alternative MC fit

To run the alternative MC fit, i.e. fit Pythia ttbar + backgrounds to Herwig ttbar + backgrounds, set the `fitHerwig` parameter to `true`.

You can then create the TRexFitter configuration file by running:
```
genconfig --settings_file settings.ini 
```

To be in the right environment to run TRexFitter, open a new terminal, go to your `Fit` repository, and run: 
```
source setup_trex.sh
```

Create the TRexFitter histograms:
```
trex-fitter h <yourTRexFitterConfig>
```

To have the Herwig histograms behave like pseudodata (integer number of events, Poissonian uncertainty), run `Fit/trexHist_altMCToData.sh` from your `Fit` directory:
```bash
bash trexHist_altMCToData.sh
```

You can now create the workspace and derive the SFs in the fit:
```
trex-fitter wf <yourTRexFitterConfig>
```

### Data fit

To run the MC to data fit, set the `fitAsimov` and `fitHerwig` parameters in your `Fit/settings.ini` file to `false`.

You can then create the TRexFitter configuration file by running:
```
genconfig --settings_file settings.ini 
```

To be in the right environment to run TRexFitter, open a new terminal, go to your `Fit` repository, and run: 
```
source setup_trex.sh
```

You can then create the histograms, the workspace and run the fit to derive the SFs:
```
trex-fitter hwf <yourTRexFitterConfig>
```