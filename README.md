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

Before creating your histograms, choose the maintained topology configuration:
`FastFramesConfig/TtbarSingleLeptonCalibration.yml` for ttbar or
`FastFramesConfig/ZllCalibration.yml` for Zll. Input and output paths belong in
the FastFrames/batch configuration used for the campaign; the checked-in YAML
defines the physics regions and compact parents.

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

Set `SIM_CALI_POSTPROCESS_ROOT` to the Postprocess output root, then initialise
the ATLAS/ROOT environment. The maintained interface is explicit about the
topology and operation:

```
python3 Postprocess/runPostprocessing.py merge ttbar
python3 Postprocess/runPostprocessing.py make-inputs ttbar
python3 Postprocess/runPostprocessing.py check ttbar --stage inputs
```

Use `zll` in place of `ttbar` for the Zll chain. `make-inputs` projects the
compact FastFrames parents into exact fit-ready `splitByPt` histograms and
performs the closure checks. See `Postprocess/README.md` for resume, atomic
publication, and diagnostic commands.

## Fitting

The maintained settings are the nine `Fit/settings_*.ini` files. From `Fit/`,
initialise the environment and read `Fit/README.md` for the complete model and
alternative-MC/data workflows:

```bash
source setup.sh
genconfig --settings settings_ttbar_sl.ini
```

### Fit modes

The fit target is selected explicitly in each maintained settings file (`data`,
an alternative-MC closure, or an Asimov target).

The generated configuration is run with the shared ATLAS/ROOT environment:

```bash
trex-fitter h <generated.config>  # histogram/readiness preflight
trex-fitter w <generated.config>  # workspace
trex-fitter f <generated.config>  # fit
```

The repository wrapper `Fit/trex-fit.sh` accepts the same configuration and
stage arguments. Alternative-MC and data workflows are represented by their
corresponding maintained INI, so the generated model, inputs and constraints
remain visible in one file.
