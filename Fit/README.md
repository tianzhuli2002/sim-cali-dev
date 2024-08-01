# Introduction

This directory contains the necessary tools to generate TRExFitter configuration files and run the simultaneous calibration fit.

## Setup

To setup the python virtual environment for the generation of the configuration files and the latest version of StatAnalysis with TRExFitter run

``` bash
source setup.sh
```

## Generate config

``` bash
python generate_config.py --settings_file settings.ini
```
## Run fit

``` bash
trex-fitter hwf configs/config_85.config 
```
## Run Inclusive fit
If you want to run the fit inclusively in pt set
```python
split = false
```
```warning
The code will use as reference template whatever is specified as `config_file` and will drop the substring `_pt_binned`.

I know this is ugly but did not have time to do better, sorry VV
```

## To produce SF and eff plot run
```bash
python all_in_one_scale_factor.py --settings settings.ini
```
