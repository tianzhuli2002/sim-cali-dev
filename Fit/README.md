# Introduction

This directory contains the necessary tools to generate TRExFitter configuration files and run the simultaneous calibration fit.

## Setup

To setup the python virtual environment for the generation of the configuration files and the latest version of StatAnalysis with TRExFitter run

``` bash
source setup.sh
```

## Generate config

``` bash
python generate_config.py --config sim_calib_fit.yaml --wp 65
```
## Run fit

``` bash
trex-fitter hwf configs/config_65.config 
```
