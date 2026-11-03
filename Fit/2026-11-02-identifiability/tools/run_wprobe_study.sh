#!/bin/bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh >/dev/null 2>&1
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=2
python3 -u 2026-11-02-identifiability/tools/run_wprobe_study.py
