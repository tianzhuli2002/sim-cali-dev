#!/bin/bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh >/dev/null 2>&1
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
cd 2026-11-02-identifiability/tools && python3 -u run_wprobe_closure2.py
