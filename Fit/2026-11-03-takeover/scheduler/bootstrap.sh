#!/bin/bash
set -eu
hostname
printf 'Worker directory: %s\n' "$PWD"
for p in /home/leet/FF/sim_cali_test/Fit/setup.sh /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh; do
  test -r "$p"
  printf 'Readable: %s\n' "$p"
done
printf 'Bootstrap succeeded\n' > bootstrap.txt
