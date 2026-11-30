#!/bin/bash

# PCE study for the OW200127_11 geometry: bash run_pce_OW11.sh
# Build it first (rename QuasiparticleDetectorConstruction_OW11.cc to
# QuasiparticleDetectorConstruction.cc and make).

echo "pce_OW11.mac"
sbatch ./pce.sh pce_OW11.mac

# macro chain, run_pce_OW11.sh then pce.sh then pce_OW11.mac
