#!/bin/bash

# PCE study for the 80KID or 140KID geometry: bash run_pce_KID.sh
# Build the one you want first (rename
# QuasiparticleDetectorConstruction_80KID.cc or _140KID.cc to
# QuasiparticleDetectorConstruction.cc and make); pce.sh finds out which one
# was built from the log and names the results after it.

echo "pce_KID.mac"
sbatch ./pce.sh pce_KID.mac

# macro chain, run_pce_KID.sh then pce.sh then pce_KID.mac
