#!/bin/bash

# MEMS study with the 2CM5G geometry (2.2 cm x 2.2 cm chip). The program must
# have been built from that geometry (rename
# QuasiparticleDetectorConstruction_2CM5G.cc to
# QuasiparticleDetectorConstruction.cc and make).
grid_size=15  # number of points along each axis (grid_size x grid_size total)

grid_indices=$(seq 0 $((grid_size - 1)))

# Two wall-loss configurations (same as the 2x2 chip of the earlier study):
# First parameters:  pAbsProbSideWallSi=0.02  pAbsProbPolishedWallSi=0.0    (SW loss)
# Second parameters: pAbsProbSideWallSi=0.0   pAbsProbPolishedWallSi=0.0025 (PF loss)

for ix in $grid_indices
do
    for iy in $grid_indices
    do
        # Config 1: SW loss
        echo "0.02 0.0 $ix $iy $grid_size"
        sbatch ./mems.sh 0.02 0.0 "$ix" "$iy" "$grid_size"

        # Config 2: PF loss
        echo "0.0 0.0025 $ix $iy $grid_size"
        sbatch ./mems.sh 0.0 0.0025 "$ix" "$iy" "$grid_size"
    done
done


# macro chain, run_mems.sh then mems.sh then memsStudy_2CM5G.mac