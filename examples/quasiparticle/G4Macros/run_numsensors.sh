#!/bin/bash

# numsensors study for the SQUAT or the lQPD geometry (see numsensors.sh):
# bash run_numsensors.sh, once per build. Build the geometry you want first:
# rename QuasiparticleDetectorConstruction_SQUAT.cc (or _lQPD.cc) to
# QuasiparticleDetectorConstruction.cc and make. numsensors.sh reads the device
# from the log and names the result folder after it, so SQUAT and lQPD results
# do not overwrite each other. Wait until the jobs of one geometry have started
# before rebuilding for the other.
# Al_z / Nb_z set the thickness of the feedline and ground planes (SQUAT) or of
# the pattern (lQPD); the SQUAT STL parts keep the thickness of the STL files.

Al_z="200"
Nb_z="20"
Al_bools="false"
numsensors="1 2 5 10 20 40 60 80 100 125 150 175 200 250 300 420"

# Wall losses: polished faces absorb 1% of the phonons that hit them (PF loss);
# the side walls absorb none
pAbsSW="0.0"
pAbsPF="0.01"

for alz in $Al_z
do
    for nbz in $Nb_z
    do
        for albool in $Al_bools
        do
            for ns in $numsensors
            do
                echo "$alz $nbz $albool $pAbsSW $pAbsPF $ns"
                sbatch ./numsensors.sh "$alz" "$nbz" "$albool" "$pAbsSW" "$pAbsPF" "$ns"
            done
        done
    done
done

# macro chain, run_numsensors.sh then numsensors.sh then numsensorsStudy.mac