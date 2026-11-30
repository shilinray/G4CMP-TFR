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
#
# The sensor counts depend on the geometry, because the chip half-width is
# 0.5 cm / sqrt(numsensors) and the metal has to fit on the chip:
#   lQPD:  the pattern reaches 0.99 mm from the feedline (y) and 0.37 mm in x,
#          so numsensors <= 25
#   SQUAT, SQUATprim (same pattern, STL / analytic solids): the pattern reaches
#          0.31 mm from the chip centre, so numsensors <= 260
# The geometry is read from the source file that gets compiled
# (src/QuasiparticleDetectorConstruction.cc, the "SR--<device>" log text), so
# run this after you have copied the geometry you want there (and built it).

Al_z="200"
Nb_z="20"
Al_bools="false"

src_file="$(dirname "$0")/../src/QuasiparticleDetectorConstruction.cc"
device=$(grep -o 'SR--[A-Za-z0-9_]*' "$src_file" 2>/dev/null | head -1 | sed 's/SR--//')
case "$device" in
    lQPD)  numsensors="1 2 5 10 20" ;;
    SQUAT|SQUATprim) numsensors="1 2 5 10 20 40 60 80 100 125 150 175 200 250" ;;
    *)
        echo "src/QuasiparticleDetectorConstruction.cc is the '${device:-unknown}' geometry, not SQUAT, SQUATprim or lQPD. Copy the one you want there, build it, and run again."
        exit 1
        ;;
esac
echo "Geometry in src/QuasiparticleDetectorConstruction.cc: $device"
echo "Sensor counts: $numsensors"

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