#!/bin/bash

#SBATCH --partition=torino
#SBATCH --account=supercdms:jupyter
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2048
#SBATCH --time=0-12:00:00
#SBATCH --gpus 0
#SBATCH --output=/sdf/home/s/shilin/mycode/slurm_output_261129_numsensors/slurm-%j.out

# numsensors study (4 mm thick chip) for the SQUAT or the lQPD geometry,
# submitted by run_numsensors.sh:
#   sbatch ./numsensors.sh Al_z Nb_z Al_bool pAbsProbSideWallSi pAbsProbPolishedWallSi numsensors
# The program must have been built from the geometry you want (rename
# QuasiparticleDetectorConstruction_SQUAT.cc or _lQPD.cc to
# QuasiparticleDetectorConstruction.cc and make). The directory of the SLURM
# output above must exist.
# The device that was built is read from the "SR--<device> (TFR)" line of the
# log after the run, and the results go to a folder named after it
# (SQUAT_... or lQPD_...).
# SQUAT: the five STL parts ("...shunt") are always Al and keep the thickness
# of the STL files; Al_bool selects the metal of the feedline and ground planes
# (true: Al, false: Nb) and Al_z / Nb_z are their thickness in nm.
# lQPD: the junction and absorber ("...shunt") are always Al (thickness Al_z);
# Al_bool selects the metal of the rest of the pattern (true: Al, thickness
# Al_z; false: Nb, thickness Nb_z).

# load SCDMS singularity image module

module load scdms/V05-02 || echo "WARNING: could not load module scdms/V05-02; continuing (the container image is run by its full path)"
module list

BaseMacro="numsensorsStudy.mac"
echo "Macro is: $BaseMacro"

if [ "$#" -lt 6 ]
then
    echo "Enter Al, Nb thicknesses, Al bool (true/false), pAbsProbSideWallSi, pAbsProbPolishedWallSi, numsensors"
    exit
fi

Al_z="$1"
Nb_z="$2"
Al_bool="$3"
pAbsProbSideWallSi="$4"
pAbsProbPolishedWallSi="$5"
numsensors="$6"

# New directory (TFR physics) so the earlier Kaplan-model results in
# 261006_run_numsensors are not overwritten
base_dir="/sdf/home/s/shilin/mycode/261129_run_numsensors_TFR"

# Folder name: metal of the feedline/ground planes and which wall loses phonons
if [ "$Al_bool" = "true" ]
then
    metal="Al"
else
    metal="Al_Nb"
fi

if [ "$pAbsProbPolishedWallSi" = "0.0" ]
then
    loss="SW"
elif [ "$pAbsProbSideWallSi" = "0.0" ]
then
    loss="PF"
else
    loss="wall_${pAbsProbSideWallSi}_polished_${pAbsProbPolishedWallSi}"
fi

tag="Al${Al_z}_ns${numsensors}"

echo "Al thickness: $Al_z"
echo "Nb thickness: $Nb_z"
echo "Al bool: $Al_bool"
echo "pAbsProbSideWallSi: $pAbsProbSideWallSi"
echo "pAbsProbPolishedWallSi: $pAbsProbPolishedWallSi"
echo "numsensors: $numsensors"

# The device is only known once the program has run, so everything is written
# to a temporary folder first and moved to its final folder afterwards
work_dir="$base_dir/tmp_${SLURM_JOB_ID:-$$}"
mkdir -p "$work_dir"

fHits="$work_dir/Hits_${tag}.txt"
fPrimary="$work_dir/Primary_${tag}.txt"
mName="$work_dir/Run_${tag}.mac"
logFile="$work_dir/Run_${tag}.log"

echo "Base Macro $BaseMacro"
echo "Macro File $mName"
echo "Hits File $fHits"
echo "Primary File $fPrimary"

cp "$BaseMacro" "$mName"

# The chip half-width is 0.5 / sqrt(numsensors) cm; the phonon source box has
# the same X and Y half-widths
gps_half=$(echo "scale=5; 0.5 / sqrt($numsensors)" | bc -l)

sed -i "s|^/g4cmp/filmThicknessAl .*|/g4cmp/filmThicknessAl ${Al_z}|" "$mName"
sed -i "s|^/g4cmp/filmThicknessNb .*|/g4cmp/filmThicknessNb ${Nb_z}|" "$mName"
sed -i "s|^/g4cmp/Al .*|/g4cmp/Al ${Al_bool}|" "$mName"
sed -i "s|^/g4cmp/pAbsProbSideWallSi .*|/g4cmp/pAbsProbSideWallSi ${pAbsProbSideWallSi}|" "$mName"
sed -i "s|^/g4cmp/pAbsProbPolishedWallSi .*|/g4cmp/pAbsProbPolishedWallSi ${pAbsProbPolishedWallSi}|" "$mName"
sed -i "s|^/g4cmp/numsensors .*|/g4cmp/numsensors ${numsensors}|" "$mName"
sed -i "s|^/gps/pos/halfx .*|/gps/pos/halfx ${gps_half} cm|" "$mName"
sed -i "s|^/gps/pos/halfy .*|/gps/pos/halfy ${gps_half} cm|" "$mName"
sed -i "s|^/g4cmp/hitsFileName.*|/g4cmp/hitsFileName ${fHits}|" "$mName"
sed -i "s|^/g4cmp/primFileName.*|/g4cmp/primFileName ${fPrimary}|" "$mName"

# G4CMP environment (only set when not already set in your shell). The
# container sets its own G4CMP library path and CrystalMaps location, and they
# win over anything exported outside, so they are set inside the container,
# right before the program starts. Without this the program loads the
# container's G4CMP, which lacks the TFR commands (e.g. /g4cmp/qpBounces).
: "${G4EXE:=/sdf/home/s/shilin/mycode/TFR/G4CMP/examples/quasiparticle/quasiparticle-build/g4cmpQuasiparticle}"
: "${G4CMPINSTALL:=/sdf/home/s/shilin/mycode/TFR/G4CMP_install/share/G4CMP}"
: "${G4CMPLIB:=/sdf/home/s/shilin/mycode/TFR/G4CMP_install/lib}"
: "${G4LATTICEDATA:=$G4CMPINSTALL/CrystalMaps}"

apptainer exec /sdf/group/supercdms/software/releases/cdmsfull_V05-02.sif \
  env LD_LIBRARY_PATH="$G4CMPLIB:$LD_LIBRARY_PATH" \
      G4LATTICEDATA="$G4LATTICEDATA" G4CMPINSTALL="$G4CMPINSTALL" \
  "$G4EXE" "$mName" 2>&1 | tee "$logFile"

# Every geometry prints "SR--<device> (TFR)" when it is constructed
device=$(grep -o "SR--[A-Za-z0-9_]* (TFR)" "$logFile" | head -1 | sed 's/SR--\([A-Za-z0-9_]*\) (TFR)/\1/')
if [ "$device" != "SQUAT" ] && [ "$device" != "SQUATprim" ] && [ "$device" != "lQPD" ]
then
    echo "WARNING: the program was built from '${device:-an unknown}' geometry, not SQUAT, SQUATprim or lQPD. The results stay in $work_dir"
    exit
fi

run_dir="$base_dir/${device}_${metal}_${loss}"
mkdir -p "$run_dir"
mv "$work_dir"/* "$run_dir"/
rmdir "$work_dir"

# The macro copy still has the temporary paths; point it at the final files
sed -i "s|$work_dir|$run_dir|g" "$run_dir/Run_${tag}.mac"

echo "Device: $device"
echo "Results: $run_dir/Hits_${tag}.txt  $run_dir/Primary_${tag}.txt"
