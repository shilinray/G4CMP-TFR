#!/bin/bash

#SBATCH --partition=torino
#SBATCH --account=supercdms:jupyter
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2048
#SBATCH --time=0-18:00:00
#SBATCH --gpus 0
#SBATCH --output=/sdf/home/s/shilin/mycode/slurm_output_261129_mems_2CM5G/slurm-%j.out

# MEMS study with the 2CM5G geometry. The program must have been built from
# that geometry (rename QuasiparticleDetectorConstruction_2CM5G.cc to
# QuasiparticleDetectorConstruction.cc and make). The directory of the SLURM
# output above must exist. The film thickness is the one of the STL files, so
# there are no Al/Nb thickness or Al arguments any more.

# load SCDMS singularity image module

module load scdms/V05-02 || echo "WARNING: could not load module scdms/V05-02; continuing (the container image is run by its full path)"
module list

BaseMacro="memsStudy_2CM5G.mac"
echo "Macro is: $BaseMacro"

if [ "$#" -lt 5 ]
then
    echo "Enter pAbsProbSideWallSi, pAbsProbPolishedWallSi, ix, iy, grid_size"
    exit
fi

pAbsProbSideWallSi="$1"
pAbsProbPolishedWallSi="$2"
ix="$3"
iy="$4"
grid_size="$5"

# Compute x and y grid positions for a grid_size x grid_size grid on the
# 2.2 cm x 2.2 cm chip (half-width 1.1 cm, see /g4cmp/numsensors 1 in the macro)
# Spacing = chip_cm/grid_size cm; first point at -chip_cm/2 + 0.5*spacing cm
chip_cm=2.2
gps_x=$(echo "scale=4; -$chip_cm / 2 + ($ix + 0.5) * $chip_cm / $grid_size" | bc -l)
gps_y=$(echo "scale=4; -$chip_cm / 2 + ($iy + 0.5) * $chip_cm / $grid_size" | bc -l)

# New directory (TFR physics) so the earlier Kaplan-model results in
# 261012_run_mems are not overwritten
base_dir="/sdf/home/s/shilin/mycode/261129_run_mems_2CM5G"

if [ "$pAbsProbPolishedWallSi" = "0.0" ]
then
    run_dir="$base_dir/MEMS_2CM5G_SW"
elif [ "$pAbsProbSideWallSi" = "0.0" ]
then
    run_dir="$base_dir/MEMS_2CM5G_PF"
elif [ "$pAbsProbSideWallSi" = "$pAbsProbPolishedWallSi" ]
then
    run_dir="$base_dir/MEMS_2CM5G_SAME"
else
    run_dir="$base_dir/MEMS_2CM5G_wall_${pAbsProbSideWallSi}_polished_${pAbsProbPolishedWallSi}"
fi

tag="ix${ix}_iy${iy}"

echo "pAbsProbSideWallSi: $pAbsProbSideWallSi"
echo "pAbsProbPolishedWallSi: $pAbsProbPolishedWallSi"
echo "ix: $ix  iy: $iy"
echo "GPS position: ($gps_x, $gps_y) cm"

mkdir -p "$run_dir"

fHits="$run_dir/Hits_${tag}.txt"
fPrimary="$run_dir/Primary_${tag}.txt"
mName="$run_dir/Run_${tag}.mac"
logFile="$run_dir/Run_${tag}.log"

echo "Base Macro $BaseMacro"
echo "Macro File $mName"
echo "Hits File $fHits"
echo "Primary File $fPrimary"

cp $BaseMacro $mName

sed -i "s|^/g4cmp/pAbsProbSideWallSi .*|/g4cmp/pAbsProbSideWallSi ${pAbsProbSideWallSi}|" $mName
sed -i "s|^/g4cmp/pAbsProbPolishedWallSi .*|/g4cmp/pAbsProbPolishedWallSi ${pAbsProbPolishedWallSi}|" $mName
sed -i "s|GPS_X|${gps_x}|g" $mName
sed -i "s|GPS_Y|${gps_y}|g" $mName
sed -i "s|^/g4cmp/hitsFileName|/g4cmp/hitsFileName ${fHits}|" $mName
sed -i "s|^/g4cmp/primFileName|/g4cmp/primFileName ${fPrimary}|" $mName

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

# The 2CM5G geometry prints "SR--2CM5G (TFR)" when it is constructed
if ! grep -q "SR--2CM5G (TFR)" "$logFile"
then
    echo "WARNING: the log has no 'SR--2CM5G (TFR)' line: the program was not built from the 2CM5G geometry, so these results are NOT for 2CM5G"
fi
