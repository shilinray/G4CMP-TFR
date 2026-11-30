#!/bin/bash

#SBATCH --partition=torino
#SBATCH --account=supercdms:jupyter
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2048
#SBATCH --time=0-12:00:00
#SBATCH --gpus 0
#SBATCH --output=/sdf/home/s/shilin/mycode/slurm_output_261129_pce/slurm-%j.out

# Runs one of the simple PCE macros as a SLURM job. It is submitted by
# run_pce_KID.sh (pce_KID.mac, 80KID or 140KID build) and run_pce_OW11.sh
# (pce_OW11.mac, OW11 build), so you do not call it yourself:
#   bash run_pce_KID.sh      or      bash run_pce_OW11.sh
#
# The program must have been built from the matching geometry (rename
# QuasiparticleDetectorConstruction_<geometry>.cc to
# QuasiparticleDetectorConstruction.cc and make). The directory of the SLURM
# output above must exist (mkdir -p /sdf/home/s/shilin/mycode/slurm_output_261129_pce).
#
# The device that was built (80KID, 140KID or OW11) is read from the
# "SR--<device> (TFR)" line of the log after the run, and the output files are
# named after it: Hits_<device>.txt, QPHits_<device>.txt, Primary_<device>.txt, Run_<device>.mac,
# Run_<device>.log in /sdf/home/s/shilin/mycode/261129_run_pce/PCE_<kind>.
# <kind> is KID for pce_KID.mac and OW11 for pce_OW11.mac. An older result of
# the same device is overwritten.

# load SCDMS singularity image module

module load scdms/V05-02 || echo "WARNING: could not load module scdms/V05-02; continuing (the container image is run by its full path)"
module list

BaseMacro="$1"

if [ -z "$BaseMacro" ] || [ ! -f "$BaseMacro" ]
then
    echo "Do not submit this script directly: use run_pce_KID.sh or run_pce_OW11.sh"
    exit
fi
echo "Macro is: $BaseMacro"

# pce_<kind>.mac -> <kind>, and the devices that macro is meant for
kind=$(basename "$BaseMacro" .mac)
kind="${kind#pce_}"
case "$kind" in
    KID)  expected="80KID 140KID" ;;
    OW11) expected="OW11" ;;
    *)    expected="" ;;
esac

run_dir="/sdf/home/s/shilin/mycode/261129_run_pce/PCE_${kind}"
mkdir -p "$run_dir"

# Temporary names (the device is only known once the program has run)
tmp="tmp_${SLURM_JOB_ID:-$$}"
fHits="$run_dir/Hits_${tmp}.txt"
fPrimary="$run_dir/Primary_${tmp}.txt"
mName="$run_dir/Run_${tmp}.mac"
logFile="$run_dir/Run_${tmp}.log"

echo "Macro File $mName"
echo "Hits File $fHits"
echo "Primary File $fPrimary"

cp "$BaseMacro" "$mName"

sed -i "s|^/g4cmp/primFileName .*|/g4cmp/primFileName ${fPrimary}|" "$mName"
sed -i "s|^/g4cmp/hitsFileName .*|/g4cmp/hitsFileName ${fHits}|" "$mName"

: "${G4EXE:=/sdf/home/s/shilin/mycode/TFR/G4CMP/examples/quasiparticle/quasiparticle-build/g4cmpQuasiparticle}"

# G4CMP environment (only set when not already set in your shell). The
# container sets its own G4CMP library path and CrystalMaps location, and they
# win over anything exported outside, so they are set inside the container,
# right before the program starts. Without this the program loads the
# container's G4CMP, which lacks the TFR commands (e.g. /g4cmp/qpBounces).
: "${G4CMPINSTALL:=/sdf/home/s/shilin/mycode/TFR/G4CMP_install/share/G4CMP}"
: "${G4CMPLIB:=/sdf/home/s/shilin/mycode/TFR/G4CMP_install/lib}"
: "${G4LATTICEDATA:=$G4CMPINSTALL/CrystalMaps}"

apptainer exec /sdf/group/supercdms/software/releases/cdmsfull_V05-02.sif \
  env LD_LIBRARY_PATH="$G4CMPLIB:$LD_LIBRARY_PATH" \
      G4LATTICEDATA="$G4LATTICEDATA" G4CMPINSTALL="$G4CMPINSTALL" \
  "$G4EXE" "$mName" 2>&1 | tee "$logFile"

# Every geometry prints "SR--<device> (TFR)" when it is constructed
device=$(grep -o "SR--[A-Za-z0-9_]* (TFR)" "$logFile" | head -1 | sed 's/SR--\([A-Za-z0-9_]*\) (TFR)/\1/')
if [ -z "$device" ]
then
    echo "WARNING: the log has no 'SR--<device> (TFR)' line: the program was not built from one of the new geometries. Files are kept as *_${tmp}*"
    exit
fi

ok=""
for e in $expected
do
    [ "$e" = "$device" ] && ok="yes"
done
if [ -z "$ok" ]
then
    echo "WARNING: the program was built from the $device geometry, but $BaseMacro is for: $expected. Results are named after $device; check that they are what you wanted."
fi

echo "Device: $device"
for f in Hits QPHits Primary
do
    mv "$run_dir/${f}_${tmp}.txt" "$run_dir/${f}_${device}.txt"
done
mv "$mName" "$run_dir/Run_${device}.mac"
mv "$logFile" "$run_dir/Run_${device}.log"
echo "Results: $run_dir/Hits_${device}.txt  $run_dir/QPHits_${device}.txt  $run_dir/Primary_${device}.txt"
