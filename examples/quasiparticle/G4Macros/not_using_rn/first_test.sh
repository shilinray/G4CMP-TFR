#!/bin/bash

#SBATCH --partition=torino
#SBATCH --account=supercdms:jupyter
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2048
#SBATCH --time=0-02:00:00
#SBATCH --gpus 0

# load SCDMS singularity image module

module load scdms/V05-02
module list

macro="pceStudy.mac"

echo "Macro is: '$macro'"

apptainer exec /sdf/group/supercdms/software/releases/cdmsfull_V05-02.sif \
  /sdf/home/s/shilin/mycode/TFR/G4CMP/examples/quasiparticle/quasiparticle-lQPD_Nb-build/g4cmpQuasiparticle \
  "$macro"
