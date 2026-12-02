#!/bin/bash
#SBATCH --job-name=asm_dftb3
#SBATCH --ntasks=90              # one MPI task per string node
#SBATCH --cpus-per-task=1

module load amber                # an Amber build with the Adaptive String Method
ulimit -s unlimited

mkdir -p results                 # ASM output folder (dir in the STRING file)
bash in.sh
srun sander.MPI -ng 90 -groupfile group_file
