#!/bin/bash
#SBATCH --job-name=r2_fire
#SBATCH --account=<account>
#SBATCH --partition=short
#SBATCH --time=03:00:00
#SBATCH --mem=2G
#SBATCH --output=logs/r2_fire-%A_%a.out
cd $SLURM_SUBMIT_DIR
export PATH=<path-to-python-env>/bin:$PATH
python fire_phiJ.py $SLURM_ARRAY_TASK_ID out
