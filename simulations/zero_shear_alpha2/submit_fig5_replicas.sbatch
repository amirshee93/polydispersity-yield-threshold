#!/bin/bash
# Fig. 5 (c,d) replicas: 12 states x 5 seeded replicas = 60 tasks (N=1000, run_time 1e5 tau0).
# Prereq (login node, cheap): python init_project.py params_fig5_replicas.csv   -> job_ids.txt
#SBATCH --job-name=fig5rep
#SBATCH --account=<account>
#SBATCH --partition=general
#SBATCH --time=06:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --array=0-59%12
#SBATCH --output=logs/fig5rep-%A_%a.out
#SBATCH --error=logs/fig5rep-%A_%a.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export PATH=<path-to-python-env>/bin:$PATH
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
mapfile -t IDS < "${JOB_IDS_FILE:-job_ids.txt}"
JOB=${IDS[$SLURM_ARRAY_TASK_ID]}
WS=workspace/$JOB
{ echo "array=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} job=$JOB host=$(hostname) start=$(date -Is)"
  cat $WS/signac_statepoint.json; echo
  python -c "import hoomd,gsd.version,numpy,signac,flow;print('hoomd',hoomd.version.version,'gsd',gsd.version.version,'numpy',numpy.__version__,'signac',signac.__version__,'flow',flow.__version__)"
  sha256sum active_signac_cluster.py init_project.py; } > $WS/provenance.txt
python active_signac_cluster.py run -j "$JOB" -o equilibrate
python active_signac_cluster.py run -j "$JOB" -o zero_shear
echo "end=$(date -Is)" >> $WS/provenance.txt
