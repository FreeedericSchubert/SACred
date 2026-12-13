#!/bin/bash -l
# xTB re-relax of the flagged sites from the fixed builder (screen/xtb_rerelax.py), one array, 4 shards.
# Curta: ~/sac_dft/xtb_relax; logs in logs/. Resources: 133 structures, ~250 s mean / ~2700 s max each on one core.
#SBATCH --job-name=xtb_rerelax
#SBATCH --array=0-3
#SBATCH --partition=main
#SBATCH --qos=standard
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=logs/xtb_rerelax_%A_%a.out
export OMP_NUM_THREADS=1
cd ~/sac_dft/xtb_relax
env/bin/python -u screen/xtb_rerelax.py shard $SLURM_ARRAY_TASK_ID 4
