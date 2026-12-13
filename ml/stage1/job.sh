#!/bin/bash
# Stage-1 MACE test: Part A (MACE v2 vs. DFT states) + Part B (H enumeration on Co-N3C, Co-N2OC). One 1080 Ti.
#SBATCH --job-name=mace_s1
#SBATCH --partition=gpu
#SBATCH --qos=standard
#SBATCH --gres=gpu:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
module purge
module load PyTorch/2.1.2-foss-2023a-CUDA-12.1.1 ASE/3.23.0-gfbf-2023a
cd ~/sac_dft/mace_test
source venv/bin/activate
export OMP_NUM_THREADS=4
nvidia-smi -L
python run_test.py --model GrapheneSAC_v2_run-42.model --data dft_states.extxyz --out results --device cuda \
    --budget 6000
