#!/bin/bash
#SBATCH -A ekvantum
#SBATCH --job-name=2s+2p
#SBATCH --time=50:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2048
OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK ./spherical2p