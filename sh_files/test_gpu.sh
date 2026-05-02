#!/bin/bash
#SBATCH --job-name=test_gpu
#SBATCH --output=test_gpu.log
#SBATCH --error=test_gpu.err
#SBATCH --time=00:10:00
#SBATCH --partition=insy,general
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

BEAST_CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/beast_gpu.sif"

echo "=== Checking GPU visibility ==="
nvidia-smi

echo "=== Checking BEAGLE ==="
apptainer exec --nv "$BEAST_CONTAINER" beast -beagle_info
