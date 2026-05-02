#!/bin/bash
#SBATCH --job-name=beagleinfo
#SBATCH --partition=insy,general
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:05:00
#SBATCH --qos=short

BEAST_CONTAINER="/tudelft.net/staff-umbrella/OutbreakReconstruction/containers/beast.sif"

apptainer exec --nv "$BEAST_CONTAINER" \
  beast -beagle_info
