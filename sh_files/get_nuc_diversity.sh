#!/bin/bash
#SBATCH --job-name=pi_calc
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --output=pi_output_bot.txt
#SBATCH --partition=insy,general
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

SIM_DIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/"

apptainer exec \
  --bind /tudelft.net:/tudelft.net \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif \
  python /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Analysis/nucleotide_diversity.py \
  "$SIM_DIR"
