#!/bin/bash
#SBATCH --job-name=preprocess_noise_job
#SBATCH --output=preprocess_noise_%j.log
#SBATCH --error=preprocess_noise_%j.err
#SBATCH --time=00:30:00
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

SIM_DIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/mut_5/sim_2_5e_04"
OUTPUT_DIR="/tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/bat_2/sim_2_5e_04/"
THRESHOLD=0.05

apptainer exec \
  --bind /tudelft.net:/tudelft.net \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/python-preprocess.sif \
  python \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Preprocessing/preprocess_noise.py \
  -i "$SIM_DIR" -o "$OUTPUT_DIR" -t "$THRESHOLD" -c -k 0 -r 0 -e 0
