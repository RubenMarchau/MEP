#!/bin/bash
#SBATCH --job-name=seqtrack_job
#SBATCH --output=seqtrack_%j.log
#SBATCH --error=seqtrack_%j.err
#SBATCH --time=00:15:00
#SBATCH --partition=general
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

apptainer exec \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/r-outbreaker.sif \
  Rscript \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Tools/Seqtrack/run_seqtrack.R \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/noise_4/k_1 \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/Output/noise_4/k_1
