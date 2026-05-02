#!/bin/bash
#SBATCH --job-name=outbreaker_job
#SBATCH --output=test_outbreaker_%j.log
#SBATCH --error=test_outbreaker_%j.err
#SBATCH --time=01:00:00
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

apptainer exec \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/r-outbreaker.sif \
  Rscript \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Tools/Outbreaker/run_outbreaker.R \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/mut_4/sim_2_minus9 \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Output/mut_4/
