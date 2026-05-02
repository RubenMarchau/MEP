#!/bin/bash
#SBATCH --job-name=juniper_job
#SBATCH --output=juniper_%j.log
#SBATCH --error=juniper_%j.err
#SBATCH --time=60:00:00
#SBATCH --partition=general
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=long

apptainer exec \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/r-juniper.sif \
  Rscript \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Tools/Juniper/run_juniper.R \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/Simulation/mut_5/sim_2_5e_04/ \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/Output/mut_5/sim_2_5e_04 "5e-4" 10
