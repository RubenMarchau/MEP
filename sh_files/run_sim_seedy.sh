#!/bin/bash
#SBATCH --job-name=seedy_job
#SBATCH --output=sim_seedy_%A_%a.log
#SBATCH --error=sim_seedy_%A_%a.err
#SBATCH --time=60:00:00
#SBATCH --partition=general
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=long
#SBATCH --array=1-10

apptainer exec \
  --bind /tudelft.net/staff-umbrella/OutbreakReconstruction:/work \
  /tudelft.net/staff-umbrella/OutbreakReconstruction/containers/r-seedy.sif \
  Rscript /work/MEP/Simulation_code/seedy3.R \
  /work/Simulation/bot_3/ \
  /work/MEP/Simulation_code/ref.fasta "1e-3" 50 ${SLURM_ARRAY_TASK_ID}

