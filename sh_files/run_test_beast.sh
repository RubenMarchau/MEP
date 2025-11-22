#!/bin/bash
#SBATCH --job-name=beast_job_marchau   # A short name for your job
#SBATCH --output=output_%j.log        # STDOUT (%j = job ID)
#SBATCH --error=error_%j.log          # STDERR
#SBATCH --time=00:30:00               # Max runtime (hh:mm:ss)
#SBATCH --mem=8G                      # Memory per node
#SBATCH --ntasks=1                    # Number of tasks (1 = single process)
#SBATCH --cpus-per-task=4             # Number of CPU cores per task
#SBATCH --partition=general           # Queue/partition to use (check with $
#SBATCH --mail-type=END,FAIL          # (optional) email notification
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl

module purge
module use /opt/insy/modulefiles
module load miniconda/3.11

source "$(conda info --base)/etc/profile.d/conda.sh"

conda activate /tudelft.net/staff-umbrella/OutbreakReconstruction/envs/beast_env

cd $SLURM_SUBMIT_DIR

echo "Job started on $(date)"
beast SCOTTI_easy.xml
echo "Job finished on $(date)"
