#!/bin/bash
#SBATCH --job-name=test_job_marchau   # A short name for your job
#SBATCH --output=output_%j.log        # STDOUT (%j = job ID)
#SBATCH --error=error_%j.log          # STDERR
#SBATCH --time=00:04:00               # Max runtime (hh:mm:ss)
#SBATCH --mem=1G                      # Memory per node
#SBATCH --ntasks=1                    # Number of tasks (1 = single process)
#SBATCH --cpus-per-task=2             # Number of CPU cores per task
#SBATCH --partition=general           # Queue/partition to use (check with sinfo)
#SBATCH --mail-type=END,FAIL          # (optional) email notification
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

module purge
module use /opt/insy/modulefiles
module load miniconda/3.11

conda activate testenv

echo "Job started on $(date)"
python test.py
echo "Job finished on $(date)"
