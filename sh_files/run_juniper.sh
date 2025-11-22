#!/bin/bash
#SBATCH --job-name=juniper_job
#SBATCH --output=juniper_job_%j.log
#SBATCH --error=juniper_job_%j.err
#SBATCH --time=04:00:00
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL         
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

# Load conda on DAIC
module use /opt/insy/modulefiles
module load miniconda/3.11

# Enable conda activation
source "$(conda info --base)/etc/profile.d/conda.sh"

# Activate environment
conda activate /home/nfs/rmarchau/.conda/envs/juniper0_env

echo "Starting JUNIPER at $(date)"

R --vanilla << 'EOF'
library(juniper0)

# path to input data
input_dir <- "/tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/juniper"
setwd(input_dir)

init <- juniper0::initialize()
results <- run_mcmc(init)
summary <- summarize(results)

saveRDS(results, file="juniper_results.rds")
saveRDS(summary, file="summary_juniper_results.rds")
EOF

echo "Finished at $(date)"
