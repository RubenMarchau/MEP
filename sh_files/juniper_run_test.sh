#!/bin/bash
#SBATCH --job-name=juniper_job
#SBATCH --output=juniper_%j.log
#SBATCH --error=juniper_%j.err
#SBATCH --time=00:10:00
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL         
#SBATCH --mail-user=r.l.f.marchau@student.tudelft.nl
#SBATCH --qos=short

 
# Load conda on DAIC
module use /opt/insy/modulefiles
module load miniconda/3.11

# VERY IMPORTANT: enable "conda activate"
source "$(conda info --base)/etc/profile.d/conda.sh"

# Activate your existing environment
conda activate /home/nfs/rmarchau/.conda/envs/juniper0_env

echo "Starting JUNIPER at $(date)"

R --vanilla << 'EOF'
library(juniper0)

# PATH TO YOUR INPUT DATA (update if needed)
input_dir <- "/tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/juniper"
setwd(input_dir)

init <- juniper0::initialize() 
results <- run_mcmc(init) 
res_summary <- summarize(results)

saveRDS(results, file="juniper_results.rds")
saveRDS(res_summary, file="juniper_summary.rds")

EOF

echo "Finished JUNIPER at $(date)"
