



def ask(prompt, default=None):
    # ask user for input, show default if provided
    if default:
        response = input(f"{prompt} [{default}]: ").strip()
        return response if response else default
    else:
        return input(f"{prompt}: ").strip()


print("JUNIPER SLURM FILE GENERATOR")


# SBATCH inputs
job_name = ask("Job name", "juniper_job")
time = ask("Maximum runtime (HH:MM:SS)", "04:00:00")
cpus = ask("Number of CPUs", "4")
memory = ask("Memory (e.g. 32G)", "32G")

slurm_filename = ask("Name of the slurm batch file", "run_juniper.sh")
input_dir = ask("Path to your input_data folder", 
                "/tudelft.net/staff-umbrella/OutbreakReconstruction/MEP/juniper")
output_file = ask("Output RDS file name", "juniper_results.rds")


slurm_content = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={job_name}_%j.log
#SBATCH --error={job_name}_%j.err
#SBATCH --time={time}
#SBATCH --partition=general
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={memory}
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

saveRDS(results, file="{output_file}")
saveRDS(summary, file="summary_{output_file}")
EOF

echo "Finished at $(date)"
"""

with open(slurm_filename, "w") as f:
    f.write(slurm_content)

print(f"\nSLURM batch file created: {slurm_filename}")