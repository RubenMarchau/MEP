library(juniper0)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) {
  stop("Wrong inputs, two paths are required, mut_rate and job_id are required")
}

input_dir <- args[1]
output_dir <- args[2]
mut_rate <- as.numeric(args[3])
job_id <- as.integer(args[4])

if (!dir.exists(input_dir)) {
  stop("Input directory does not exist: ", input_dir)
}

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# ---------------------------------------------------------
# Create juniper output folder
# ---------------------------------------------------------
juniper_out_dir <- file.path(output_dir, "juniper")

if (!dir.exists(juniper_out_dir)) {
  dir.create(juniper_out_dir)
}

# ---------------------------------------------------------
# Store outbreak directories
# ---------------------------------------------------------
outbreak_dirs <- list.dirs(
  input_dir,
  recursive = FALSE,
  full.names = TRUE)

block_size <- 10
n_total <- length(outbreak_dirs)

start_idx <- (job_id - 1) * block_size + 1
end_idx   <- min(job_id * block_size, n_total)

current_outbreaks <- outbreak_dirs[start_idx:end_idx]

cat("Job", job_id, "processing outbreaks", start_idx, "to", end_idx, "\n")

for (ob_dir in current_outbreaks) {
  outbreak_name <- basename(ob_dir)
  message("Processing: ", basename(ob_dir))

  setwd(file.path(ob_dir))

  init <- juniper0::initialize(
    n_global = 500,
    n_local = 200,
    sample_every = 100,

#    init_mu = mut_rate,

#    a_g = 3,
#    lambda_g = 0.3,
#    a_s = 3,
#    lambda_s = 0.3,

#    init_R = 2,
#    init_pi = 0.9,

#    ongoing = FALSE,

#    filters = list(
#      af = 0,
#      dp = 50,
#      sb = 0
#    )
   )

  res <- juniper0::run_mcmc(init)

  saveRDS(
    res,
    file = file.path(
      juniper_out_dir,
      paste0(outbreak_name, "_juniper.rds")
    )
  )
}
