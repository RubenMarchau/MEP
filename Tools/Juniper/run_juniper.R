library(juniper0)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
  stop("Wrong inputs, two are paths are required and mut_rate are required")
}

input_dir <- args[1]
output_dir <- args[2]
mut_rate <- as.numeric(args[3])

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

for (ob_dir in outbreak_dirs) {
  outbreak_name <- basename(ob_dir)
  message("Processing: ", basename(ob_dir))

  setwd(file.path(ob_dir))

  init <- juniper0::initialize(
    n_global = 1000,
    n_local = 100,
    sample_every = 100,

    init_mu = mut_rate,
    upper_mu = 1e-2,

    a_g = 3,
    lambda_g = 0.3,
    a_s = 3,
    lambda_s = 0.3,

    init_R = 2,
    init_pi = 0.9,

    ongoing = FALSE,

    filters = list(
      af = 0,
      dp = 2,
      sb = 1
    )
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
