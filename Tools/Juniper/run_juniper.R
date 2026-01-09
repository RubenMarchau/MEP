library(juniper0)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Wrong inputs, two are paths are required")
}

input_dir <- args[1]
output_dir <- args[2]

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

input_dir <- "C:\Users\ruben\OneDrive - Delft University of Technology\Bureaublad\GitHub\MEP\Simulation\check\test_sim3"
output_dir <- "C:\Users\ruben\OneDrive - Delft University of Technology\Bureaublad\GitHub\MEP\Output"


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

  init = juniper0::initialize()

  res <- juniper0::run_mcmc(init)

  saveRDS(
    res,
    file = file.path(
      output_dir,
      paste0(outbreak_name, "_juniper.rds")
    )
  )  
}