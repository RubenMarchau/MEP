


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
# Create seqtrack output folder
# ---------------------------------------------------------
juniper_out_dir <- file.path(output_dir, "juniper")

if (!dir.exists(juniper_out_dir)) {
  dir.create(juniper_out_dir)
}