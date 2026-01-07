library(ape)
library(outbreaker2)
library(adegenet)

# -------------------------------------------------
# Get inputs
# -------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop(
    "Usage: Rscript run_outbreaker.R <input_dir> <output_dir>",
    call. = FALSE
  )
}

input_dir  <- args[1]
output_dir <- args[2]

if (!dir.exists(input_dir)) {
  stop("Input directory does not exist: ", input_dir)
}

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# -------------------------------------------------
# Create outbreaker output folder
# -------------------------------------------------
outbreaker_out_dir <- file.path(output_dir, "outbreaker2")

if (!dir.exists(outbreaker_out_dir)) {
  dir.create(outbreaker_out_dir)
}

# -------------------------------------------------
# Find outbreak directories
# -------------------------------------------------
outbreak_dirs <- list.dirs(
  input_dir,
  recursive = FALSE,
  full.names = TRUE
)

if (length(outbreak_dirs) == 0) {
  stop("No outbreak directories found in ", input_dir)
}

# -------------------------------------------------
# Fixed model components
# -------------------------------------------------
w <- dgamma(0:30, shape = 2, scale = 2)

config <- create_config(
  n_iter = 50000,
  sample_every = 50,
  init_tree = "seqTrack",
  init_mu = (1e-3) / 3
)

# -------------------------------------------------
# Loop over outbreaks
# -------------------------------------------------
for (ob_dir in outbreak_dirs) {
  
  outbreak_name <- basename(ob_dir)
  message("Processing: ", outbreak_name)
  
  meta_file <- list.files(
    ob_dir,
    pattern = "^sample_data_.*\\.csv$",
    full.names = TRUE
  )
  
  if (length(meta_file) != 1) {
    stop("Expected exactly one metadata file in ", ob_dir)
  }
  
  meta <- read.csv(meta_file)
  
  names_vec <- meta$pID
  dates <- meta$sampletimes
  
  dates_ordered <- dates[order(names_vec)]
  days <- as.numeric(dates_ordered - min(dates_ordered))
  
  t <- rank(dates_ordered) - 1

  max_delay <- max(diff(sort(t)))

  w_dens <- dgamma(0:max_delay, shape = 2, scale = 1)
  w_dens <- w_dens / sum(w_dens)

  fasta_file <- file.path(
    ob_dir,
    "seqtrack",
    "consensus_per_host.fasta"
  )
  
  if (!file.exists(fasta_file)) {
    stop("FASTA not found: ", fasta_file)
  }
  
  dna <- fasta2DNAbin(fasta_file)
  
  rownames(dna) <- paste0("host", sort(names_vec), "_consensus")
  names(days) = rownames(dna)
  
  data <- outbreaker_data(
    dna = dna,
    dates = days,
    w_dens = w_dens
  )
  
  res <- outbreaker(data, config)
  
  saveRDS(
    res,
    file = file.path(
      outbreaker_out_dir,
      paste0(outbreak_name, "_outbreaker.rds")
    )
  )
}
