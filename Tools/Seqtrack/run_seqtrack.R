library(ape)
library(adegenet)

# ---------------------------------------------------------
# MAIN INPUT
# ---------------------------------------------------------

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
seqtrack_out_dir <- file.path(output_dir, "seqtrack")

if (!dir.exists(seqtrack_out_dir)) {
  dir.create(seqtrack_out_dir)
}

# ---------------------------------------------------------
# Store outbreak directories
# ---------------------------------------------------------
outbreak_dirs <- list.dirs(input_dir, 
                             recursive = FALSE, 
                             full.names = TRUE)

# ---------------------------------------------------------
# Loop over outbreaks
# ---------------------------------------------------------
for (ob_dir in outbreak_dirs) {
  outbreak_name <- basename(ob_dir)  
  message("Processing: ", basename(ob_dir))
  
  # --- locate metdata
  meta_file <- list.files(
    ob_dir,
    pattern = "^sample_data_.*\\.csv$",
    full.names = TRUE
  )
  
  if (length(meta_file) != 1) {
    stop("More than one metadata file in ", ob_dir)
  }
  
  meta <- read.csv(meta_file)
  
  # --- retrieve names and days data from table ---
  names = meta$pID
  host_names <- paste0("host", sort(names), "_consensus")
  
  dates = meta$sampletimes
  dates_ordered <- dates[order(names)]
  dates_posix <- as.POSIXct(
    dates_ordered * 86400, 
    origin = "1970-01-01"
  )
  
  # --- retrieve sequences and create distance matrix ---
  fasta_file <- file.path(
    ob_dir,
    "seqtrack",
    "consensus_per_host.fasta"
  )
  
  if (!file.exists(fasta_file)) {
    stop("Consensus FASTA not found: ", fasta_file)
  }
  
  dna <- fasta2DNAbin(fasta_file)
  
  D <- dist.dna(dna, model="TN93")
  Dmat <- as.matrix(D)
  
  # --- seqTrack ----
  sqtk.res <- seqTrack(Dmat, host_names, dates_posix)
  
  sqtk.res = data.frame(sqtk.res)
  
  # --- store output ----
  
  out_file <- file.path(
    seqtrack_out_dir,
    paste0(outbreak_name, "_seqtrack.csv")
  )
  
  write.csv(sqtk.res, out_file, row.names = FALSE)
}


