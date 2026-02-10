library(seedy)
library(Biostrings)
library(adegenet)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) {
  stop(
    "Usage: Rscript seedy3.R <output_dir> <ref_fasta> <mut_rate> <job_id>",
    call. = FALSE
  )
}

mainDir <- args[1]
ref_path <- args[2]
mut_rate <- as.numeric(args[3])
job_id   <- as.integer(args[4])

if (is.na(mut_rate)) stop("mut_rate must be numeric", call. = FALSE)
if (is.na(job_id))   stop("job_id must be integer", call. = FALSE)

if (is.na(mut_rate)) {
  stop("mut_rate must be numeric", call. = FALSE)
}

block_size <- 10

start_idx <- (job_id - 1) * block_size + 1
end_idx   <- start_idx + block_size - 1

subDir <- paste0(
  "sim_2_",
  gsub("e-", "e_", format(mut_rate, scientific = TRUE))
)
outDir <- file.path(mainDir, subDir)

fasta_lines <- readLines(ref_path)

# Keep full FASTA text (for writing later)
hcv_fasta <- paste(fasta_lines, collapse = "\n")

# Remove header lines (anything starting with '>')
seq_lines <- fasta_lines[!grepl("^>", fasta_lines)]

# Concatenate sequence into one string
hcv_seq <- paste0(seq_lines, collapse = "")

nt_map <- c(C = 1, A = 2, G = 3, T = 4)

hcv_numeric <- nt_map[strsplit(hcv_seq, "")[[1]]]

samplesize <- 3000
target_amount <- 100
max_attempts <- 400

current_idx <- start_idx - 1
attempt <- 0

if (!dir.exists(outDir)) {
  dir.create(outDir, recursive = TRUE)
}

setwd(outDir)

while (current_idx < end_idx && attempt < max_attempts) {

  attempt <- attempt + 1
  set.seed(1000 * job_id + attempt)

  W <- tryCatch(
    simulateoutbreak(
      init.sus = 100,
      init.inf = 1,

      inf.rate = 0.0004,
      rem.rate = 0.0002,

      mut.rate = mut_rate,
      inoc.size = 10,
      equi.pop = 3000,

      samples.per.time = samplesize,
      samp.schedule = "random",
      samp.freq = 1,

      full = TRUE,
      mincases = 50,
      ref.strain = hcv_numeric
    ),
    error = function(e) {
      message("Outbreak ", outbreak_id, " failed:", e$message)
      return(NULL)
    }
  )

  if (is.null(W)) next

  # --- success ----
  current_idx <- current_idx + 1
  outbreak_id <- current_idx

  outbreakDir <- file.path(outDir, paste0("outbreak", outbreak_id))
  if (!dir.exists(outbreakDir)) {
    dir.create(outbreakDir)
  }

  ref_path <- file.path(outbreakDir, "ref_seq.fasta")
  writeLines(hcv_fasta, ref_path)

  sampledata <- W$sampledata
  write.csv(sampledata,
    file.path(outbreakDir, sprintf("sample_data_%s.csv", outbreak_id)),
    row.names = FALSE
  )

  epidata <- W$epidata
  write.csv(epidata, file.path(outbreakDir, sprintf("epidata_%s.csv", outbreak_id)), row.names = FALSE)

  dna_data <- W$libr
  length(dna_data)

  nuc_data <- W$nuc

  libstrains <- W$librstrains

  end_time <- W$endtime

  fasta_file <- file.path(outbreakDir, sprintf("outbreak_%d.fasta", outbreak_id))
  con <- file(fasta_file, "w")

  for (h in seq_along(W$obs.strain)) {

    sampleID <- unique(W$obs.strain[[h]])

    pID <- sampledata[h, 1]

    counts <- W$obs.freq[[h]]
    total_freq <- sum(counts)

    dna <- librtoDNA(
      sampleID = sampleID,
      libr = W$libr,
      nuc = W$nuc,
      ref.strain = hcv_numeric,
      key = W$librstrains,
      strings = TRUE
    )

    for (i in seq_along(dna)) {
      value <- counts[i] / total_freq
      writeLines(sprintf(">host%s_genotype%s_freq%s",
                        pID,
                        sampleID[i],
                        value),
        con
      )
      writeLines(dna[i], con)
    }
  }
  close(con)
}
