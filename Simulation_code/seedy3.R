library(seedy)
library(rentrez)
library(Biostrings)
library(adegenet)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop(
    "Usage: Rscript seedy2.R <output_dir> <mut_rate>",
    call. = FALSE
  )
}

mainDir <- args[1]
mut_rate <- as.numeric(args[2])

if (is.na(mut_rate)) {
  stop("mut_rate must be numeric", call. = FALSE)
}

k <- as.integer(floor(-log10(mut_rate)))

subDir <- paste0("sim_2_minus", k)
outDir <- file.path(mainDir, subDir)

hcv_fasta <- entrez_fetch(
  db = "nuccore",
  id = "NC_004102.1",
  rettype = "fasta",
  retmode = "text"
)

hcv_seq <- paste0(strsplit(hcv_fasta, "\n")[[1]][-1], collapse = "")

nt_map <- c(A = 1, C = 2, G = 3, T = 4)

hcv_numeric <- nt_map[strsplit(hcv_seq, "")[[1]]]

samplesize <- 3000
target_amount <- 100
max_attempts <- 400

success <- 0
attempt <- 0

if (!dir.exists(outDir)) {
  dir.create(outDir, recursive = TRUE)
}

setwd(outDir)

while (success < target_amount && attempt < max_attempts) {

  attempt <- attempt + 1
  set.seed(1000 + attempt)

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
      message("Outbreak ", success, " failed:", e$message)
      return(NULL)
    }
  )

  if (is.null(W)) next

  # --- success ----
  success <- success + 1

  outbreakDir <- file.path(outDir, paste0("outbreak", success))
  if (!dir.exists(outbreakDir)) {
    dir.create(outbreakDir)
  }

  ref_path <- file.path(outbreakDir, "ref_seq.fasta")
  writeLines(hcv_fasta, ref_path)

  sampledata <- W$sampledata
  write.csv(sampledata,
    file.path(outbreakDir, sprintf("sample_data_%s.csv", success)),
    row.names = FALSE
  )

  epidata <- W$epidata
  write.csv(epidata, file.path(outbreakDir, sprintf("epidata_%s.csv", success)), row.names = FALSE)

  dna_data <- W$libr
  length(dna_data)

  nuc_data <- W$nuc

  libstrains <- W$librstrains

  end_time <- W$endtime

  fasta_file <- file.path(outbreakDir, sprintf("outbreak_%d.fasta", success))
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
