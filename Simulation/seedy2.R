library(seedy)
library(rentrez)
library(Biostrings)
library(adegenet)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop(
    "Usage: Rscript seedy2.R <output_dir>",
    call. = FALSE
  )
}

mainDir <- args[1]
subDir <- "test_sim3"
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
iterations <- 5

if (!dir.exists(outDir)) {
  dir.create(outDir, recursive = TRUE)
}

setwd(outDir)


for (k in seq_len(iterations)) {

  outbreakDir <- file.path(outDir, paste0("outbreak", k))
  if (!dir.exists(outbreakDir)) {
    dir.create(outbreakDir)
  }

  W <- simulateoutbreak(
    init.sus = 100,
    init.inf = 1,

    inf.rate = 0.0003,
    rem.rate = 0.0002,

    mut.rate = 1e-5,
    inoc.size = 5,
    equi.pop = 3000,

    samples.per.time = samplesize,
    samp.schedule = "random",
    samp.freq = 1,

    full = TRUE,
    mincases = 20,
    ref.strain = hcv_numeric
  )

  sampledata <- W$sampledata
  write.csv(sampledata,
    file.path(outbreakDir, sprintf("sample_data_%s.csv", k)),
    row.names = FALSE
  )

  epidata <- W$epidata
  write.csv(epidata, file.path(outbreakDir, sprintf("epidata_%s.csv", k)), row.names = FALSE)

  dna_data <- W$libr
  length(dna_data)

  nuc_data <- W$nuc

  libstrains <- W$librstrains

  end_time <- W$endtime

  fasta_file <- file.path(outbreakDir, sprintf("outbreak_%d.fasta", k))
  con <- file(fasta_file, "w")

  for (h in seq_along(W$obs.strain)) {

    sampleID <- unique(W$obs.strain[[h]])

<<<<<<< HEAD
    pID <- sampledata$pID[h]
=======
    pID <- sampledata[h, 1]
>>>>>>> 7ec5c878a3dae510671b28f9dfedeb565aa6607e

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
