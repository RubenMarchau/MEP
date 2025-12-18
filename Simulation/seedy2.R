library(seedy)
library(rentrez)
library(Biostrings)
library(adegenet)

?simulateoutbreak()

hcv_fasta <- entrez_fetch(
  db = "nuccore",
  id = "NC_004102.1",
  rettype = "fasta",
  retmode = "text"
)

hcv_seq <- paste0(strsplit(hcv_fasta, "\n")[[1]][-1], collapse = "")

nt_map <- c(A=1, C=2, G=3, T=4)

hcv_numeric <- nt_map[strsplit(hcv_seq, "")[[1]]]

samplesize = 3000
iterations = 4

mainDir = "C:/Users/ruben/OneDrive - Delft University of Technology/Documenten/Nanobiology 6/MEP_loc/Data/Sim/seedy_sim/"
subDir = "sim_blabla"

if (file.exists(subDir)){
  setwd(file.path(mainDir, subDir))
} else {
  dir.create(file.path(mainDir, subDir))
  setwd(file.path(mainDir, subDir))
}

for (i in 0:iterations+1) {

  W <- simulateoutbreak(
    init.sus = 10, 
    init.inf = 1,  
    
    inf.rate = 0.0003,        
    rem.rate = 0.0002,   
    
    mut.rate = 1e-3,         
    inoc.size = 5,   
    equi.pop = 3000,
    
    samples.per.time = samplesize,   
    samp.schedule = "random",  
    samp.freq = 1,  
    
    full = TRUE,
    mincases = 10,
    ref.strain = hcv_numeric
  )
  
  sampledata <- W$sampledata
  write.csv(sampledata, sprintf("sample_data_%s.csv", i) , row.names = FALSE)
  
  epidata <- W$epidata
  write.csv(epidata, sprintf("epidata_%s.csv", i), row.names = FALSE)
  
  dna_data <- W$libr
  length(dna_data)
  
  nuc_data <- W$nuc
  nuc_data
  
  libstrains <- W$librstrains
  libstrains
  
  end_time <- W$endtime
  end_time
  
  con <- file(sprintf("outbreak_%s.fasta", i), "w")
  
  for (h in seq_along(W$obs.strain)) {
    
    sampleID <- unique(W$obs.strain[[h]])
    
    counts <- W$obs.freq[[h]]
    total_freq = sum(counts)
    
    dna <- librtoDNA(
      sampleID = sampleID,
      libr = W$libr,
      nuc = W$nuc,
      ref.strain = hcv_numeric,
      key = W$librstrains,
      strings = TRUE
    )
    
    for (i in seq_along(dna)) {
      value = counts[i]/total_freq
      writeLines(sprintf(">host%s_genotype%s_freq%s", h, sampleID[i], value), con)
      writeLines(dna[i], con)
    }
  }
  close(con)
}
