#This script contains the R code used to run step 2 of isoform switching and alternative splicing analysis using IsoformSwitchAnalyzeR
#Extracting filtered nucleotide and amino acid sequences for external tool/database analysis

#References:
#https://bioconductor.org/packages/3.24/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html

library(IsoformSwitchAnalyzeR)
library(Biostrings)

#load overlapping switch lists from the previous script 05a
intersect_lists <- readRDS("results/overlapping_isoform_lists.rds")

comparisons <- names(intersect_lists)

dir.create("sequences", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

summary_df <- data.frame()

for (comp in comparisons) {
  
  message("Processing: ", comp)
  
  sl <- intersect_lists[[comp]]
  
  #output folders
  seq_dir <- file.path("sequences", comp)
  dir.create(seq_dir, recursive = TRUE, showWarnings = FALSE)
  
  dir.create(file.path(seq_dir, "deeptmhmm_chunks"), showWarnings = FALSE)
  
  #extract nucleotide and amino acid sequences
  sl <- extractSequence(
    sl,
    onlySwitchingGenes = FALSE,
    extractNTseq = TRUE,
    extractAAseq = TRUE,
    removeLongAAseq = TRUE,
    alsoSplitFastaFile = TRUE,
    addToSwitchAnalyzeRlist = TRUE,
    writeToFile = TRUE,
    pathToOutput = seq_dir,
    outputPrefix = paste0("isoSwitch_", comp),
    forceReExtraction = FALSE
  )
  
  #read full amino acid FASTA
  aa_file <- list.files(seq_dir, pattern = "_AA\\.fasta$", full.names = TRUE)
  
  aa <- readAAStringSet(aa_file)
  
  # NetSurfP-3: retain sequences up to 5000 amino acids
  aa_short <- aa[width(aa) <= 5000]
  
  writeXStringSet(aa_short, file.path(seq_dir, paste0(comp, "_AA_le5000.fasta")))
  
  # DeepTMHMM: split into chunks of 200 sequences
  chunk_id <- ceiling(seq_along(aa) / 200)
  
  for (i in unique(chunk_id)) {
    
    writeXStringSet(
      aa[chunk_id == i],
      file.path(
        seq_dir,
        "deeptmhmm_chunks",
        sprintf("%s_AA_deeptmhmm_%02d.fasta", comp, i)
      )
    )
  }
  
  #save switch list with extracted sequences
  saveRDS(sl, file.path("results", paste0(comp, "_intersect_switchList_sequences.rds")))
  
  #summary
  summary_df <- rbind(
    summary_df,
    data.frame(
      comparison = comp,
      n_intersect = length(unique(sl$isoformFeatures$isoform_id)),
      n_AA_seqs = length(aa),
      n_AA_over5000 = sum(width(aa) > 5000),
      n_AA_le5000 = length(aa_short),
      n_deeptmhmm_chunks = length(unique(chunk_id))
    )
  )
}

#save updated switch lists and summary
saveRDS(intersect_lists, "results/overlapping_isoform_lists_with_sequences.rds")

write.csv(summary_df,"results/sequence_extraction_summary.csv", row.names = FALSE)

print(summary_df)
