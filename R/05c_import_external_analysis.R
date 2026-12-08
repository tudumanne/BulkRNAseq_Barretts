#This script contains the R code used to run step 3 of isoform switching and alternative splicing analysis using IsoformSwitchAnalyzeR

#References:
#https://bioconductor.org/packages/3.24/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html


library(IsoformSwitchAnalyzeR)

#comparisons of interest can be defined here as required 
#4 main pair-wise comparisons across disease progression have been retained here for this example
comparisons <- c("NSqNDBE","NDBELGD","LGDHGD", "HGDEAC")

alpha <- 0.05
dIFcutoff <- 0.1

dir.create("final_lists", showWarnings = FALSE)

#import external prediction results and analyse consequences
for (comp in comparisons) {
  
  message("Processing: ", comp)
  
  #load intersected switch list with extracted sequences
  sl <- readRDS(file.path("results", paste0(comp, "_intersect_switchList_sequences.rds")))
  
  res_dir <- file.path("results", comp)
  
  #alternative splicing classification
  sl <- analyzeAlternativeSplicing(sl, quiet = TRUE)
  
  #import external analysis results
  sl <- analyzeCPC2(
    sl,
    pathToCPC2resultFile = list.files(
      res_dir, pattern = "cpc2", full.names = TRUE, ignore.case = TRUE), removeNoncodinORFs = TRUE)
  
  sl <- analyzePFAM(
    sl,
    pathToPFAMresultFile = list.files(
      res_dir, pattern = "pfam", full.names = TRUE, ignore.case = TRUE))
  
  sl <- analyzeSignalP(
    sl,
    pathToSignalPresultFile = list.files(
      res_dir, pattern = "signalp", full.names = TRUE, ignore.case = TRUE))
  
  netsurf_files <- list.files(
    res_dir, pattern = "netsurf", full.names = TRUE, ignore.case = TRUE)
  
  sl <- analyzeDeepTMHMM(
    sl,
    pathToDeepTMHMMresultFile = list.files(
      res_dir,
      pattern = "deeptmhmm_all\\.gff3$",
      full.names = TRUE,
      ignore.case = TRUE))
  
  sl <- analyzeDeepLoc2(
    sl,
    pathToDeepLoc2resultFile = list.files(
      res_dir, pattern = "deeploc", full.names = TRUE, ignore.case = TRUE))
  
  #analyse switch consequences
  sl <- analyzeSwitchConsequences(
    sl,
    consequencesToAnalyze = c(
      "intron_retention",
      "ORF_seq_similarity",
      "NMD_status",
      "coding_potential",
      "domains_identified",
      "IDR_identified",
      "signal_peptide_identified",
      "isoform_topology",
      "sub_cell_location"
    ),
    dIFcutoff = dIFcutoff,
    alpha = alpha
  )
  
  # Save final switch list
  saveRDS(sl, file.path("final_lists", paste0(comp, "_final.rds")))
  
  print(extractSwitchSummary(sl, filterForConsequences = TRUE))
}
