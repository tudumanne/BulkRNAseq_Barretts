#This script contains the R code used to run step 1 of isoform switching and alternative splicing analysis using IsoformSwitchAnalyzeR
#Input files: transcript- and gene-level abundance (TPM) and count data from Salmon, sample metadata, gene annotations and reference fasta

#References:
#https://bioconductor.org/packages/3.24/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html

#load required packages
library(IsoformSwitchAnalyzeR)
library(VennDiagram)
library(grid)

#input files
metadata <- read.csv("metadata_cov.csv")

salmonQuant <- importIsoformExpression(
  parentDir = "salmon_counts",
  showProgress = TRUE
)

colnames(salmonQuant$abundance) <- gsub("_quant$", "", colnames(salmonQuant$abundance))
colnames(salmonQuant$counts) <- gsub("_quant$", "", colnames(salmonQuant$counts))

cnt <- salmonQuant$counts
abu <- salmonQuant$abundance

#experiment design
#simple model
design_nocov <- data.frame(
  sampleID = metadata$SampleID,
  condition = metadata$Classification
)

#covariate adjusted model
design_cov <- data.frame(
  sampleID = metadata$SampleID,
  condition = metadata$Classification,
  stromal = metadata$stromal.ESTIMATE,
  immune = metadata$immune.ESTIMATE
)

#comparisons of interest can be defined here as required 
#4 main pair-wise comparisons across disease progression have been retained here for this example
comparisons <- data.frame(
  comparison = c("NSqNDBE","NDBELGD","LGDHGD", "HGDEAC"),
  condition_1 = c("NSq", "NDBE","LGD", "HGD"),
  condition_2 = c("NDBE", "LGD","HGD", "EAC"))

out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)

# Initial expression filtering
expr_cols <- setdiff(colnames(abu), "isoform_id")
keep <- rowSums(abu[, expr_cols] > 0) > 0

cnt <- cnt[keep, ]
abu <- abu[keep, ]

cnt_cols <- setdiff(colnames(cnt), "isoform_id")
keep2 <- rowSums(cnt[, cnt_cols] >= 1) >= 5

cnt <- cnt[keep2, ]
abu <- abu[keep2, ]

#run each model
run_model <- function(design, comparison, tag, cnt, abu) {
  
  switchList <- importRdata(
    isoformCountMatrix = cnt,
    isoformRepExpression = abu,
    designMatrix = design,
    isoformExonAnnoation = "gencode.v36.primary_assembly.annotation.gtf",
    isoformNtFasta = "gencode.v36.transcripts.fa.gz",
    comparisonsToMake = comparison,
    fixStringTieAnnotationProblem = FALSE,
    detectUnwantedEffects = FALSE,
    estimateDifferentialGeneRange = FALSE,
    showProgress = TRUE,
    ignoreSurplusIsoforms = TRUE
  )
  
  switchListFilt <- suppressWarnings(
    preFilter(
      switchAnalyzeRlist = switchList,
      isoCount = 10,
      min.Count.prop = 0.2,
      IFcutoff = 0.1,
      min.IF.prop = 0.2,
      removeSingleIsoformGenes = TRUE
    )
  )
  
  saveRDS(switchListFilt, file.path(out_dir, paste0(tag, "_filtered.rds")))
  
  switchListAnalyzed <- isoformSwitchTestDEXSeq(
    switchAnalyzeRlist = switchListFilt,
    reduceToSwitchingGenes = FALSE
  )
  
  extractSwitchSummary(switchListAnalyzed)
  
  saveRDS(switchListAnalyzed, file.path(out_dir, paste0(tag, "_analyzed.rds"))
  )
  
  switchListAnalyzed
}

#run comparisons and identify overlapping significant isoforms between simple and covariate adjusted models
intersect_lists <- list()
summary_df <- data.frame()

for (i in seq_len(nrow(comparisons))) {
  
  comp <- comparisons$comparison[i]
  
  comparison <- data.frame(
    condition_1 = comparisons$condition_1[i],
    condition_2 = comparisons$condition_2[i]
  )
  
  samples <- design_nocov$sampleID[
    design_nocov$condition %in% unlist(comparison)
  ]
  
  keep3 <- rowMeans(cnt[, samples] >= 10) >= 0.19
  
  cnt_comp <- cnt[keep3, ]
  abu_comp <- abu[keep3, ]
  
  #simple model
  model_simple <- run_model(design_nocov, comparison, paste0(comp, "_nocov"), cnt_comp, abu_comp)
  
  #covariate-adjusted model
  model_adjusted <- run_model(design_cov, comparison, paste0(comp, "_cov"), cnt_comp, abu_comp)
  
  # Significant isoforms in each model
  sig_simple <- unique(na.omit(
    model_simple$isoformFeatures$isoform_id[
      model_simple$isoformFeatures$isoform_switch_q_value < 0.05 &
        abs(model_simple$isoformFeatures$dIF) >= 0.1
    ]
  ))
  
  sig_adjusted <- unique(na.omit(
    model_adjusted$isoformFeatures$isoform_id[
      model_adjusted$isoformFeatures$isoform_switch_q_value < 0.05 &
        abs(model_adjusted$isoformFeatures$dIF) >= 0.1
    ]
  ))
  
  intersecting_isoforms <- intersect(sig_simple, sig_adjusted)
  
  #store overlapping isoforms as a switchAnalyzeRlist
  intersect_lists[[comp]] <- subsetSwitchAnalyzeRlist(
    switchAnalyzeRlist = model_adjusted,
    subset = model_adjusted$isoformFeatures$isoform_id %in%
      intersecting_isoforms
  )
  
  summary_df <- rbind(summary_df, data.frame(comparison = comp, simple = length(sig_simple),adjusted = length(sig_adjusted), overlap = length(intersecting_isoforms)))
}

#save overlapping results and summary
saveRDS(intersect_lists, file.path(out_dir, "overlapping_isoform_lists.rds"))

write.csv(summary_df, file.path(out_dir, "overlap_summary.csv"))
