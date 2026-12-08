#This script contains the R code used to run step 4 of isoform switching and alternative splicing analysis using IsoformSwitchAnalyzeR

#References:
#https://bioconductor.org/packages/3.24/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html


#load required packages
library(IsoformSwitchAnalyzeR)
library(ggplot2)
library(UpSetR)
library(writexl)

steps <- c("NSqNDBE", "NDBELGD", "LGDHGD", "HGDEAC")

labels <- c(
  NSqNDBE = "NDBE vs NSq",
  NDBELGD = "LGD vs NDBE",
  LGDHGD = "HGD vs LGD",
  HGDEAC = "EAC vs HGD"
)

dir.create("summary", showWarnings = FALSE)

#significant isoforms from each DEXSeq model
get_sig <- function(comp, type) {
  
  m <- readRDS(
    sprintf(
      "dexseq/%s/analyzed_%s_dexseq_%s_reducedToSwitchGenesFALSE.rds",
      type, comp, type
    )
  )
  
  f <- m$isoformFeatures
  
  f <- f[
    !is.na(f$isoform_switch_q_value) &
      f$isoform_switch_q_value < 0.05 &
      abs(f$dIF) >= 0.1,
  ]
  
  unique(
    f[, c(
      "isoform_id", "gene_id", "gene_name",
      "dIF", "isoform_switch_q_value"
    )]
  )
}

counts <- data.frame()
gene_sets <- list()
switch_tables <- list()

for (comp in steps) {
  
  simple <- get_sig(comp, "nocov")
  adjusted <- get_sig(comp, "cov")
  
  #significant isoforms shared by both models
  keep <- adjusted[
    adjusted$isoform_id %in% simple$isoform_id,
  ]
  
  counts <- rbind(
    counts,
    data.frame(
      transition = labels[comp],
      isoforms_simple = nrow(simple),
      isoforms_adjusted = nrow(adjusted),
      isoforms_intersect = nrow(keep),
      genes_simple = length(unique(simple$gene_id)),
      genes_adjusted = length(unique(adjusted$gene_id)),
      genes_intersect = length(unique(keep$gene_id)),
      pct_simple_retained = round(
        100 * nrow(keep) / max(nrow(simple), 1), 1
      )
    )
  )
  
  gene_sets[[labels[comp]]] <- unique(keep$gene_id)
  switch_tables[[labels[comp]]] <- keep
}

#save switch counts
write.csv(counts,"summary/switch_counts.csv")

#consequence summaries for annotated transitions
cons <- list()

for (comp in setdiff(steps, "LGDHGD")) {
  
  sl <- readRDS(
    file.path("final_lists", paste0(comp, "_final.rds"))
  )
  
  cons[[comp]] <- extractConsequenceSummary(
    sl,
    consequencesToAnalyze = "all",
    plot = FALSE,
    returnResult = TRUE
  )
  
  cons[[comp]]$transition <- labels[comp]
}

cons_df <- do.call(rbind, cons)

#biomarker switch summary
bio <- read.csv("biomarker_list.csv")
bio$gid <- sub("\\..*$", "", bio$gene_id)

long <- list()

for (comp in steps) {
  
  #number of isoforms per gene in the adjusted model
  m <- readRDS(
    sprintf(
      "dexseq/cov/analyzed_%s_dexseq_cov_reducedToSwitchGenesFALSE.rds",
      comp
    )
  )
  
  f <- m$isoformFeatures
  f$gid <- sub("\\..*$", "", f$gene_id)
  
  n_iso <- table(f$gid)
  
  simple <- get_sig(comp, "nocov")
  adjusted <- get_sig(comp, "cov")
  
  simple$gid <- sub("\\..*$", "", simple$gene_id)
  adjusted$gid <- sub("\\..*$", "", adjusted$gene_id)
  
  # Shared significant isoforms, using adjusted-model values
  both_ids <- intersect(simple$isoform_id, adjusted$isoform_id)
  both <- adjusted[adjusted$isoform_id %in% both_ids, ]
  
  both_genes <- unique(both$gid)
  adjusted_genes <- unique(adjusted$gid)
  simple_genes <- unique(simple$gid)
  
  status <- vapply(
    bio$gid,
    function(g) {
      if (!g %in% names(n_iso)) {
        "not in switch analysis"
      } else if (g %in% both_genes) {
        "switch (both models)"
      } else if (g %in% adjusted_genes) {
        "adjusted model only"
      } else if (g %in% simple_genes) {
        "simple model only"
      } else {
        "tested, no switch"
      }
    },
    character(1)
  )
  
  #isoform details for confirmed biomarker switches
  d <- both[match(bio$gid, both$gid), ]
  
  long[[comp]] <- data.frame(
    transition = labels[comp],
    gene_id = bio$gene_id,
    gene_name = bio$gene_name,
    n_isoforms = as.integer(n_iso[bio$gid]),
    status = status,
    isoform_id = d$isoform_id,
    dIF = d$dIF,
    q_value = d$isoform_switch_q_value
  )
}

bio_long <- do.call(rbind, long)

#biomarker summary: one row per gene
bio_wide <- bio[, c("gene_id", "gene_name")]

for (comp in steps) {
  bio_wide[[labels[comp]]] <- long[[comp]]$status
}

write.csv(bio_wide,"summary/biomarker_switch_summary.csv", row.names = FALSE)

# Supplementary Excel table
write_xlsx(c(list(
      Counts = counts,
      Consequences = cons_df), switch_tables), "summary/Supplementary_table_switches.xlsx")

#status summary
print(table(bio_long$transition, bio_long$status))