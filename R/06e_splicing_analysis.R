#This script contains the R code used to run step 5 of isoform switching and alternative splicing analysis using IsoformSwitchAnalyzeR

#References:
#https://bioconductor.org/packages/3.24/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html

#load required packages
library(IsoformSwitchAnalyzeR)
library(ggplot2)
library(writexl)

#comparisons of interest can be defined here as required 
#4 main pair-wise comparisons across disease progression have been retained here for this example
steps <- c("NSqNDBE", "NDBELGD", "LGDHGD", "HGDEAC")

labels <- c(
  NSqNDBE = "NDBE vs NSq",
  NDBELGD = "LGD vs NDBE",
  LGDHGD = "HGD vs LGD",
  HGDEAC = "EAC vs HGD"
)

alpha <- 0.05
dIFcutoff <- 0.1

out <- "splicing_genomewide_intersect"
dir.create(out, showWarnings = FALSE)

#significant isoform IDs
sig_ids <- function(x) {
  f <- x$isoformFeatures
  
  unique(
    f$isoform_id[
      !is.na(f$isoform_switch_q_value) &
        f$isoform_switch_q_value < alpha &
        abs(f$dIF) >= dIFcutoff
    ]
  )
}

enrich_list <- list()
summary_list <- list()
set_sizes <- data.frame()

for (comp in steps) {
  
  message("Processing: ", comp)
  
  #load DEXSeq models
  model_cov <- readRDS(
    sprintf(
      "dexseq/cov/analyzed_%s_dexseq_cov_reducedToSwitchGenesFALSE.rds",
      comp
    )
  )
  
  model_nocov <- readRDS(
    sprintf(
      "dexseq/nocov/analyzed_%s_dexseq_nocov_reducedToSwitchGenesFALSE.rds",
      comp
    )
  )
  
  #significant isoforms shared by both models
  both <- intersect(
    sig_ids(model_nocov),
    sig_ids(model_cov)
  )
  
  #classify alternative splicing on the full adjusted object
  sl <- analyzeAlternativeSplicing(
    model_cov,
    quiet = TRUE
  )
  
  #strict isoform-level intersection
  sl <- subsetSwitchAnalyzeRlist(
    switchAnalyzeRlist = sl,
    subset = sl$isoformFeatures$isoform_id %in% both
  )
  
  set_sizes <- rbind(
    set_sizes,
    data.frame(
      transition = labels[comp],
      isoforms_intersect = length(both),
      isoforms_in_object = length(unique(sl$isoformFeatures$isoform_id)),
      genes_in_object = length(unique(sl$isoformFeatures$gene_id))
    )
  )
  
  summary_list[[comp]] <- extractSplicingSummary(
    sl,
    splicingToAnalyze = "all",
    asFractionTotal = FALSE,
    alpha = alpha,
    dIFcutoff = dIFcutoff,
    plot = TRUE,
    returnResult = TRUE
  )
  
  dev.off()
  
  #splicing enrichment: gain vs loss
  pdf(
    file.path(out, paste0(comp, "_splicing_enrichment.pdf")),
    width = 6,
    height = 4
  )
  
  enrich_list[[comp]] <- extractSplicingEnrichment(
    sl,
    splicingToAnalyze = "all",
    alpha = alpha,
    dIFcutoff = dIFcutoff,
    plot = TRUE,
    returnResult = TRUE
  )
  
  dev.off()
  
  #genome-wide isoform usage by splicing event
  pdf(
    file.path(out, paste0(comp, "_splicing_genomewide.pdf")),
    width = 8,
    height = 6
  )
  
  extractSplicingGenomeWide(
    sl,
    featureToExtract = "isoformUsage",
    splicingToAnalyze = "all",
    alpha = alpha,
    dIFcutoff = dIFcutoff,
    plot = TRUE,
    returnResult = FALSE
  )
  
  dev.off()
}

#combine results across transitions
bind_transitions <- function(lst) {
  do.call(
    rbind,
    lapply(names(lst), function(comp) {
      x <- lst[[comp]]
      
      if (is.null(x) || nrow(x) == 0) return(NULL)
      
      data.frame(
        transition = labels[comp],
        x,
        row.names = NULL
      )
    })
  )
}

enrich_df <- bind_transitions(enrich_list)
summary_df <- bind_transitions(summary_list)

#save summary tables
write_xlsx(
  list(
    Set_sizes = set_sizes,
    Enrichment = enrich_df,
    Summary = summary_df
  ),
  file.path(out, "splicing_genomewide_intersect_tables.xlsx")
)

#overview: genes gaining or losing each splicing event
long <- rbind(
  data.frame(
    transition = enrich_df$transition,
    AStype = enrich_df$AStype,
    direction = "Gain",
    n = enrich_df$nUp
  ),
  data.frame(
    transition = enrich_df$transition,
    AStype = enrich_df$AStype,
    direction = "Loss",
    n = -enrich_df$nDown
  )
)

long$transition <- factor(
  long$transition,
  levels = labels[steps]
)

p <- ggplot(long, aes(AStype, n, fill = direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  facet_wrap(~ transition, nrow = 1) +
  scale_fill_manual(
    values = c(
      Gain = "#21908CFF",
      Loss = "#440154FF"
    ),
    name = NULL
  ) +
  labs(
    x = NULL,
    y = "Genes with a switch gaining (+) or losing (−) the event"
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

ggsave(
  file.path(out, "splicing_gain_loss_overview.pdf"),
  p,
  width = 9,
  height = 3.5
)

print(set_sizes)
