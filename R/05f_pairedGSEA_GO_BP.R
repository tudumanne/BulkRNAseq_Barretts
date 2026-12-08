#This script contains the R code used to run paired gene expression and alternative splicing analysis using pairedGSEA
# Simple (unadjusted) and adjusted models
# GO Biological Process over-representation analysis (ORA)

#References:
#https://bioconductor.org/packages/3.24/bioc/vignettes/pairedGSEA/inst/doc/User-Guide.html

#load required packages
library(pairedGSEA)
library(SummarizedExperiment)
library(ggplot2)
library(openxlsx)

run_steps <- c("NSqNDBE")

cov_src  <- c("stromal", "immune")
min_cell <- 2

dir.create("pairedGSEA", showWarnings = FALSE)

strip_ver <- function(x) sub("\\..*$", "", x)


# ---- covariate binning (adjusted model only) -------------------------------

make_bins <- function(x, k) {
  brk <- unique(quantile(
    x,
    probs = seq(0, 1, length.out = k + 1),
    na.rm = TRUE
  ))
  if (length(brk) < k + 1) return(NULL)
  cut(
    x,
    breaks = brk,
    include.lowest = TRUE,
    labels = if (k == 2) c("low", "high") else c("low", "mid", "high")
  )
}


bin_covariates <- function(design, srcs) {
  for (k in c(3, 2)) {
    b <- lapply(design[srcs], make_bins, k = k)
    if (any(sapply(b, is.null))) next
    names(b) <- paste0(
      sub("\\..*$", "", srcs),
      "_bin"
    )
    cells_ok <- all(sapply(
      b,
      function(f) min(table(design$condition, f)) >= min_cell
    ))
    d <- cbind(design, as.data.frame(b))
    mm <- model.matrix(
      as.formula(paste(
        "~",
        paste(names(b), collapse = "+"),
        "+ condition"
      )),
      d
    )
    
    if (cells_ok && qr(mm)$rank == ncol(mm)) {
      return(list(
        design = d,
        k = k,
        covs = names(b)
      ))
    }
  }
  NULL
}


# ---- load GO BP gene sets ---------------------------------------------------

sets <- readRDS("pairedGSEA/GOBP_sets_orgHs317.rds")


# ---- Helper: construct SummarizedExperiment -------------------------------

make_se <- function(m, design) {
  
  cm <- m$isoformCountMatrix
  
  rownames(cm) <- cm$isoform_id
  
  cm <- round(as.matrix(cm[, design$sampleID]))
  
  map <- unique(
    m$isoformFeatures[, c("isoform_id", "gene_id")]
  )
  
  gid <- strip_ver(
    map$gene_id[match(rownames(cm), map$isoform_id)]
  )
  
  rownames(cm) <- paste0(gid, ":", rownames(cm))
  
  design$sampleID <- gsub("[- ]", "_", design$sampleID)
  colnames(cm) <- design$sampleID
  
  se <- SummarizedExperiment(
    assays = list(counts = cm),
    colData = S4Vectors::DataFrame(
      design[, c("sampleID", "condition",
                 intersect(
                   c("stromal_bin", "immune_bin"),
                   colnames(design)
                 ))],
      row.names = design$sampleID
    )
  )
  
  se
}


# ---- Run both models --------------------------------------------------------

for (comp in run_steps) {
  
  message("\n=== ", comp, " ===")
  
  # Load input data
  m <- readRDS(sprintf(
    "dexseq/cov/analyzed_%s_dexseq_cov_reducedToSwitchGenesFALSE.rds",
    comp
  ))
  
  design <- m$designMatrix
  
  cond1 <- unique(m$isoformFeatures$condition_1)
  cond2 <- unique(m$isoformFeatures$condition_2)
  
  design <- design[
    design$condition %in% c(cond1, cond2),
  ]
  
  design$condition <- as.character(design$condition)
  
  
  # ---- SIMPLE MODEL (unadjusted) ------------------------------------------
  
  message("Running simple model...")
  
  se_simple <- make_se(m, design)
  
  set.seed(500)
  
  diff_simple <- paired_diff(
    object = se_simple,
    group_col = "condition",
    sample_col = "sampleID",
    baseline = cond1,
    case = cond2,
    covariates = NULL,
    run_sva = FALSE,
    experiment_title = NULL,
    store_results = FALSE
  )
  
  
  # ---- ADJUSTED MODEL ------------------------------------------------------
  
  message("Running adjusted model...")
  
  stopifnot(all(cov_src %in% colnames(design)))
  
  b <- bin_covariates(design, cov_src)
  
  if (is.null(b)) {
    warning(comp, ": no usable covariate binning. Adjusted model skipped.")
    diff_adjusted <- NULL
  } else {
    
    se_adjusted <- make_se(m, b$design)
    
    set.seed(500)
    
    diff_adjusted <- paired_diff(
      object = se_adjusted,
      group_col = "condition",
      sample_col = "sampleID",
      baseline = cond1,
      case = cond2,
      covariates = b$covs,
      run_sva = FALSE,
      experiment_title = NULL,
      store_results = FALSE
    )
  }
  
  
  # ---- GO BP ORA -----------------------------------------------------------
  
  results <- list(
    Simple = diff_simple,
    Adjusted = diff_adjusted
  )
  
  ora_tables <- list()
  
  for (model in names(results)) {
    
    diff_res <- results[[model]]
    
    if (is.null(diff_res)) next
    
    message("Running GO BP ORA: ", model)
    
    # Filter gene sets according to genes in the analysis
    universe <- unique(diff_res$gene)
    
    n_in <- vapply(
      sets,
      function(gs) length(intersect(gs, universe)),
      numeric(1)
    )
    
    sets_filtered <- sets[n_in >= 10 & n_in <= 500]
    
    #run ORA
    ora <- paired_ora(
      paired_diff_result = diff_res,
      gene_sets = sets_filtered,
      min_size = 10,
      experiment_title = NULL
    )
    
    #export complete ORA results
    ora_tables[[model]] <- as.data.frame(ora)
    
    #generate unlabelled ORA point plot
    p <- plot_ora(
      ora,
      paired = FALSE,
      plotly = FALSE,
      cutoff = 0.05,
      lines = TRUE
    ) +
      labs(
        title = paste(
          "GO Biological Process:",
          comp,
          model
        )
      ) +
      theme_classic(base_size = 10)
    
    # Save plot
    base <- file.path(
      "pairedGSEA",
      paste0(comp, "_", tolower(model), "_GOBP")
    )
    
    ggsave(
      paste0(base, ".pdf"),
      p,
      width = 7,
      height = 6
    )
  }
  
#export as excel file
write.xlsx(ora_tables, file.path("pairedGSEA", paste0(comp, "_GOBP_ORA.xlsx")), overwrite = TRUE, asTable = TRUE)