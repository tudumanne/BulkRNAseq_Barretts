#Manuscript supplementary figure S5
#R script for generating violin plots showing log2 normalized counts
#updated Dec2026 to include statistics

library(ggplot2)
library(dplyr)
library(tidyverse)
library(data.table)
library(janitor)
library(rstatix)
library(ggpubr)
library(clinfun)

counts <- read.csv("normalized_counts_log.csv",
                   header = TRUE,
                   check.names = FALSE)

#remove first column (gene identifiers)
counts2 <- counts[, -1, drop = FALSE]

#transpose: rows = samples, columns = genes
counts3 <- data.table::transpose(counts2, keep.names = "sample")

counts3 <- counts3 %>%
  row_to_names(row_number = 1)

colnames(counts3)[1] <- "sample"

genelist <- read.csv("shortlisted.csv",
                     header = TRUE)

gene_cols <- unique(as.character(genelist$gene_name))

genelist_counts <- counts3 %>%
  select(all_of(c("sample", gene_cols)))

sample_categories <- read.csv("metadata_heatmap_new.csv",
                              header = TRUE,
                              check.names = FALSE)

names(sample_categories)[1] <- "sample"

genelist_counts2 <- genelist_counts %>%
  inner_join(sample_categories, by = "sample")


#disease group order
group_levels <- c("NSq", "NDBE", "LGD", "HGD", "EAC")

genelist_counts2$Classification <- factor(
  genelist_counts2$Classification,
  levels = group_levels
)

#convert expression columns to numeric
genelist_counts2[gene_cols] <- lapply(
  genelist_counts2[gene_cols],
  function(x) as.numeric(as.character(x))
)

cols <- c(
  "NSq"    = "#984ea3",
  "NDBE"     = "#377eb8",
  "LGD"    = "#4daf4a",
  "HGD"    = "#a65628",
  "EAC" = "#e41a1c"
)

make_plot <- function(data, var) {
  
  # Prepare data for this biomarker
  plot_data <- data %>%
    select(Classification, all_of(var)) %>%
    filter(!is.na(Classification),
           !is.na(.data[[var]])) %>%
    mutate(Classification = droplevels(Classification))
  
  # Formula for statistical tests
  f <- reformulate("Classification", response = var)
  
  #Kruskal-Wallis overall test
  
  kw <- kruskal_test(plot_data, f)
  
  # Effect size
  eff <- kruskal_effsize(plot_data, f)
  
  #Dunn's post-hoc test
  #BH adjustment across all pairwise comparisons
  
  dunn <- dunn_test(
    plot_data,
    f,
    p.adjust.method = "BH"
  )
  
  #Jonckheere-Terpstra trend test
  
  jt <- jonckheere.test(
    plot_data[[var]],
    as.integer(plot_data$Classification),
    alternative = "two.sided"
  )
  

sig <- dunn %>%
    filter(p.adj < 0.05)
  
if (nrow(sig) > 0) {
    
    top <- max(plot_data[[var]], na.rm = TRUE)
    
    data_range <- diff(range(plot_data[[var]], na.rm = TRUE))
    
    step <- ifelse(data_range > 0, data_range * 0.12, 0.5)
    
    sig <- sig %>%
      arrange(group1, group2) %>%
      mutate(
        y.position = top + step * seq_len(n())
      )
}

  #Create violin plot

  p <- ggplot(
    plot_data,
    aes(x = Classification,
        y = .data[[var]],
        fill = Classification)
  ) +
    
    geom_violin(
      alpha = 0.3,
      linewidth = 0.5,
      trim = FALSE
    ) +
    
    geom_boxplot(
      width = 0.1,
      alpha = 0.5,
      outlier.shape = NA
    ) +
    
    geom_jitter(
      width = 0.15,
      size = 1,
      alpha = 0.6,
      colour = "grey20"
    ) +
    
    scale_fill_manual(values = cols,
                      drop = FALSE) +
    
    labs(
      title = var,
      x = "Classification",
      y = "log2 normalised counts",
      subtitle = paste0(
        "Kruskal-Wallis p = ",
        signif(kw$p, 3),
        " | JT trend p = ",
        signif(jt$p.value, 3)
      )
    ) +
    
    theme_bw() +
    
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 9)
    )
  
  
#Add significant Dunn comparisons only
  if (nrow(sig) > 0) {
    
    p <- p +
      stat_pvalue_manual(
        sig,
        label = "p.adj.signif",
        tip.length = 0.01,
        hide.ns = TRUE,
        size = 4
      )
  }
  
# Return plot and statistical results
  return(
    list(
      plot = p,
      dunn = dunn,
      kw = kw,
      effsize = eff,
      jt = jt
    )
  )
}

#Run analysis for all shortlisted biomarkers
results <- lapply(
  gene_cols,
  function(gene) make_plot(genelist_counts2, gene))

names(results) <- gene_cols

for (gene in gene_cols) {
  print(results[[gene]]$plot)
}

#Export individual PDF plots
for (gene in gene_cols) {
  
  ggsave(
    filename = paste0(gene, ".pdf"),
    plot = results[[gene]]$plot,
    width = 5,
    height = 4,
    units = "in"
  )
}

# Export statistical results
# All Dunn pairwise comparisons
all_dunn <- bind_rows(
  lapply(names(results), function(gene) {
    results[[gene]]$dunn %>%
      mutate(biomarker = gene, .before = 1)
  })
)

write.csv(all_dunn, "Dunn_posthoc_results.csv")


# Overall Kruskal-Wallis and effect sizes
all_kw <- bind_rows(
  lapply(names(results), function(gene) {
    results[[gene]]$kw %>%
      mutate(
        biomarker = gene,
        epsilon_squared = results[[gene]]$effsize$effsize,
        .before = 1
      )
  })
)

write.csv(all_kw, "Kruskal_Wallis_results.csv")


# Jonckheere-Terpstra results
all_jt <- data.frame(
  biomarker = names(results),
  JT_statistic = sapply(results, function(x) {
    unname(x$jt$statistic)
  }),
  JT_p_value = sapply(results, function(x) {
    x$jt$p.value
  })
)

write.csv(all_jt, "Jonckheere_Terpstra_results.csv")
