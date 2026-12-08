#Manuscript supplementary figure S1A-C
#R script for generating box plots
#updated Dec2026 to include statistics

library(ggplot2)
library(dplyr)
library(rstatix)   
library(ggpubr)    
library(clinfun)  

data <- read.csv("purity_scores_85.csv", header = TRUE)
data$classification <- factor(data$classification,
                              levels = c("NSq", "NDBE", "LGD", "HGD", "EAC"))

cols <- c("NSq" = "#984ea3", "NDBE" = "#377eb8", "LGD" = "#4daf4a",
          "HGD" = "#a65628", "EAC" = "#e41a1c")

make_plot <- function(data, var, ymin, ymax, brk) {
  
  f <- reformulate("classification", response = var)
  
  # Omnibus test + effect size
  kw  <- kruskal_test(data, f)
  eff <- kruskal_effsize(data, f)
  
  # Post-hoc: Dunn's test, BH correction across all 10 pairs
  dunn <- dunn_test(data, f, p.adjust.method = "BH")
  
  # Trend across ordered stages
  jt <- jonckheere.test(data[[var]], as.integer(data$classification),
                        alternative = "two.sided")
  
  cat("\n====", var, "====\n")
  cat("Kruskal-Wallis: H =", round(kw$statistic, 2), "df =", kw$df,
      "p =", signif(kw$p, 3), "| epsilon-squared =", round(eff$effsize, 3), "\n")
  cat("Jonckheere-Terpstra trend: p =", signif(jt$p.value, 3), "\n")
  print(as.data.frame(dunn[, c("group1", "group2", "statistic", "p", "p.adj", "p.adj.signif")]))
  
  # Bracket positions for significant pairs only
  sig <- dunn %>% filter(p.adj < 0.05)
  top  <- max(data[[var]], na.rm = TRUE)
  step <- 0.07 * (ymax - ymin)
  if (nrow(sig) > 0) {
    sig$y.position <- top + step * seq_len(nrow(sig))
    ymax <- max(ymax, max(sig$y.position) + step)
  }
  
  p <- ggplot(data, aes(classification, .data[[var]], fill = classification)) +
    geom_boxplot(alpha = 0.3, linewidth = 0.5, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1, alpha = 0.6, colour = "grey20") +
    scale_fill_manual(values = cols) +
    scale_y_continuous(breaks = brk) +
    coord_cartesian(ylim = c(ymin, ymax)) + 
    labs(x = "Classification", y = var, fill = "Classification",
         subtitle = get_test_label(kw, detailed = TRUE)) +
    theme_bw() +
    theme(legend.position = "none")
  
  if (nrow(sig) > 0) {
    p <- p + stat_pvalue_manual(sig, label = "p.adj.signif",
                                tip.length = 0.01, hide.ns = TRUE)
  }
  
  list(plot = p, dunn = dunn, kw = kw, effsize = eff, jt = jt)
}

res_immune  <- make_plot(data, "immune.ESTIMATE",   -900,   1250, seq(-900, 1250, 500))
res_stromal <- make_plot(data, "stromal.ESTIMATE", -2250,   1150, seq(-2250, 1150, 1000))
res_purity  <- make_plot(data, "purity.ESTIMATE",   0.45,      1, seq(0.45, 1, 0.1))

print(res_immune$plot)
print(res_stromal$plot)
print(res_purity$plot)

all_dunn <- bind_rows(
  res_immune$dunn  %>% mutate(score = "immune"),
  res_stromal$dunn %>% mutate(score = "stromal"),
  res_purity$dunn  %>% mutate(score = "purity")
)

write.csv(all_dunn, "dunn_posthoc_results.csv", row.names = FALSE)
