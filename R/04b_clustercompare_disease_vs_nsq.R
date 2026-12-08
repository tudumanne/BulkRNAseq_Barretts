#Supplementary figures S2C and S2D
#This script contains the R code used to run ORA analysis of MSigDB (C8 cell type signatures) and KEGG pathways.
#Input files: 
#DEG lists containing significant results (all disease stages vs NSq, |log2FC|>1 and adj.p<0.05) 
#and a list of all genes as the universe

#ORA is deterministic, so no seed is needed.

#References:
#https://yulab-smu.top/biomedical-knowledge-mining-book/

#load required packages
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(msigdbr)

#read in gene list 
data1 = read.csv("all_vs_NSq_up_sig.csv", header = TRUE)
data2 = read.csv("all_vs_NSq_down_sig.csv", header = TRUE)

#set the desired organism
organism = org.Hs.eg.db

#gene list used as the universe
genelist = read.csv("all_genes.csv", header = TRUE)

gene_list = genelist$genes

gene_list1 = data1$gene_id
gene_list2 = data2$gene_id

geneClusters <- list(
  all_up = gene_list1,
  all_down = gene_list2
)

#retrieve C8 gene sets
c8_df <- msigdbr(
  species = "Homo sapiens",
  collection = "C8"
)

c8_t2g <- unique(as.data.frame(
  c8_df[!is.na(c8_df$ensembl_gene) & c8_df$ensembl_gene != "",
        c("gs_name", "ensembl_gene")]
))

#run ORA for C8 signature
cc_c8 <- compareCluster(
  geneCluster   = geneClusters,
  fun           = "enricher",
  universe       = gene_list,
  TERM2GENE      = c8_t2g,
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "none",
  minGSSize      = 10,
  maxGSSize      = 500
)

head(as.data.frame(cc_c8))

#export as csv
write.csv(
  as.data.frame(cc_c8),
  "ORA_C8_results.csv"
)

#dotplot
dotplot(cc_c8, showCategory = 10)

ggsave("ORA_C8_dotplot.pdf", width = 10, height = 8)

#convert Ensembl IDs to Entrez IDs
to_entrez <- function(ids) {
  map <- bitr(
    unique(ids),
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = organism
  )
  map <- map[!duplicated(map$ENSEMBL), ]
  unique(map$ENTREZID)
}

geneClusters_entrez <- lapply(geneClusters, to_entrez)
universe_entrez <- to_entrez(gene_list)

#run KEGG ORA
cc_kegg <- compareCluster(
  geneCluster   = geneClusters_entrez,
  fun           = "enrichKEGG",
  universe       = universe_entrez,
  organism       = "hsa",
  keyType        = "ncbi-geneid",
  pvalueCutoff   = 0.05,
  pAdjustMethod  = "none",
  minGSSize      = 10,
  maxGSSize      = 500
)

head(as.data.frame(cc_kegg))

#export as csv
write.csv(
  as.data.frame(cc_kegg),
  "ORA_KEGG_results.csv"
)

#dotplot
dotplot(cc_kegg, showCategory = 10)

ggsave("ORA_KEGG_dotplot.pdf", width = 7, height = 8)

