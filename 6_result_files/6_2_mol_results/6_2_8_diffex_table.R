

#############################################################################
#> Script to generate a table of differentially expressed genes in
#>
#>
#> TARGET-OS and the validation cohort using merged GSE metadata.
#>
#> Inputs: Significant differential expression results from
#> TARGET-OS and the merged GSE analysis.
#>
#>
#> Results:
##> Table of differentially expressed genes by cluster comparison
##> and direction of regulation.
#############################################################################

library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(flextable)

res_sig_1v2 <- read.csv("results/diffex_gsea_target/res_sig_1v2.csv")
res_sig_3v1 <- read.csv("results/diffex_gsea_target/res_sig_3v1.csv")
res_sig_3v2 <- read.csv("results/diffex_gsea_target/res_sig_3v2.csv")

res_sig_c3_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_3v2_.csv") %>%
  column_to_rownames("X")

res_sig_c3_vs_c1_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_3v1_.csv") %>%
  column_to_rownames("X")

res_sig_c1_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_1v2_.csv") %>%
  column_to_rownames("X")


# Select differentially expressed genes by comparison and log fold change
# Positive values indicate upregulation in the reference cluster


t1 <- (res_sig_1v2 %>%
         arrange(desc(log2FoldChange))) %>%
  slice(1:5, (n() - 4):n()) %>%
  mutate(
    Cluster = ifelse(log2FoldChange > 0, yes = "Upregulated", no = "Downregulated"),
    Comparison = "Cluster 1 vs Cluster 2",
    database = "TARGET-OS",
    Reference_cluster = "Cluster 1"
  ) %>%
  dplyr::select(Cluster, X, database, Reference_cluster, Comparison)


t2 <- res_sig_3v2  %>%
  arrange(desc(log2FoldChange)) %>%
  slice(1:5, (n() - 4):n()) %>%
  mutate(
    Cluster = ifelse(log2FoldChange > 0, yes = "Upregulated", no = "Downregulated"),
    Comparison = "Cluster 3 vs Cluster 2" ,
    database = "TARGET-OS"    ,
    Reference_cluster = "Cluster 3"
  ) %>%
  dplyr::select(Cluster, X, database, Reference_cluster, Comparison)

t3 <- res_sig_3v1  %>%
  arrange(desc(log2FoldChange)) %>%
  slice(1:5, (n() - 4):n()) %>%
  mutate(
    Cluster = ifelse(log2FoldChange > 0, yes = "Upregulated", no = "Downregulated"),
    Comparison = "Cluster 3 vs Cluster 1" ,
    database = "TARGET-OS"    ,
    Reference_cluster = "Cluster 3"
  ) %>%
  dplyr::select(Cluster, X, database, Reference_cluster, Comparison)


t4 <- res_sig_c1_vs_c2_gsemerged %>%
  arrange(desc(logFC)) %>%
  mutate(
    Cluster = ifelse(logFC > 0, yes = "Upregulated", no = "Downregulated"),
    Comparison = "Cluster 1 vs Cluster 2"   ,
    database = "Validation set"  ,
    Reference_cluster = "Cluster 1"
  ) %>%
  rownames_to_column("X") %>%
  dplyr::select(Cluster, X, database, Reference_cluster, Comparison)

t5 <- res_sig_c3_vs_c2_gsemerged %>%
  arrange(logFC) %>%
  slice(1:5) %>%
  mutate(
    Cluster = ifelse(logFC > 0, yes = "Upregulated", no = "Downregulated"),
    Comparison = "Cluster 3 vs Cluster 2"    ,
    database = "Validation set"    ,
    Reference_cluster = "Cluster 3"
  ) %>%
  rownames_to_column("X") %>%
  dplyr::select(Cluster, X, database, Reference_cluster, Comparison)

t6 <- res_sig_c3_vs_c1_gsemerged %>%
  arrange(desc(logFC)) %>%
  slice(1:5, (n() - 4):n()) %>%
  mutate(
    Cluster = ifelse(logFC > 0, yes = "Upregulated", no = "Downregulated"),
    Comparison = "Cluster 3 vs Cluster 1"     ,
    database = "Validation set"   ,
    Reference_cluster = "Cluster 3"
  ) %>%
  rownames_to_column("X") %>%
  dplyr::select(Cluster, X, database, Reference_cluster, Comparison)

binded <- bind_rows(t1, t2, t3, t4, t5, t6)
binded <- binded[, c("Comparison", "Reference_cluster", "Cluster", "database", "X")] %>%
  dplyr::rename("Regulation" = "Cluster", "Reference cluster" = "Reference_cluster")


binded %>%
  tidyr::pivot_wider(
    names_from = "database",
    values_from = "X",
    values_fn = ~ paste(unique(.x), collapse = ", ")
  ) %>%
  flextable() %>%
  autofit()

table(sign(res_sig_c3_vs_c2_gsemerged$logFC))


res_sig_c3_vs_c2_gsemerged[rownames(res_sig_c3_vs_c2_gsemerged) == "RHBDL2", ]