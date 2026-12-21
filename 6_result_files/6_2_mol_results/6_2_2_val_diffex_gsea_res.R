#############################################################################
#> Script to observe differential expression and GSEA results using
#> GSE33382 expression data and merged metadata from GSE33382 and GSE21257.
#>
#> Inputs:
#>
##> Full differential expression results:
##> gsemerged_res_1v2_.csv
##> gsemerged_res_3v1_.csv
##> gsemerged_res_3v2_.csv
##>
##> Significant differential expression results:
##> gsemerged_res_sig_1v2_.csv
##> gsemerged_res_sig_3v1_.csv
##> gsemerged_res_sig_3v2_.csv
##>
##> GSEA results:
##> gsea_c1_vs_c2_GO_gsemerged.csv
##> gsea_c1_vs_c2_hm_gsemerged.csv
##> gsea_c3_vs_c1_GO_gsemerged.csv
##> gsea_c3_vs_c1_hm_gsemerged.csv
##> gsea_c3_vs_c2_GO_gsemerged.csv
##> gsea_c3_vs_c2_hm_gsemerged.csv
##>
##> gene_signature_gse
#############################################################################

library(dplyr)
library(tibble)

# Load data

gsea_c1_vs_c2_GO_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c1_vs_c2_GO_gsemerged.csv",
                                       row.names = 1)
gsea_c1_vs_c2_hm_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c1_vs_c2_hm_gsemerged.csv",
                                       row.names = 1)

gsea_c3_vs_c2_GO_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c3_vs_c2_GO_gsemerged.csv",
                                       row.names = 1)
gsea_c3_vs_c2_hm_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c3_vs_c2_hm_gsemerged.csv",
                                       row.names = 1)

gsea_c3_vs_c1_GO_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c3_vs_c1_GO_gsemerged.csv",
                                       row.names = 1)
gsea_c3_vs_c1_hm_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c3_vs_c1_hm_gsemerged.csv",
                                       row.names = 1)


res_c1_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_1v2_.csv") %>%
  column_to_rownames("X")

res_c3_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_3v2_.csv") %>%
  column_to_rownames("X")

res_c3_vs_c1_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_3v1_.csv") %>%
  column_to_rownames("X")


res_sig_c1_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_1v2_.csv") %>%
  column_to_rownames("X")

res_sig_c3_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_3v2_.csv") %>%
  column_to_rownames("X")

res_sig_c3_vs_c1_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_3v1_.csv") %>%
  column_to_rownames("X")


gene_signature_gse <- scan("output_data/gene_signature_gse.csv",
                           sep = ",",
                           what = character())

#############################################################################
#> Script to observe differential expression and GSEA results using
#> GSE33382 expression data and merged metadata from GSE33382 and GSE21257.
#>
#> Inputs:
#>
##> Full differential expression results:
##> gsemerged_res_1v2_.csv
##> gsemerged_res_3v1_.csv
##> gsemerged_res_3v2_.csv
##>
##> Significant differential expression results:
##> gsemerged_res_sig_1v2_.csv
##> gsemerged_res_sig_3v1_.csv
##> gsemerged_res_sig_3v2_.csv
##>
##> GSEA results:
##> gsea_c1_vs_c2_GO_gsemerged.csv
##> gsea_c1_vs_c2_hm_gsemerged.csv
##> gsea_c3_vs_c1_GO_gsemerged.csv
##> gsea_c3_vs_c1_hm_gsemerged.csv
##> gsea_c3_vs_c2_GO_gsemerged.csv
##> gsea_c3_vs_c2_hm_gsemerged.csv
##>
##> gene_signature_gse
#############################################################################

library(dplyr)
library(tibble)

# Load data

gsea_c1_vs_c2_GO_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c1_vs_c2_GO_gsemerged.csv",
                                       row.names = 1)
gsea_c1_vs_c2_hm_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c1_vs_c2_hm_gsemerged.csv",
                                       row.names = 1)

gsea_c3_vs_c2_GO_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c3_vs_c2_GO_gsemerged.csv",
                                       row.names = 1)
gsea_c3_vs_c2_hm_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c3_vs_c2_hm_gsemerged.csv",
                                       row.names = 1)

gsea_c3_vs_c1_GO_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c3_vs_c1_GO_gsemerged.csv",
                                       row.names = 1)
gsea_c3_vs_c1_hm_gsemerged <- read.csv("results/diffex_gsea_gse/gsea_c3_vs_c1_hm_gsemerged.csv",
                                       row.names = 1)


res_c1_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_1v2_.csv") %>%
  column_to_rownames("X")

res_c3_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_3v2_.csv") %>%
  column_to_rownames("X")

res_c3_vs_c1_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_3v1_.csv") %>%
  column_to_rownames("X")


res_sig_c1_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_1v2_.csv") %>%
  column_to_rownames("X")

res_sig_c3_vs_c2_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_3v2_.csv") %>%
  column_to_rownames("X")

res_sig_c3_vs_c1_gsemerged <- read.csv("results/diffex_gsea_gse/gsemerged_res_sig_3v1_.csv") %>%
  column_to_rownames("X")


gene_signature_gse <- scan("output_data/gene_signature_gse.csv",
                           sep = ",",
                           what = character())


# Differentially expressed genes and overlap with gene signature

## C1 VS C2 (C2 is negative LFC)

res_sig_c1_vs_c2_gsemerged

genes_in_sign_1v2 <- intersect(rownames(res_sig_c1_vs_c2_gsemerged), gene_signature_gse)


## C3 VS C2 (C2 is negative LFC)

res_sig_c3_vs_c2_gsemerged

genes_in_sign_3v2 <- intersect(rownames(res_sig_c3_vs_c2_gsemerged), gene_signature_gse)


## C3 VS C1 (C1 is negative LFC)

res_sig_c3_vs_c1_gsemerged %>%
  arrange(desc(logFC))

genes_in_sign_3v1 <- intersect(rownames(res_sig_c3_vs_c1_gsemerged), gene_signature_gse)


# GSEA results

## C1 VS C2 (C2 is negative NES)

gsea_c1_vs_c2_GO_gsemerged
gsea_c1_vs_c2_hm_gsemerged


## C3 VS C2 (C2 is negative NES)

gsea_c3_vs_c2_GO_gsemerged
gsea_c3_vs_c2_hm_gsemerged


## C3 VS C1 (C1 is negative NES)

gsea_c3_vs_c1_GO_gsemerged
gsea_c3_vs_c1_hm_gsemerged