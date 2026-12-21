#############################################################################
#> Script to create PCA based on the gene signature in TARGET-OS
#> and the validation cohort using merged GSE metadata.
#>
#> Inputs: vst_counts, metadata_os, gene_signature,
#> counts_data_gse33382, metadata_gse_merged_clusters, gene_signature_gse
#>
#> Results:
##> PCA plots and gene contributions to principal components
#############################################################################

library(ggplot2)
library(dplyr)
library(tibble)
library(factoextra)
library(gridExtra)
library(sigPCA)
library(RColorBrewer)
library(patchwork)

source("config.R")

# Load data

vst_counts <- readRDS("output_data/vst_counts.RDS")

metadata <- readRDS("output_data/metadata_os.RDS")

gene_signature <- scan("output_data/gene_signature.csv", sep = ",", what = character()) 

# Keep the genes in signature

vst_counts <- vst_counts[rownames(vst_counts) %in% gene_signature, ]

# Transpose for PCA

vst_counts <- t(vst_counts)

pca <- prcomp(x = vst_counts)

pca_full <- pca$x

# Join with metadata

pca_plot <- merge(pca_full, metadata %>% dplyr::select(clusters, sample) %>% tibble::column_to_rownames("sample"), by = 0) %>% 
  tibble::column_to_rownames("Row.names") %>% 
  mutate(clusters = factor(clusters))

# Eigenvalues

eigens <- get_eigenvalue(pca)

# Significant PC

sig_pc <- sigPCA::sigPCA(vst_counts)

sig_pc

# Plot

pca_plot <- 
  pca_plot %>% 
  ggplot(aes(x = PC1, y = PC2, colour = clusters)) + 
  geom_point(size = 1) + 
  labs(
    x = paste0("PC1 ",  round(eigens[1, 1], 2), "%"),
    y =   paste0("PC2 ", round(eigens[2, 1], 2), "%"),
    title = "Principal component analysis of the gene signature in TARGET-OS"
  ) +
  theme_classic(base_size = base_size) + 
  scale_color_manual(values = col_scheme) + 
  title_size


a <- fviz_contrib(pca, choice = "var", axes = 1, top = 30, fill = col_scheme[1], color = col_scheme[1], ggtheme = theme_minimal(base_size = base_size - 1)) +
  title_size


b <- fviz_contrib(pca, choice = "var", axes = 2, top = 30, fill = col_scheme[2], color = col_scheme[2], ggtheme = theme_minimal(base_size = base_size - 1)) +
  title_size

# Plot Components

components <- 
  grid.arrange(a, b, ncol = 2)


# Load validation data

counts_gse33382 <- readRDS("output_data/counts_data_gse33382.RDS")
metad_com <- readRDS("output_data/metadata_gse_merged_clusters.RDS")
gene_signature_gse <- scan("output_data/gene_signature_gse.csv",
                           sep = ",",
                           what = character())

# Keep genes in signature and patients in merged metadata

counts_gse33382 <- counts_gse33382[rownames(counts_gse33382) %in% gene_signature_gse, metad_com$geo_accession]

counts_gse33382 <- t(counts_gse33382) # Transpose for PCA

pca_gse <- prcomp(x = counts_gse33382)

pca_gse_full <- pca_gse$x

pca_gse_plot <- merge(pca_gse_full, metad_com %>% dplyr::select(clusters, geo_accession) %>% tibble::column_to_rownames("geo_accession"), by = 0) %>% 
  tibble::column_to_rownames("Row.names") %>% 
  mutate(clusters = factor(clusters))

eigens <- get_eigenvalue(pca_gse)

sig_pc <- sigPCA::sigPCA(counts_gse33382)

sig_pc

pca_gse_plot <- 
  pca_gse_plot %>% 
  ggplot(aes(x = PC1, y = PC2, colour = clusters)) + 
  geom_point(size = 1) + 
  labs(
    x = paste0("PC1 ",  round(eigens[1, 1], 2), "%"),
    y =   paste0("PC2 ", round(eigens[2, 1], 2), "%"),
    title = "Principal component analysis of gene signature in merged GSE validation"
  ) +
  theme_classic(base_size = base_size) + 
  scale_color_manual(values = col_scheme) +
  title_size


a_gse <- fviz_contrib(pca_gse, choice = "var", axes = 1, top = 30, fill = col_scheme[1], color = col_scheme[1], ggtheme = theme_minimal(base_size = base_size - 1)) +
  title_size


b_gse <- fviz_contrib(pca_gse, choice = "var", axes = 2, top = 30, fill = col_scheme[2], color = col_scheme[2], ggtheme = theme_minimal(base_size = base_size - 1)) + 
  title_size


components_gse <- 
  grid.arrange(a_gse, b_gse, ncol = 2)


supp_3 <- ((pca_plot / components) | (pca_gse_plot / components_gse)) + 
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 5))


supp_3 %>%
  ggsave(
    filename = "figures/supp_3_gsemerged.tiff",
    device = "tiff",
    dpi = 600,
    width = 140,
    height = 100,
    units = "mm",
    compression = "lzw"
  )
