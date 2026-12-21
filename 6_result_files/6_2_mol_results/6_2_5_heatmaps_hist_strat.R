#############################################################################
#> Script to generate GSEA heatmaps stratified by histologic subtype
#> using GSE33382 expression data and merged GSE metadata
#>
#> Inputs: GSEA results from 5_2_4_hist_strat_diffex_gsea.R
#>
#> Results:
##> GO and Hallmark heatmaps for eligible cluster comparisons
##> within osteoblastic and chondroblastic subtypes
#>
#> Output: heatmap_hist_hm_gsemerged.RDS
#############################################################################

library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(ggtree)
library(aplot)
library(readr)


source("config.R")


# Load data

diffex_osteo <- list.files(path = "results/diffex_gsea_gse/",
                           pattern = "^osteoblastic_.*gsemerged\\.csv$",
                           full.names = TRUE)

diffex_chond <- list.files(path = "results/diffex_gsea_gse/",
                           pattern = "^chondroblastic_.*_3v2_gsemerged\\.csv$",
                           full.names = TRUE)

gsea_osteo <- list.files(path = "results/diffex_gsea_gse/",
                         pattern = "^gsea_.*_osteoblastic\\.csv$",
                         full.names = TRUE)

gsea_chond <- list.files(path = "results/diffex_gsea_gse/",
                         pattern = "^gsea_c3_vs_c2_.*_chondroblastic\\.csv$",
                         full.names = TRUE)

# Obtain file names

files_diffex <- c(diffex_osteo, diffex_chond)

files_gsea <- c(gsea_osteo, gsea_chond)

# Keep file names without directory and extension

names(files_diffex) <- tools::file_path_sans_ext(basename(files_diffex))

names(files_gsea) <- tools::file_path_sans_ext(basename(files_gsea))


# Read the differential expression files

diffex <- lapply(files_diffex, function(i) {
  read.csv(i) %>%
    column_to_rownames("X")
  
})

# Read the GSEA  files

gsea <- lapply(files_gsea, function(i) {
  read.csv(i) %>%
    column_to_rownames("X")
  
})

# Create unique objects for each element in the list of results

for (i in seq_along(diffex)) {
  name <- names(diffex)[[i]]
  obj <- diffex[[i]]
  assign(name, obj)
}


for (i in seq_along(gsea)) {
  name <- names(gsea)[[i]]
  obj <- gsea[[i]]
  assign(name, obj)
}

# Create dataframe with points of interest

c1vc2_osteoblastic <-
  data.frame(path = gsea_c1_vs_c2_GO_osteoblastic$Description,
             c1vc2_osteoblastic = gsea_c1_vs_c2_GO_osteoblastic$NES)

c3vc1_osteoblastic <-
  data.frame(path = gsea_c3_vs_c1_GO_osteoblastic$Description,
             c3vc1_osteoblastic = gsea_c3_vs_c1_GO_osteoblastic$NES)

c3vc2_osteoblastic <-
  data.frame(path = gsea_c3_vs_c2_GO_osteoblastic$Description,
             c3vc2_osteoblastic = gsea_c3_vs_c2_GO_osteoblastic$NES)

c3vc2_chondroblastic <-
  data.frame(path = gsea_c3_vs_c2_GO_chondroblastic$Description,
             c3vc2_chondroblastic = gsea_c3_vs_c2_GO_chondroblastic$NES)


object_name <- c(
  "c1vc2_osteoblastic",
  "c3vc1_osteoblastic",
  "c3vc2_osteoblastic",
  "c3vc2_chondroblastic"
)

merge1 <- c1vc2_osteoblastic

# For loop to merge results

for (i in seq_along(object_name)[-1]) {
  obj <- get(object_name[i])
  
  merge1 <- merge(merge1, obj, by = "path", all = TRUE)
  
}

merge1[is.na(merge1)] <- 0 # NAs to 0s




# Calculate distances for dendogram

row_go <- hclust(dist(merge1 %>%
                        column_to_rownames("path")))
col_go <- hclust(dist(t(merge1 %>%
                          column_to_rownames("path"))))

# Dendograms

tree_right_go <- ggtree(row_go) +
  scale_x_reverse() +
  scale_y_continuous(expand = c(0, 0))

tree_top_go <- ggtree(col_go, hang = -1) +
  layout_dendrogram() +
  scale_y_reverse(expand = c(0, 0))


heat_obj_hist <- merge1 %>%
  pivot_longer(
    cols = all_of(object_name),
    names_to = "comparison",
    values_to = "NES"
  )


heatmap_hist <-
  heat_obj_hist %>%
  ggplot(aes(x = comparison, y = path, fill = NES)) +
  geom_tile() +
  theme_classic() +
  scale_fill_distiller(palette = "Spectral")


heatmap_hist %>%
  insert_right(tree_right_go, width = 0.1) %>%
  insert_top(tree_top_go, height = 0.1)


# Hallmark results

c1_vs_c2_hm_osteoblastic <-
  data.frame(path = gsea_c1_vs_c2_hm_osteoblastic$Description,
             c1_vs_c2_hm_osteoblastic = gsea_c1_vs_c2_hm_osteoblastic$NES)

c3_vs_c1_hm_osteoblastic <-
  data.frame(path = gsea_c3_vs_c1_hm_osteoblastic$Description,
             c3_vs_c1_hm_osteoblastic = gsea_c3_vs_c1_hm_osteoblastic$NES)

c3_vs_c2_hm_osteoblastic <-
  data.frame(path = gsea_c3_vs_c2_hm_osteoblastic$Description,
             c3_vs_c2_hm_osteoblastic = gsea_c3_vs_c2_hm_osteoblastic$NES)

c3_vs_c2_hm_chondroblastic <-
  data.frame(path = gsea_c3_vs_c2_hm_chondroblastic$Description,
             c3_vs_c2_hm_chondroblastic = gsea_c3_vs_c2_hm_chondroblastic$NES)


object_name2 <- c(
  "c1_vs_c2_hm_osteoblastic",
  "c3_vs_c1_hm_osteoblastic",
  "c3_vs_c2_hm_osteoblastic",
  "c3_vs_c2_hm_chondroblastic"
)

merge2 <- c1_vs_c2_hm_osteoblastic

for (i in seq_along(object_name2)[-1]) {
  obj <- get(object_name2[i])
  
  merge2 <- merge(merge2, obj, by = "path", all = TRUE)
  
}

merge2[is.na(merge2)] <- 0




# Calculate distances for dendogram

row_go <- hclust(dist(merge2 %>%
                        column_to_rownames("path")))
col_go <- hclust(dist(t(merge2 %>%
                          column_to_rownames("path"))))

# Dendograms

tree_right_go <- ggtree(row_go) +
  scale_x_reverse() +
  scale_y_continuous(expand = c(0, 0))

tree_top_go <- ggtree(col_go, hang = -1) +
  layout_dendrogram() +
  scale_y_reverse(expand = c(0, 0))


heat_obj_hist <- merge2 %>%
  pivot_longer(
    cols = all_of(object_name2),
    names_to = "comparison",
    values_to = "NES"
  )


heatmap_hist <-
  heat_obj_hist %>%
  ggplot(aes(x = comparison, y = path, fill = NES)) +
  geom_tile() +
  labs(title = "Histologic subtypes: Hallmarks") +
  theme(
    axis.text.y = element_text(size = text_size - 1),
    legend.position = "none",
    plot.title = element_text(size = text_size)
  ) +
  scale_fill_gradient2(
    low = fill_col["low"],
    mid = fill_col["mid"],
    high = fill_col["high"],
    midpoint = 0,
    limits = c(-4, 4)
  ) +
  scale_x_discrete(
    labels = c(
      "c1_vs_c2_hm_osteoblastic"   = "C1 vs C2 Osteoblastic",
      "c3_vs_c1_hm_osteoblastic"   = "C3 vs C1 Osteoblastic",
      "c3_vs_c2_hm_osteoblastic"   = "C3 vs C2 Osteoblastic",
      "c3_vs_c2_hm_chondroblastic" = "C3 vs C2 Chondroblastic"
    )
  ) +
  legend +
  theme(
    axis.text.x = element_text(
      size = 6,
      angle = 90,
      hjust = 1
    ),
    axis.text.y = element_text(size = 6, color = "black"),
    plot.title = element_text(size = 9, face = "bold"),
    axis.ticks = element_blank()
  ) +
  scale_y_discrete(
    labels = function(x) {
      gsub("_", " ", sub("^HALLMARK_", "", x))
    }
  )


# Show NES legend for Figure 4

heatmap_hist <- heatmap_hist +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  ) +
  guides(fill = guide_colourbar(
    barheight = grid::unit(40, "mm"),
    barwidth = grid::unit(5, "mm")
  ))


# Combine heatmap and dendrograms

heatmap_hist_hm <-
  heatmap_hist %>%
  insert_right(tree_right_go, width = 0.1) %>%
  insert_top(tree_top_go, height = 0.1)


saveRDS(heatmap_hist_hm,
        "results/mul_hm/heatmap_hist_hm_gsemerged.RDS")

print(rbind(Figure_4E = range(as.matrix(merge2[, -1]), na.rm = TRUE)))


rm(list = ls())
gc()
