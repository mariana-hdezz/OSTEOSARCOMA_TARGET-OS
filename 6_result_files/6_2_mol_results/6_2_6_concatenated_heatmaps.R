#############################################################################
#> Script to plot the heatmaps as in the paper
#############################################################################

library(patchwork)
library(ggplotify)
library(ggplot2)
library(dplyr)

heatmap_hm_target           <- readRDS("./results/mul_hm/heatmap_hm_target.RDS")
heatmap_go_target           <- readRDS("./results/mul_hm/heatmap_go_target.RDS")
mean_heatmap_gsea_target    <- readRDS("./results/mul_hm/mean_heatmap_gsea_target.RDS")
mean_heatmap_gsea_hm_target <- readRDS("./results/mul_hm/mean_heatmap_gsea_hm_target.RDS")
mean_heatmap_gsea_hm_gse <- readRDS("./results/mul_hm/mean_heatmap_gsea_hm_gsemerged.RDS")
mean_heatmap_gsea_gse <- readRDS("./results/mul_hm/mean_heatmap_gsea_gsemerged.RDS")
gsemerged_plot_gse_go <- readRDS("./results/mul_hm/gsemerged_plot_gse_go.RDS")
gsemerged_plot_gse_hm <- readRDS("./results/mul_hm/gsemerged_plot_gse_hm.RDS")
heatmap_hist_hm <- readRDS("./results/mul_hm/heatmap_hist_hm_gsemerged.RDS")


heatmap_hm_target <- as.ggplot(heatmap_hm_target)
heatmap_go_target <- as.ggplot(heatmap_go_target)
gsemerged_plot_gse_go <- as.ggplot(gsemerged_plot_gse_go)
gsemerged_plot_gse_hm <- as.ggplot(gsemerged_plot_gse_hm)

plot_3 <-
  (((heatmap_go_target / gsemerged_plot_gse_go) +
      patchwork::plot_layout(heights = c(4, 2))
  ) |
    ((heatmap_hm_target / gsemerged_plot_gse_hm) +
       patchwork::plot_layout(heights = c(4, 2))
    )) +
  plot_annotation(tag_levels = list(c("A", "C", "B", "D")))


mean_heatmap_gsea_hm_gse    <- as.ggplot(mean_heatmap_gsea_hm_gse   )
mean_heatmap_gsea_gse       <- as.ggplot(mean_heatmap_gsea_gse      )
mean_heatmap_gsea_target    <- as.ggplot(mean_heatmap_gsea_target   )
mean_heatmap_gsea_hm_target <- as.ggplot(mean_heatmap_gsea_hm_target)
heatmap_hist_hm             <- as.ggplot(heatmap_hist_hm            )

plot_4 <- 
  (((mean_heatmap_gsea_target / mean_heatmap_gsea_gse) + plot_layout(heights = c(5, 3))) | 
    (mean_heatmap_gsea_hm_target / mean_heatmap_gsea_hm_gse) | 
    heatmap_hist_hm) + 
  plot_layout(widths = c(5, 3, 3)) +
  plot_annotation(tag_levels = "A")



plot_3  %>%
  ggsave(
    filename = "figures/figure_3.tiff",
    device = "tiff",
    dpi = 600,
    width = 160,
    height = 150,
    units = "mm",
    compression = "lzw"
  )



plot_4  %>%
  ggsave(
    filename = "figures/figure_4.tiff",
    device = "tiff",
    dpi = 600,
    width = 180,
    height = 150,
    units = "mm",
    compression = "lzw"
  )

