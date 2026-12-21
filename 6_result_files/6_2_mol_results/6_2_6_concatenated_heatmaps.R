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


# Render individual heatmaps before concatenation

render_heatmap <- function(p, width, height) {
  file <- tempfile(fileext = ".png")
  
  png(
    filename = file,
    width = width,
    height = height,
    units = "mm",
    res = 600,
    bg = "white"
  )
  
  print(p)
  
  dev.off()
  
  img <- png::readPNG(file, native = TRUE)
  
  unlink(file)
  
  patchwork::wrap_elements(full = grid::rasterGrob(img, interpolate = FALSE))
}


# Figure 3 individual panels

panel_A <- render_heatmap(heatmap_go_target, 160, 200)
panel_B <- render_heatmap(heatmap_hm_target, 160, 200)
panel_C <- render_heatmap(gsemerged_plot_gse_go, 160, 100)
panel_D <- render_heatmap(gsemerged_plot_gse_hm, 160, 100)


# Concatenate panels

plot_3 <- wrap_plots(
  panel_A,
  panel_B,
  panel_C,
  panel_D,
  ncol = 2,
  widths = c(1, 1),
  heights = c(4, 2)
) +
  plot_annotation(tag_levels = "A")


# Figure 4 individual panels

panel_4A <- render_heatmap(mean_heatmap_gsea_target, 164, 187.5)
panel_4B <- render_heatmap(mean_heatmap_gsea_gse, 164, 112.5)
panel_4C <- render_heatmap(mean_heatmap_gsea_hm_target, 98, 187.5)
panel_4D <- render_heatmap(mean_heatmap_gsea_hm_gse, 98, 112.5)
panel_4E <- render_heatmap(heatmap_hist_hm, 98, 300)


# Concatenate panels

plot_4 <- wrap_plots(
  A = panel_4A,
  B = panel_4B,
  C = panel_4C,
  D = panel_4D,
  E = panel_4E,
  design = "ACE
            BDE",
  widths = c(5, 3, 3),
  heights = c(5, 3)
) +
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

