#############################################################################
#> Script for clinical analysis of clusters in the merged GSE validation cohort
#>
#> Cluster assignments based on GSE33382 expression data
#> Survival and metastasis data available for patients matched to GSE21257
#>
#> Results saved:-------------------------------------------------------------
#>
##> Plots:
###> surv_plot_gsemerged: Kaplan Meier curve for overall survival
###> surv_plot_gsemerged_md: Kaplan Meier curve for metastasis or death
###> heat_hist: Heatmap of histologic subtypes across clusters
###> heat_huvos: Heatmap of Huvos grades across clusters
#>
##> Statistics:
###> cox_gsemerged: Cox analysis of overall survival
###> cox_gsemerged_md: Cox analysis of time to metastasis or death
###> hist_chi_sqr: Chi squared test comparing histologic subtypes across clusters
###> huvos_val_chsq: Chi squared test comparing binary Huvos response across clusters
#>
#############################################################################

# Libraries

library(patchwork)
library(ggplot2)
library(tidyr)
library(ggtree)
library(dplyr)
library(survival)
library(aplot)

source("config.R")

# Load data

metadata_gsemerged <- readRDS("output_data/metadata_gse_merged_clusters.RDS")
counts_data_gse33382 <- readRDS("output_data/counts_data_gse33382.RDS")

# Make sure clusters are a factor and relevel to 3 as reference

metadata_gsemerged$clusters <- as.factor(metadata_gsemerged$clusters)

metadata_gsemerged$clusters <- relevel(metadata_gsemerged$clusters, 3)

# Match cluster colors to factor levels for survival plots

col_scheme_km <- col_scheme[c(3, 1, 2)]



# Metastasis or death -----------------------------------------------------

# Select patients with available clinical follow-up

metadata_gsemerged_md <- metadata_gsemerged %>%
  dplyr::filter(
    !is.na(metastasis_time_21257),!is.na(metastasis_stat_21257),!is.na(survival_time_21257),!is.na(survival_stat_21257)
  ) %>%
  mutate(
    md_stat = as.integer(metastasis_stat_21257 == 1 |
                           survival_stat_21257 == 1),
    md_time = case_when(
      metastasis_stat_21257 == 1 & survival_stat_21257 == 1 ~
        pmin(metastasis_time_21257, survival_time_21257),
      metastasis_stat_21257 == 1 ~ metastasis_time_21257,
      survival_stat_21257 == 1 ~ survival_time_21257,
      TRUE ~ metastasis_time_21257
    )
  )

# Cox model for metastasis or death

cox_gsemerged_md <- survival::coxph(Surv(md_time, md_stat) ~ clusters, data = metadata_gsemerged_md)

# PH assumption

pha <- survival::cox.zph(cox_gsemerged_md)

# Fit for KM plots

fit_km <- survival::survfit(Surv(md_time, md_stat) ~ clusters, data = metadata_gsemerged_md)

# Prepare plot

surv_plot_gsemerged_md <- survminer::ggsurvplot(
  fit_km,
  data = metadata_gsemerged_md,
  pval = TRUE,
  risk.table = TRUE,
  pval.size = 1.5,
  pval.coord = p_coord,
  legend = "none",
  legend.labs = c("C3", "C1", "C2"),
  
  xlim = c(0, 250),
  break.time.by = 50,
  
  ggtheme = theme_classic(base_size = 5),
  tables.theme = theme_classic(base_size = 8),
  risk.table.fontsize = 3,
  
  size = 0.35,
  censor.size = 1.5,
  palette = col_scheme_km
)

# Add PH assumption to plot

surv_plot_gsemerged_md$plot <- surv_plot_gsemerged_md$plot +
  annotate(
    "text",
    x = 150,
    y = 0.20,
    label = paste0("PH assumption ", round(pha$table[1, 3], 2)),
    size = 1.5,
    fontface = "bold"
  ) +
  labs(title = "Validation: Metastasis or death", y = "Event-free probability") +
  theme(
    plot.title = element_text(size = 5.5, face = "bold", hjust = 0.5),
    axis.text = element_text(size = 4),
    axis.title = element_text(size = 5)
  )

# Select patients with available survival data

metadata_gsemerged_surv <- metadata_gsemerged %>%
  dplyr::filter(!is.na(survival_time_21257), !is.na(survival_stat_21257))


# Survival -----------------------------------------------------

# Cox for survival

cox_gsemerged <- survival::coxph(Surv(as.numeric(survival_time_21257), survival_stat_21257) ~ clusters, data = metadata_gsemerged_surv)

# PH asumption

pha <- survival::cox.zph(cox_gsemerged)

# Fit for KM plots

fit_km <- survival::survfit(Surv(as.numeric(survival_time_21257), survival_stat_21257) ~ clusters, data = metadata_gsemerged_surv)

# Prepare plot for survival

surv_plot_gsemerged <- survminer::ggsurvplot(
  fit_km,
  data = metadata_gsemerged_surv,
  pval = TRUE,
  risk.table = TRUE,
  pval.size = 1.5,
  pval.coord = p_coord,
  legend = "none",
  legend.labs = c("C3", "C1", "C2"),
  
  xlim = c(0, 250),
  break.time.by = 50,
  
  ggtheme = theme_classic(base_size = 5),
  tables.theme = theme_classic(base_size = 8),
  risk.table.fontsize = 3,
  
  size = 0.35,
  censor.size = 1.5,

  palette = col_scheme_km
)

# PH assumption plot
surv_plot_gsemerged$plot <- surv_plot_gsemerged$plot +
  annotate(
    "text",
    x = 150,
    y = 0.20,
    label = paste0("PH assumption ", round(pha$table[1, 3], 2)),
    size = 1.5,
    fontface = "bold"
  ) +
  labs(title = "Validation: Overall survival", y = "Survival probability") +
  theme(
    plot.title = element_text(size = 5.5, face = "bold", hjust = 0.5),
    axis.text = element_text(size = 4),
    axis.title = element_text(size = 5)
  )


# Hist sub and huvos analysis ---------------------------------------------

# Select variables from merged GSE metadata

metad_heatmap <- metadata_gsemerged %>%
  dplyr::select(clusters, hist_sub_com, huvos) %>%
  dplyr::rename(hist_sub = hist_sub_com) %>%
  mutate(
    hist_sub = as.character(hist_sub),
    hist_sub = paste0(toupper(substr(hist_sub, 1, 1)), substr(hist_sub, 2, nchar(hist_sub))),
    huvos = tolower(as.character(huvos))
  )

# Distances for dendograms in heatmap

row_hc_hist <- hclust(dist(table(metad_heatmap$hist_sub, metad_heatmap$clusters)))
col_hc_hist <- hclust(dist(t(table(metad_heatmap$hist_sub, metad_heatmap$clusters))))

# Obtain counts and proportions of hist subtype by cluster

metad_table_hist <-
  metad_heatmap %>%
  group_by(clusters) %>%
  dplyr::count(hist_sub) %>%
  ungroup() %>%
  tidyr::complete(clusters, hist_sub, fill = list(n = 0)) %>%
  group_by(hist_sub) %>%
  mutate(prop = n / sum(n))

# Initial heatmap

heat_hist <- metad_table_hist %>%
  ggplot(aes(x = clusters, y = hist_sub, fill = prop)) +
  geom_tile(color = "white",
            lwd = 0.2,
            linetype = 1) +
  theme_classic(base_size = 5) +
  theme(
    plot.title = element_text(size = 5.5, face = "bold", hjust = 0.5),
    axis.text.x = element_text(size = 4, color = "black"),
    axis.text.y = element_text(
      size = 4,
      angle = 0,
      color = "black"
    ),
    axis.title = element_text(size = 5),
    legend.title = element_text(size = 4),
    legend.text = element_text(size = 4)
  ) +
  scale_fill_gradient2(
    low = fill_col["low"],
    mid = fill_col["mid"],
    high = fill_col["high"],
    midpoint = 0.5,
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  guides(fill = guide_colourbar(
    barheight = grid::unit(12, "mm"),
    barwidth = grid::unit(2, "mm")
  )) +
  labs(x = "Clusters",
       y = "Histologic subtype",
       fill = "Proportion",
       title = "Validation: Histologic subtypes")

# Prepare dendograms

tree_right_hist <- ggtree(row_hc_hist, hang = -1) + 
  scale_x_reverse() + 
  scale_y_continuous(expand = c(0, 0))

tree_top_hist <- ggtree(col_hc_hist, hang = -1) + 
  layout_dendrogram() + 
  scale_y_reverse(expand = c(0, 0))

# Add dendograms


heat_hist <- 
  heat_hist %>% 
  insert_right(tree_right_hist, width = 0.1) %>% 
  insert_top(tree_top_hist, height = 0.1)

# Chi squared test comparing hist subtypes across clusters

set.seed(42)

hist_chi_sqr <- metad_heatmap %>%
  filter(!is.na(hist_sub), hist_sub != "Unknown") %>%
  with(table(clusters, hist_sub)) %>%
  chisq.test(simulate.p.value = TRUE, B = 10000)

# Huvos heatmap ignoring unknown

huvos_clean <- metad_heatmap %>%
  filter(huvos %in% c("1", "2", "3", "4")) %>%
  mutate(huvos = factor(huvos, levels = c("1", "2", "3", "4")),
         clusters = factor(clusters))


# Convert to binary

huvos_binary <- huvos_clean %>%
  mutate(response = ifelse(huvos %in% c("1", "2"), "Poor (<90%)", "Good (>=90%)"))

tab_binary <- table(huvos_binary$clusters, huvos_binary$response)


# Chi squared test comparing huvos between clusters

huvos_val_chsq <- chisq.test(tab_binary)


# Prepare for heatmap

metad_table_huvos <- 
  huvos_clean %>% 
  group_by(clusters) %>% 
  dplyr::count(huvos) %>% 
  ungroup() %>% 
  tidyr::complete(clusters, huvos, fill = list(n = 0)) %>%
  group_by(huvos) %>% 
  mutate(prop = n / sum(n))

# Create heatmap

# Create heatmap

heat_huvos <- metad_table_huvos %>%
  ggplot(aes(x = clusters, y = huvos, fill = prop)) +
  geom_tile(color = "white",
            lwd = 0.2,
            linetype = 1) +
  scale_fill_gradient2(
    low = fill_col["low"],
    mid = fill_col["mid"],
    high = fill_col["high"],
    midpoint = 0.5,
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  theme_classic(base_size = 5) +
  theme(
    plot.title = element_text(size = 5.5, face = "bold", hjust = 0.5),
    axis.text = element_text(size = 4, color = "black"),
    axis.title = element_text(size = 5),
    legend.title = element_text(size = 4),
    legend.text = element_text(size = 4)
  ) +
  guides(fill = guide_colourbar(
    barheight = grid::unit(12, "mm"),
    barwidth = grid::unit(2, "mm")
  )) +
  labs(x = "Clusters",
       y = "Huvos grade",
       fill = "Proportion",
       title = "Validation: Huvos grades")


saveRDS(surv_plot_gsemerged, "./results/clinical_res/surv_plot_gsemerged.RDS")
saveRDS(surv_plot_gsemerged_md, "./results/clinical_res/surv_plot_gsemerged_md.RDS")
saveRDS(cox_gsemerged, "./results/clinical_res/cox_gsemerged.RDS")
saveRDS(cox_gsemerged_md, "./results/clinical_res/cox_gsemerged_md.RDS")
saveRDS(heat_hist, "./results/clinical_res/heat_hist.RDS")
saveRDS(heat_huvos, "./results/clinical_res/heat_huvos.RDS")
saveRDS(hist_chi_sqr, "./results/clinical_res/hist_chi_sqr.RDS")
saveRDS(huvos_val_chsq, "./results/clinical_res/huvos_val_chsq.RDS")

print(surv_plot_gsemerged)
print(surv_plot_gsemerged_md)
heat_hist
heat_huvos

table(metadata_gsemerged_md$md_stat, useNA = "always")

summary(cox_gsemerged_md)

all(metadata_gsemerged_md$md_stat ==
      metadata_gsemerged_md$metastasis_stat_21257)

all(metadata_gsemerged_md$md_time ==
      metadata_gsemerged_md$metastasis_time_21257)

rm(list = ls())

gc()