#############################################################################
#> Script for clinical analysis in TARGET-OS clusters
#> 
#> Results saved:------------------------------------------------------------------ 
#> 
##> Plots:------------------------------------------------------------------ 
###> surv_plot: Kaplan Meier curve with survival as outcome
###> surv_plot_rec: Kaplan Meier curve with recurrence as outcome
#
##> Statistics:-------------------------------------------------------------
###> summary_cox: Cox analysis of survival as outcome
###> summary_cox_rec: Cox analysis of recurrence as outcome
###> huvos_chi: Chi squared test comparing huvos grade between clusters
#
##> Accompanying plots and results (not as objects):------------------------
###> Silhouette plots
###> Silhouette mean
###> Dendogram
#>
#############################################################################

library(factoextra)
library(dplyr)
library(tidyr)
library(survival)
library(coxphf)

source("config.R")

# Load data

metadata_os <- readRDS("./output_data/metadata_os.RDS")


# Survival ----------------------------------------------------------------


metadata_os %>%
  group_by(clusters) %>%
  dplyr::count(survival_stat)

metadata_os <- 
  metadata_os %>%
  mutate(survival_time = survival_time / 30.4166667,
         time_to_first_event = time_to_first_event / 30.4166667)


metadata_os %>%
  mutate(
    survival_stat = factor(survival_stat),
    clusters = factor(clusters),
    metastasis_at_diagnosis = factor(metastasis_at_diagnosis)
  ) %>%
  tidyr::drop_na(survival_stat) %>%
  ggplot(aes(x = survival_stat, fill = factor(relapse_stat))) +
  geom_histogram(stat = "count") +
  facet_wrap( ~ clusters) + 
  scale_fill_manual(values = c("#8d79dd", "#55c3fcfb"), labels = c("FALSE" = "No relapse", "TRUE" = "Relapse")) +
  scale_x_discrete(labels = c("0" = "Alive", "1" = "Deceased")) + 
  labs(x = "Survival", y = "N. of patients", fill = "Relapse") +
  theme_classic()

metadata_os$clusters <- relevel(factor(metadata_os$clusters), 3)

col_scheme_km <- col_scheme[c(3, 1, 2)] # Match cluster colors to factor levels for survival plots

cox <- survival::coxph(
  Surv(metadata_os$survival_time, metadata_os$survival_stat) ~ clusters,
  metadata_os %>% mutate(clusters = factor(clusters))
)

summary_cox <- summary(cox)

pha <- survival::cox.zph(cox)
fit_km <- survival::survfit(Surv(metadata_os$survival_time, metadata_os$survival_stat) ~ clusters,
                            metadata_os)

surv_plot <- survminer::ggsurvplot(
  fit_km,
  data = metadata_os,
  pval = TRUE,
  risk.table = TRUE,
  pval.size = 1.5,
  pval.coord = p_coord,
  legend.labs = c("C3", "C1", "C2"),
  font.legend = 4,
  
  xlim = c(0, 200),
  break.time.by = 50,
  
  ggtheme = theme_classic(base_size = 5),
  tables.theme = theme_classic(base_size = 8),
  risk.table.fontsize = 3,
  
  size = 0.35,
  censor.size = 1.5,
  palette = col_scheme_km
)

surv_plot$plot <- surv_plot$plot +
  annotate(
    "text",
    x = 150,
    y = 0.20,
    label = paste0("PH assumption ", round(pha$table[1, 3], 2)),
    size = 1.5,
    fontface = "bold"
  ) +
  labs(title = "TARGET-OS: Overall survival", y = "Survival probability") +
  theme(
    plot.title = element_text(size = 5.5, face = "bold", hjust = 0.5),
    axis.text = element_text(size = 4),
    axis.title = element_text(size = 5)
  )




# Recurrence --------------------------------------------------------------


metadata_os %>%
  group_by(clusters) %>%
  dplyr::count(relapse_stat)

cox_rec <- survival::coxph(
  Surv(metadata_os$time_to_first_event, metadata_os$relapse_stat) ~ clusters,
  metadata_os %>% mutate(clusters = factor(clusters))
)

summary_cox_rec <- summary(cox_rec)

pha_rec <- survival::cox.zph(cox_rec)
fit_km_rec <- survival::survfit(Surv(metadata_os$time_to_first_event, metadata_os$relapse_stat) ~ clusters,
                                metadata_os)

surv_plot_rec <- survminer::ggsurvplot(
  fit_km_rec,
  data = metadata_os,
  pval = TRUE,
  risk.table = TRUE,
  pval.size = 1.5,
  pval.coord = p_coord,
  legend = "none",
  legend.labs = c("C3", "C1", "C2"),
  
  xlim = c(0, 200),
  break.time.by = 50,
  
  ggtheme = theme_classic(base_size = 5),
  tables.theme = theme_classic(base_size = 8),
  risk.table.fontsize = 3,
  
  size = 0.35,
  censor.size = 1.5,
  palette = col_scheme_km
)

surv_plot_rec$plot <- surv_plot_rec$plot +
  annotate(
    "text",
    x = 150,
    y = 0.20,
    label = paste0("PH assumption ", round(pha_rec$table[1, 3], 2)),
    size = 1.5,
    fontface = "bold"
  ) +
  labs(title = "TARGET-OS: Recurrence-free survival", y = "Survival probability") +
  theme(
    plot.title = element_text(size = 5.5, face = "bold", hjust = 0.5),
    axis.text = element_text(size = 4),
    axis.title = element_text(size = 5)
  )


# Huvos chi squared -------------------------------------------------------

huvos_meta <- metadata_os %>% 
  tidyr::drop_na(huvos_bin)

set.seed(42)

huvos_chi <- chisq.test(table(huvos_meta$huvos_bin, huvos_meta$clusters), simulate.p.value = TRUE, B = 10000)

huvos_meta_plot <- 
  huvos_meta %>% 
  group_by(clusters) %>% 
  dplyr::count(huvos_bin) %>% 
  ungroup() %>%
  tidyr::complete(clusters, huvos_bin, fill = list(n = 0)) %>%
  ggplot(aes(x = clusters, y = huvos_bin, fill = n)) +
  geom_tile(color = "white", lwd = 0.5, linetype = 1) +
  scale_fill_gradientn(
    colours = unname(fill_col[c("low", "mid", "high")]),
    limits = c(0, NA),
    breaks = seq(0, 10, 2)
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    axis.text = element_text(size = 8, color = "black"),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8)
  ) +
  labs(
    x = "Clusters",
    y = "Huvos response",
    fill = "Patients",
    title = "TARGET-OS: Huvos response"
  )

if(dir.exists("./results/clinical_res/")){
  "Directory already exists"
}else{
  dir.create("./results/clinical_res/")
}



saveRDS(cox , "./results/clinical_res/cox.RDS")
saveRDS(cox_rec , "./results/clinical_res/cox_rec.RDS")
saveRDS(surv_plot , "./results/clinical_res/surv_plot.RDS")
saveRDS(surv_plot_rec , "./results/clinical_res/surv_plot_rec.RDS")
saveRDS(huvos_chi, "./results/clinical_res/huvos_chisqr_target.RDS")
saveRDS(huvos_meta_plot, "./results/clinical_res/huvos_meta_plot.RDS")

print(surv_plot)
print(surv_plot_rec)
huvos_chi

rm(list = ls())
gc()
