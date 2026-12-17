library(dplyr)
library(tidyr)
library(ggplot2)
library(forcats)
library(patchwork)
library(tidymodels)
library(survminer)
library(broom)
library(survival)
library(Boruta)
library(cluster)
library(factoextra)

# List obtained from Boruta

vst_counts <- readRDS("./output_data/vst_counts.RDS")

metadata_os <- readRDS("./output_data/metadata_os.RDS")
boruta_list_pert <- readRDS("results/boruta/boruta_conf_pert.RDS")

tib <- list()
names <- list()

for (i in 20:50) {
  metadata_os$clusters <- NULL
  gene_signature <- total_counts_pert$Var1[1:i]
  
  # Keep only genes for clustering
  
  vst_counts_hc <- vst_counts[rownames(vst_counts) %in% gene_signature, ]
  
  # Transpose so pt in rows and geenes in columns
  
  vst_counts_hc <-
    vst_counts_hc %>%
    t()
  
  # Clustering ----------------------------------------------------------
  
  # Distance matrix between samples
  
  dist_counts <- get_dist(vst_counts_hc, method = "manhattan")
  
  # Clustering
  
  hc_counts <- hclust(dist_counts, method = "ward.D2")
  
  for (t in c(2, 3)) {
    # Clustering characteristics ------------------------------------------
    
    clusters <- cutree(hc_counts, k = t)
    
    sil <- silhouette(clusters, dist_counts)
    
    mean_sil <- mean(sil[, "sil_width"])
    
    # Create object as data frame
    
    cluster_df <- data.frame(clusters = clusters)
    
    # Assign a column named sample with the row names such that we can then merge based on that column
    
    cluster_df$sample <- rownames(vst_counts_hc)
    
    # Merge object so that in the metadata there is a column corresponding to that patients cluster
    
    metadata_os_pert <-
      metadata_os %>%
      left_join(cluster_df, by = "sample")
    
    
    metadata_os_pert %>%
      group_by(clusters) %>%
      dplyr::count(survival_stat)
    
    metadata_os_pert <-
      metadata_os_pert %>%
      mutate(
        survival_time = survival_time / 30.4166667,
        time_to_first_event = time_to_first_event / 30.4166667
      )
    
    metadata_os_pert$clusters <- relevel(factor(metadata_os_pert$clusters), 2)
    
    cox <- survival::coxph(
      Surv(
        metadata_os_pert$survival_time,
        metadata_os_pert$survival_stat
      ) ~ clusters,
      metadata_os_pert %>% mutate(clusters = factor(clusters))
    )
    
    summary_cox <- summary(cox)
    
    
    
    metadata_os_pert %>%
      group_by(clusters) %>%
      dplyr::count(relapse_stat)
    
    cox_rec <- survival::coxph(
      Surv(
        metadata_os_pert$time_to_first_event,
        metadata_os_pert$relapse_stat
      ) ~ clusters,
      metadata_os_pert %>% mutate(clusters = factor(clusters))
    )
    
    summary_cox_rec <- summary(cox_rec)
    
    if (t == 2) {
      tib[[paste0(i, "_", t)]] <- tibble(
        test = c(
          paste0("sil_", i, "_", t), 
         paste0("p_val_2v1_surv_", i, "_", t), 
         paste0("p_val_2v1_rec_", i, "_", t)
          ),
        value = c(
          mean_sil,
          summary_cox$coefficients[5],
          summary_cox_rec$coefficients[5]
        ),
        cl = c(t, t, t),
        comp = c("sil", "1v2", "1v2"),
        cond = c("sil", "surv", "rec")
      )
      
      for (e in 1:2) {
        names[[paste0(i, "_", t, "_", e)]] <-
          tibble(
            names = metadata_os_pert$sample[metadata_os_pert$clusters == e]
          ) %>% 
          mutate(comp = paste0(i, t, e),
                 r = i,
                 k = t,
                 c = e)
      }
      
    } else{
      tib[[paste0(i, "_", t)]] <-
        tibble(
          test = c(
            paste0("sil_", i, "_", t),
            paste0("p_val_2v1_surv_", i, "_", t),
            paste0("p_val_2v3_surv_", i, "_", t),
            paste0("p_val_2v1_rec_", i, "_", t),
            paste0("p_val_2v3_rec_", i, "_", t)
          ),
          value = c(
            mean_sil,
            summary_cox$coefficients[1, 5],
            summary_cox$coefficients[2, 5],
            summary_cox_rec$coefficients[1, 5],
            summary_cox_rec$coefficients[2, 5]
            
          ),
          cl = c(t, t, t, t, t),
          comp = c("sil", "1v2", "3v2", "1v2", "3v2"),
          cond = c("sil", "surv", "surv", "rec", "rec")
          
        )
      for (e in 1:3) {
        names[[paste0(i, "_", t, "_", e)]] <-
          tibble(
         names = metadata_os_pert$sample[metadata_os_pert$clusters == e]
          ) %>% 
          mutate(comp = paste0(i, t, e),
                 r = i,
                 k = t,
                 c = e)
          
      }
      
    }
    
    
  }
}

tib_bin <- 
  tib %>% 
  bind_rows()

tib_bin %>% 
  group_by(cl, comp, cond) %>% 
  summarise(median_p = median(value), n_sig = sum(value < 0.05))

name_bin <- 
  names %>% 
  bind_rows()

name_bin %>% 
  group_by(k, c) %>% 
  count(names) %>% 
  summarise(median_n = median(n), q1_n = quantile(n, 0.25), q3_n = quantile(n, 0.75), min_n = min(n), max_n = max(n), prop = (sum(n) / length(unique(name_bin$r))))
