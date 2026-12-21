#############################################################################
#> Script to perform differential expression and GSEA stratified by histologic subtypes 
#> 
#> Steps: 
##> 
#>  
#> Inputs: metadata_gse_merged_clusters, counts_data_gse33382
#>
#> Outputs: No outputs used in further analysis
#> 
#> Results: 
##> Objects with GSEA results:
###> c1_cent_GO
###> c2_cent_hallmark
###> c3_cent_GO
###> c1_cent_hallmark
###> c2_cent_GO
###> c3_cent_hallmark
###> Heatmaps
#
#############################################################################

# Libraries

library(limma)
library(dplyr)
library(tibble)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)
library(msigdbr)

# Load data

metadata_merged <- readRDS("output_data/metadata_gse_merged_clusters.RDS")
counts_gse33382 <- readRDS("output_data/counts_data_gse33382.RDS")


# Create table

table_cluster <- table(metadata_merged$clusters, metadata_merged$hist_sub_com)

# Filter histologic subtypes that have at least 3 patients in at least 2 clusters

table_cluster <- table_cluster[, colSums(table_cluster >= 3) >= 2, drop = FALSE]

# For loop

for(t in colnames(table_cluster)) { # Filtered histologic subtypes as input for loop
  # Notice that t will be a character vector corresponding to a histologic subtype
  # This is important for when the GSEA script is sourced since it names objects based on t 
  # so the reuslt will have the hist subtype name
  
  metadata_merged_hist_sub <- metadata_merged %>%  # Keep histologic subtype selected for that loop
    filter(
      hist_sub_com == as.character(t)
    )
  

  col_data <- metadata_merged_hist_sub %>% 
    column_to_rownames("geo_accession")
  
  counts_data_difex <- counts_gse33382
  
  
  # Differential expression -----------------------------------------------
  
  # Data counts 
  
  count_data <- counts_data_difex[, colnames(counts_data_difex) %in% rownames(col_data)]
  
  # Making sure they are in the same order
  
  count_data <- count_data[, match(rownames(col_data), colnames(count_data))]
  
  all(colnames(count_data) == rownames(col_data))
  
  
  # Design based on clusters 
  
  col_data$clusters <- factor(col_data$clusters)
  
  design <- model.matrix(~ 0 + clusters, data = col_data)
  
  # Asign make.names objects as colnames
  
  colnames(design) <- make.names(colnames(design)) 
  
  
  # Fit
  
  fit <- lmFit(count_data, design)
  
  for (i in 1:3) {
    if (i == 1) {
      if (any(table_cluster[c("1", "2"), t] < 3))
        next
      
      print(t)
      print("1-2")
      
      contrast.matrix <- makeContrasts(clusters1 - clusters2, levels = design)
      
    } else if (i == 2) {
      if (any(table_cluster[c("3", "2"), t] < 3))
        next
      
      print(t)
      print("3-2")
      
      contrast.matrix <- makeContrasts(clusters3 - clusters2, levels = design)
      
    } else if (i == 3) {
      if (any(table_cluster[c("3", "1"), t] < 3))
        next
      
      print(t)
      print("3-1")
      
      contrast.matrix <- makeContrasts(clusters3 - clusters1, levels = design)
    }
    
    
    
    
    # Fit based on contrasts
    
    fit_2 <- contrasts.fit(fit, contrast.matrix)
    fit_2 <- eBayes(fit_2)
    
    # Results
    
    res <- topTable(fit_2, coef = 1, number = Inf)
    
    #  Results that correspond to a signfiicant p value and log fold change
    
    res_sig <- res %>%
      filter(adj.P.Val < 0.05 & abs(logFC) > 1.5) # 0.1
    
    if(i == 1){
      
      write.csv(res, paste0("results/diffex_gsea_gse/", t, "_hist_strat_res_1v2_gsemerged.csv"))
      
      write.csv(res_sig, paste0("results/diffex_gsea_gse/", t, "_hist_strat_res_sig_1v2_gsemerged.csv"))
      
    }else if(i == 2){
      
      write.csv(res, paste0("results/diffex_gsea_gse/", t, "_hist_strat_res_3v2_gsemerged.csv"))
      
      write.csv(res_sig, paste0("results/diffex_gsea_gse/", t, "_hist_strat_res_sig_3v2_gsemerged.csv"))
      
    }else if(i == 3){
      
      write.csv(res, paste0("results/diffex_gsea_gse/", t, "_hist_strat_res_3v1_gsemerged.csv"))
      
      write.csv(res_sig, paste0("results/diffex_gsea_gse/", t, "_hist_strat_res_sig_3v1_gsemerged.csv"))
      
    }
    
    source("7_isolated_functions/5_2_2_gsea_val.R")    
    
  }
  
  
}

rm(list = ls())

gc()
