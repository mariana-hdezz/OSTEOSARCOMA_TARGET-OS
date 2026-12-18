
print("all_instaled")

library(Boruta)
library(survival)
library(ranger)
library(dplyr)
library(tibble)
library(tidyr)


# Load data

fpkm_data <- readRDS("output_data/fpkm_data.RDS")
metadata_os <- readRDS("output_data/metadata_os.RDS")


# Prepare data

fpkm_data <- fpkm_data[-1,]

metadata_os_bor <- metadata_os %>% 
  dplyr::select(sample, 
                survival_stat,
                survival_time)

    # 2 patients from the previous 87 where eliminated because 
    # they didn't have survival status


boruta_df_small <-
  fpkm_data %>%
  t() %>% # Transpose
  as.data.frame() %>%
  rownames_to_column("sample") %>%
  left_join(metadata_os_bor, by = "sample") %>% # Join fpkm + metadata
  dplyr::rename(survival_status = survival_stat) %>%
  column_to_rownames("sample") %>%
  drop_na(survival_status, survival_time) #2 patients from the main 87 were eliminated when removing NAs 




# Fix any non-standard gene names 

colnames(boruta_df_small) <- make.names(colnames(boruta_df_small))

boruta_df <- boruta_df_small %>% 
  mutate(survival_status = factor(survival_status))

dim(boruta_df)


# Create surv_obj

boruta_df <- boruta_df %>% 
  as.data.frame() %>% 
  mutate(surv_obj = Surv(time = boruta_df$survival_time, event = boruta_df$survival_status)) 


# 6. Parallel Function  ---------------------------------

impRangerSurv <- function(x, y, ...) {
  temp_df <- as.data.frame(x) # 1. Combine X and Y into one dataframe for ranger, x corresponds to the gene names and y to the surv obj
  temp_df$target_surv <- y
  
  # 2. Use 'dependent.variable.name' instead of 'formula'
  # This is the "fast" interface for high-dimensional data
  
  res <- ranger::ranger(
    dependent.variable.name = "target_surv", 
    data = temp_df, # Data frame created before
    importance = "permutation", 
    num.trees = 500,            
    num.threads = 6,            # Ensure threads are passed here
    ...
  )
  return(res$variable.importance)
}

# 7. Run Parallelized Boruta ---------------------------

# Prepare clean X and Y

x_data <-  boruta_df[, setdiff(colnames(boruta_df), c("surv_obj", "survival_status", "survival_time"))]

y_data <- boruta_df$surv_obj

# log2 transformation (FPKM + 1)
x_log2 <- log2(x_data + 1)


# Genes with more than 1 count on more than 10% of patients
keep_expression <- colSums(x_data > 1) >= ceiling(0.10 * nrow(x_data))

x_log2_filtered <- x_log2 %>% 
  as.data.frame() %>% 
  dplyr::select(names(keep_expression == TRUE))


# Eliminate genes with zero variance
gene_variance <- apply(x_log2_filtered, 2, var, na.rm = TRUE)

x_log2_filtered <- x_log2_filtered[
  ,
  is.finite(gene_variance) & gene_variance > 0,
  drop = FALSE
]

# Round for reproducibility since when testing on different computers, some decimals where different on positions >15 after log transformation

x_log2_filtered <- round(x_log2_filtered, 10)

dim(x_log2_filtered)

temp_dir <- file.path(tempdir(), "boruta_iterations")

dir.create(temp_dir, recursive = TRUE, showWarnings = FALSE)

rm(list = setdiff(ls(), c("x_log2_filtered", "y_data", "impRangerSurv", "temp_dir")))

gc()

print(temp_dir)

for (i in 1:100) {
  print(i)
  
  # Run boruta
  
  set.seed(110 + i)
  
  boruta.signature <- Boruta(
    x = x_log2_filtered,
    y = y_data,
    getImp = impRangerSurv, 
    doTrace = 3,
    maxRuns = 500
  )
  
  print(y_data)
  
  boruta.signature_tent_fix <- TentativeRoughFix(boruta.signature)
  

    
  conf_genes <- names(boruta.signature$finalDecision)[boruta.signature$finalDecision == "Confirmed"]
  tent_genes <- names(boruta.signature_tent_fix$finalDecision)[boruta.signature_tent_fix$finalDecision == "Confirmed" &  boruta.signature$finalDecision == "Tentative"]
  
  
  full_obj <- boruta.signature_tent_fix

  
  iter_result <- list(
    iteration = i,
    confirmed = conf_genes,
    tentative_fixed = tent_genes,
    full_obj = boruta.signature_tent_fix
  )
  
  saveRDS(iter_result, file = file.path(temp_dir, paste0("boruta_iter_", i,".RDS")))
  
  rm(boruta.signature, boruta.signature_tent_fix, iter_result, conf_genes, tent_genes)
  gc(verbose = FALSE)
  
}

temp_files <- list.files(temp_dir, pattern = "boruta_iter_.*\\.RDS$", full.names = TRUE)

boruta_list <- vector("list", length(temp_files))
boruta_tent <- vector("list", length(temp_files))
boruta_res  <- vector("list", length(temp_files))

for (k in seq_along(temp_files)) {
  
  res <- readRDS(temp_files[k])
  
  boruta_list[[k]] <- res$confirmed
  
  boruta_tent[[k]] <- res$tentative_fixed
  
  boruta_res[[k]]  <- res$full_obj
}

saveRDS(boruta_list, "results/boruta/boruta_conf.RDS")
saveRDS(boruta_tent, "results/boruta/boruta_tent.RDS")
saveRDS(boruta_res, "results/boruta/boruta_signature.RDS")


# Delete the temporary directory and all files inside

unlink(temp_dir, recursive = TRUE)

# Verify deletion

if (!dir.exists(temp_dir)) {
  message("Temporary directory was successfully deleted.")
} else {
  warning("Temporary directory still exists")
}
