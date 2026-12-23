
#############################################################################
#> Script to perform preprocessing steps on GSE21257 and GSE33382 
#> 
#> Inputs: None
#> 
#> Outputs: metadata_gse21257, metadata_33382, counts_data_gse21257, counts_data_gse33382, annot,
#> counts_merged, counts batch
#> 
#> The difference between counts_merged and counts batch is that the former 
#> is not batch corrected and it is used in differential expression while
#> the latter is batch corrected and it is used for mean ranked GSEA,
#> and PCA
#> 
#############################################################################

library(GEOquery)
library(dplyr)
library(tibble)
library(readr)
library(stringr)
library(hgu133a.db)
library(ggplot2)

gpl <- getGEO("GPL10295", AnnotGPL = TRUE)

annot <- Table(gpl) %>% 
  dplyr::select(ID,
                Symbol,
                Illumina_ProbeID,
                Illumina_Gene,
                GB_ACC)


#1 GSE21257 ----------------------------------------------------------------

#1.2 Counts

gset_gse21257 <- getGEO("GSE21257", GSEMatrix = TRUE)

pheno_gse21257 <- pData(gset_gse21257[[1]])

unique(pheno_gse21257$data_processing)

counts_data_norm_gse21257 <- exprs(gset_gse21257[[1]]) %>% 
  as.data.frame()

counts_data_norm_gse21257 <- counts_data_norm_gse21257[rownames(counts_data_norm_gse21257) %in% annot$ID, ]

annot_gse21257 <- annot[annot$ID %in% rownames(counts_data_norm_gse21257), ]

counts_data_gse21257 <- counts_data_norm_gse21257 %>% 
  rownames_to_column("ID") %>% 
  left_join(annot_gse21257, by = "ID") %>% 
  dplyr::select(- c(ID,
             Illumina_ProbeID,
             Illumina_Gene,
             GB_ACC
             )) 

counts_data_gse21257$var <- apply(counts_data_gse21257[, !(colnames(counts_data_gse21257) %in% "Symbol")], 1, function(i){var(i, na.rm = TRUE)})

counts_data_gse21257 <- counts_data_gse21257[!is.na(counts_data_gse21257$Symbol) & counts_data_gse21257$Symbol != "", ]

counts_data_gse21257 <- 
  counts_data_gse21257 %>% 
  group_by(Symbol) %>% 
  slice_max(order_by = var, n = 1, with_ties = FALSE) %>% 
  ungroup() %>% 
  dplyr::select(- var) %>% 
  column_to_rownames("Symbol")

#1.3 Metadata

metadata_gse21257 <- pheno_gse21257 %>%  
  mutate(age_yr = round(parse_number(as.character(characteristics_ch1)) / 12),
         gender = `gender:ch1`,
         hist_sub = tolower(`histological subtype:ch1`),
         hist_sub = gsub("^possibly ", "", hist_sub),
         hist_sub = gsub("fibroma like", "fibroma-like", hist_sub),
         tumor_loc = `tumor location:ch1`,
         huvos = `huvos grade:ch1`,
         survival_stat = ifelse(str_starts(`status:ch1`, "Deceased"), 
                                yes = 1, 
                                no = 0),
         survival_time = as.numeric(parse_number(`status:ch1`)),
         metastasis_stat = as.numeric(as.character(ifelse(`group:ch1` == "No metastases",
                                                          0,
                                                          1))),
         metastasis_time = case_when(
           metastasis_stat == 0 ~ survival_time,
           str_starts(`group:ch1`, "Metastases pr") ~ 0,
           str_starts(`group:ch1`, "Metastases at") ~ parse_number(
             ifelse(str_starts(`group:ch1`, "Metastases at"), `group:ch1`, NA_character_)
           ),
           TRUE ~ NA_real_
         ),
         response = ifelse(huvos %in% c("1", "2"), "Poor (<90%)", "Good (>=90%)"),
         cohort = "GSE21257"
         ) %>% 
  
  dplyr::select(-c(status,
                   submission_date,
                   last_update_date,
                   channel_count,
                   organism_ch1,
                   supplementary_file,
                   `contact_zip/postal_code`,
                   contact_country,
                   contact_laboratory,
                   contact_address,
                   contact_city,
                   contact_institute,
                   platform_id, data_processing,
                   description,
                   scan_protocol,
                   hyb_protocol,
                   taxid_ch1,
                   label_ch1,
                   label_protocol_ch1,
                   extract_protocol_ch1,
                   molecule_ch1,
                   contact_name,
                   supplementary_file.1,
                   data_row_count,
                   source_name_ch1,
                   characteristics_ch1.4,
                   `histological subtype:ch1`,
                   characteristics_ch1.3,
                   `huvos grade:ch1`,
                   characteristics_ch1.2,
                   `gender:ch1`,
                   characteristics_ch1,
                   characteristics_ch1.6,
                   characteristics_ch1.1,
                   `age:ch1`,
                   `tumor location:ch1`,
                   characteristics_ch1.5,
                   `status:ch1`,
                   `group:ch1`
                   
                   )
                )

#2 GSE33382 ----------------------------------------------------------------


gset_gse33382 <- getGEO("GSE33382", GSEMatrix = TRUE)

pheno_gse33382 <- pData(gset_gse33382[[1]])

unique(pheno_gse33382$data_processing)

counts_data_norm_gse33382 <- exprs(gset_gse33382[[1]]) %>% 
  as.data.frame()


counts_data_norm_gse33382 <- counts_data_norm_gse33382[rownames(counts_data_norm_gse33382) %in% annot$ID, ]

annot_gse33382 <- annot[annot$ID %in% rownames(counts_data_norm_gse33382), ]

counts_data_gse33382 <- counts_data_norm_gse33382 %>% 
  rownames_to_column("ID") %>% 
  left_join(annot_gse33382, by = "ID") %>% 
  dplyr::select(- c(ID,
             Illumina_ProbeID,
             Illumina_Gene,
             GB_ACC
  )) 

counts_data_gse33382$var <- apply(counts_data_gse33382[, !(colnames(counts_data_gse33382) %in% "Symbol")], 1, function(i){var(i, na.rm = TRUE)})

counts_data_gse33382 <- counts_data_gse33382[!is.na(counts_data_gse33382$Symbol) & counts_data_gse33382$Symbol != "", ]

counts_data_gse33382 <- 
  counts_data_gse33382 %>% 
  group_by(Symbol) %>% 
  slice_max(order_by = var, n = 1, with_ties = FALSE) %>% 
  ungroup() %>% 
  dplyr::select(- var) %>% 
  column_to_rownames("Symbol")


#2.1 Metadata

metadata_33382 <- pheno_gse33382 %>% 
  mutate(
    age = gsub("^(.*) months" , "\\1",  `age:ch1`),
    gender = factor(`gender:ch1`),
    hist_sub_com = factor(gsub(" osteosarcoma$", "" , `histological subtype:ch1`)),
    huvos = factor(`huvos grade:ch1`),
    metastasis_5y = factor(`metastasis within 5yrs:ch1`),
    tumor_loc = `tumor location:ch1`,
    tissue = `type:ch1`,
    hist_sub = ifelse(hist_sub_com == "fibroblastic MFH-like" | hist_sub_com == "fibroblastic giant cell rich" | hist_sub_com == "gibroblastic",
                          "fibroblastic",
                          as.character(hist_sub_com)),
    cohort = "GSE33382",
    response = ifelse(huvos %in% c("1", "2"), "Poor (<90%)", "Good (>=90%)"),
    metastasis_5y = case_when(
      metastasis_5y == "no"~ 0,
      metastasis_5y == "yes" ~ 1,
      is.na(metastasis_5y) ~ NA
    )
  ) %>% 
  dplyr::select(- c(
    extract_protocol_ch1,
    `matching copy number data:ch1`,
    label_ch1,
    label_protocol_ch1,
    hyb_protocol,
    scan_protocol,
    description,
    data_processing,
    contact_name,
    contact_laboratory,
    contact_institute,
    contact_address,
    contact_city,
    `contact_zip/postal_code`,
    contact_country,
    supplementary_file,
    supplementary_file.1,
    data_row_count,
    `growth protocol:ch1`,
    title,
    status,
    submission_date,
    last_update_date,
    source_name_ch1,
    channel_count,
    organism_ch1,
    characteristics_ch1.1,
    characteristics_ch1.2,
    characteristics_ch1.3,
    characteristics_ch1.4,
    characteristics_ch1.5,
    characteristics_ch1.6,
    characteristics_ch1.7,
    taxid_ch1,
    `age:ch1`,
    `gender:ch1`,
    `histological subtype:ch1`,
    `huvos grade:ch1`,
    `matching copy number data:ch1`,
    `metastasis within 5yrs:ch1`,
    `tumor location:ch1`,
    type,
    characteristics_ch1
  )) %>% 
  filter(tissue == "biopsy")

counts_data_gse33382 <- counts_data_gse33382[, colnames(counts_data_gse33382) %in% metadata_33382$geo_accession]



#3 Identification of overlapping patients and metadata match

# Identify shared ids

intersect(pheno_gse21257$geo_accession, pheno_gse33382$geo_accession)
head(pheno_gse21257$title)
head(pheno_gse33382$title)

# Extract ids of GSE33382 with biopsy to have comparable ids
ids_gse33382 <- pheno_gse33382 %>%
  filter(`type:ch1` == "biopsy") %>%
  mutate(
    patient_id = str_remove(title, "^High-grade osteosarcoma pre-chemotherapy biopsy"),
    patient_id = str_remove(patient_id, "int$"),
    patient_id = str_trim(patient_id)
  ) %>%
  dplyr::select(geo_accession, patient_id)

# Shared ids

shared_ids <- intersect(ids_gse33382$patient_id, pheno_gse21257$title)

length(shared_ids)

# Add column to gse33382 if patient is in gse21257

ids_gse33382 <- ids_gse33382 %>% 
  mutate(in_gse21257 = patient_id %in% shared_ids)

sum(ids_gse33382$in_gse21257 == TRUE)
sum(ids_gse33382$in_gse21257 == FALSE)

dim(pheno_gse21257)


# Extract raw file ids by removing GSM accessions

raw_ids_21257 <- str_remove(basename(pheno_gse21257$supplementary_file), "^GSM[0-9]+_")

raw_ids_33382 <- str_remove(basename(pheno_gse33382$supplementary_file), "^GSM[0-9]+_")

# Identify shared raw file ids

shared_raw_ids <- intersect(raw_ids_21257, raw_ids_33382)

# Search for duplicated raw file ids

anyDuplicated(raw_ids_21257)
anyDuplicated(raw_ids_33382)

# Check tissue type of shared samples

table(pheno_gse33382$`type:ch1`[raw_ids_33382 %in% shared_raw_ids])


#3.1 Match samples using raw file ids

ids_gse33382 <- ids_gse33382 %>%
  mutate(
    matching_id = raw_ids_33382[match(geo_accession, pheno_gse33382$geo_accession)],
    geo_accession_21257 = pheno_gse21257$geo_accession[match(matching_id, raw_ids_21257)],
    in_gse21257 = matching_id %in% shared_raw_ids
  )

table(ids_gse33382$in_gse21257)


# Add sample matching information to gse33382 metadata

metadata_gse_matched <- metadata_33382 %>% 
  left_join(ids_gse33382, by = "geo_accession")

nrow(metadata_33382)
nrow(metadata_gse_matched)
table(metadata_gse_matched$in_gse21257)



#3.2 Select clinical metadata from gse21257

metadata_21257_select <- metadata_gse21257 %>%
  dplyr::select(
    geo_accession,
    age_yr,
    gender,
    hist_sub,
    tumor_loc,
    huvos,
    survival_stat,
    survival_time,
    metastasis_stat,
    metastasis_time,
    response
  ) %>%
  rename_with(~ paste0(.x, "_21257"), -geo_accession)

# Add clinical data from gse21257

metadata_gse_matched <- metadata_gse_matched %>% 
  left_join(metadata_21257_select,
            by = c("geo_accession_21257" = "geo_accession"))

dim(metadata_gse_matched)

colnames(metadata_gse_matched)

table(metadata_gse_matched$in_gse21257)

anyDuplicated(metadata_gse_matched$geo_accession)

length(intersect(
  metadata_gse_matched$geo_accession,
  colnames(counts_data_gse33382)
))

setdiff(metadata_gse_matched$geo_accession,
        colnames(counts_data_gse33382))




# #4 Batch correction ----------------------------
# 
# 
#  
# metadata_cohort <- bind_rows(metadata_33382 %>% 
#               dplyr::select(geo_accession,
#                      cohort),
#             metadata_gse21257 %>% 
#               dplyr::select(geo_accession,
#                             cohort) 
#             )
# 
# 
# counts_merged <- merge(counts_data_gse33382, counts_data_gse21257, by = 0 , all = TRUE) %>% 
#   tibble::column_to_rownames("Row.names")
# 
# pca_data <- prcomp(t(counts_merged), center = TRUE, scale. = FALSE)
# 
# 
# pca_df <- as_tibble(pca_data$x) %>%
#   mutate(geo_accession = rownames(pca_data$x)) %>%
#   left_join(metadata_cohort, by = "geo_accession")
# 
# 
# ggplot(pca_df) +
#   aes(x = PC1, y = PC2, color = cohort) +
#   geom_point(size = 4, alpha = 0.8) +
#   labs(
#     title = "PCA",
#     x = "PC1",
#     y = "PC2"
#   ) +
#   theme_minimal()
# 
# counts_merged <- counts_merged[, metadata_cohort$geo_accession]
# 
# counts_batch <- limma::removeBatchEffect(counts_merged, batch = metadata_cohort$cohort)
# 
# 
# pca_data <- prcomp(t(counts_batch), center = TRUE, scale. = FALSE)
# 
# 
# pca_df <- as_tibble(pca_data$x) %>%
#   mutate(geo_accession = rownames(pca_data$x)) %>%
#   left_join(metadata_cohort, by = "geo_accession")
# 
# 
# ggplot(pca_df) +
#   aes(x = PC1, y = PC2, color = cohort) +
#   geom_point(size = 4, alpha = 0.8) +
#   labs(
#     title = "PCA",
#     x = "PC1",
#     y = "PC2"
#   ) +
#   theme_minimal()


# Save original metadata from each dataset
saveRDS(metadata_gse21257, "output_data/metadata_gse21257.RDS")
saveRDS(metadata_33382, "output_data/metadata_33382.RDS")

# Save preprocessed gene expression data and gene annotation
saveRDS(counts_data_gse21257, "output_data/counts_data_gse21257.RDS")
saveRDS(counts_data_gse33382, "output_data/counts_data_gse33382.RDS")
saveRDS(annot, "output_data/annot.RDS")

# Save sample matching information and integrated metadata
saveRDS(ids_gse33382, "output_data/ids_gse33382.RDS")
saveRDS(metadata_gse_matched, "output_data/metadata_gse_matched.RDS")






rm(list = ls())
gc()
