## QC data utils for 10X QC plots
## 09/04/2024 ##

## Server instance type: r5ad.4xlarge ##

#### Libraries ####
library(ggpubr)
library(lme4)
library(tidyverse)
library(stringr)
library(Seurat)
library(scCustomize)
library(BPCells)
library(SeuratObject)
library(SeuratDisk)
library(sjPlot)
library(TidyMultiqc)

#source(file.path("01_scripts", "utils.R"))

data_directory <- file.path(file.path("00_data", "10X","seurat_processing"))

#### Data loading ####
## Load the correct UMAP data ##
if(!exists("merged_seurat_filtered")){
  merged_seurat_filtered <- readRDS(file.path(data_directory, "merged_dim_red_object.rds"))
}

#### Marker dataframe ####
if(!file.exists(file.path("00_data", "10X",  "seurat_processing", "marker_df.RDS"))){
  marker_df <-
    tibble(
      gene = c(
        "PECAM1",
        "TXNDC5",
        "WDR83OS",
        "TUSC2",
        "TXNRD2",
        "HYAL2",
        "BTBD19",
        "RNF41",
        "PDGFB",
        "DAD1",
        "TMEM44",
        "SHROOM4",
        "PKD1L1",
        "FAM43A",
        "CHST12",
        "EDN1",
        "COLGALT1",
        "B9D2",
        "YIPF3",
        "SMAD1",
        "LEO1",
        "H2AFY2",# "MACROH2A2",
        "CCDC43",
        "NKD1",
        "DNAJA2",
        "ING2",
        "TMEM198",
        "RSRC1",
        "CDC14B",
        "UBE3A",
        "GTF3C6",
        "ANP32B",
        "NACA",
        "METTL18",
        "ESF1",
        "SERPINF1",
        "ECHDC1",
        "ARHGAP5",
        "BMPR1A",
        "MAP3K2"
      ),
      expression = c(rep("positive", 20), rep("negative", 20)),
      cell_type = rep("huvec", 40)
    )
  
  pluri_markers <-
    c(
      "POU5F1",
      "ST6GAL1",
      "CD9",
      "MYC",
      "CXCL5",
      "DNMT3B",
      "EP300",
      "HESX1",
      "IDO1",
      "KLF4",
      "LIN28A",
      "NANOG",
      "SOX2",
      "TERT",
      "TRIM22"
    )
  
  marker_df <- marker_df %>%
    add_row(
      gene = pluri_markers,
      expression = rep("positive", 15),
      cell_type = rep("pluri", 15)
    )
  
  saveRDS(marker_df, file.path("00_data", "10X",  "seurat_processing", "marker_df.RDS"))
}else{
  marker_df <- readRDS(file.path("00_data", "10X",  "seurat_processing", "marker_df.RDS"))
  marker_vector <- marker_df$gene %>% unique
}

#Loading marker_df from parse reference
marker_df <- readRDS(file.path("00_data", "10X",  "seurat_processing", "marker_df.RDS"))

marker_vector <- marker_df$gene %>% unique

#### Post-QC metadata object ####
if(!file.exists(file.path("00_data", "10X",  "seurat_processing", "merged_dim_red_object.RDS"))){
  
  metadata_post_qc_df <- 
    merged_seurat_filtered@meta.data %>% 
    rownames_to_column("barcode") %>% as_tibble 
  
  umap_calculations <- merged_seurat_filtered@reductions$umap@cell.embeddings %>%
    as.data.frame %>%
    rownames_to_column("barcode") %>% as_tibble()
  
  raw_expression_markers <- 
    merged_seurat_filtered@assays$RNA$counts[marker_vector,] %>% as.data.frame() %>% 
    t() %>% 
    as.data.frame() %>% 
    rownames_to_column("barcode")
  
  metadata_post_qc_df <- left_join(metadata_post_qc_df, umap_calculations) %>% left_join(., raw_expression_markers)
  
  #metadata_post_qc_df <- metadata_post_qc_df %>% mutate(full_sample_name = ifelse(orig.ident == `1A_S1`,"100R_0H_10000"))
  metadata_post_qc_df <- metadata_post_qc_df %>% mutate(full_sample_name = case_when(str_detect(sample,"1A_S1")~"R100_H0_10000",
                                                                                     str_detect(sample,"2A_S2")~"R0_H100_10000",
                                                                                     str_detect(sample,"3A_S3")~"R95_H5_10000",
                                                                                     str_detect(sample,"4A_S4")~"R90_H10_10000",
                                                                                     str_detect(sample,"5A_S5")~"R80_H20_10000"))
  
  
  
  saveRDS(metadata_post_qc_df, file.path("00_data", "10X",  "seurat_processing", "metadata_objects","metadata_post_qc.RDS"))
}else{
  metadata_post_qc_df <- readRDS(file.path("00_data", "10X",  "seurat_processing", "metadata_post_qc.RDS"))
}

#### Pre-QC metadata object ####
if(!file.exists(file.path("00_data", "10X", "seurat_processing", "merged_object.RDS"))){
  
  metadata_pre_qc_df <- merged_seurat@meta.data %>% rownames_to_column("barcode") %>% as_tibble 
  
  metadata_pre_qc_df <- metadata_pre_qc_df %>% 
    mutate(filtered_cell = ifelse(barcode %in% (metadata_post_qc_df %>% pull(barcode)), FALSE, TRUE),
           filtered_cell = factor(filtered_cell, levels = c(TRUE, FALSE)),
           full_sample_name = case_when(str_detect(sample,"1A_S1")~"R100_H0_10000",
                                        str_detect(sample,"2A_S2")~"R0_H100_10000",
                                        str_detect(sample,"3A_S3")~"R95_H5_10000",
                                        str_detect(sample,"4A_S4")~"R90_H10_10000",
                                        str_detect(sample,"5A_S5")~"R80_H20_10000"))
  
  saveRDS(metadata_pre_qc_df, file.path("00_data", "10X","seurat_processing" ,"metadata_pre_qc.RDS"))
}else{
  metadata_pre_qc_df <- readRDS(file.path("00_data", "10X","seurat_processing" ,"metadata_pre_qc.RDS"))
}
