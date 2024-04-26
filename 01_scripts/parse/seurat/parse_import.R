#### Parse scRNA seq - Seurat creation ####
## Script used to read raw data from mounted volume and create merged Seurat objects ##
## 26/03/24 ##

## This script runs on the NGS_SystemPipeR_AnalysisPipeline server ##

library(tidyverse)
library(Seurat)
library(dplyr)
library(stringr)
library(patchwork)

setwd(file.path("/efs", "multiomics", "git", "multiomics_scRNA_parse_evaluation"))

#### Load parse data from directory ####
data_directory <- file.path("00_data", "novogene_parse")
parse_output_dir <- file.path("/efs", "multiomics", "parse_pipeline", "novogene", "combined", "all-sample", "DGE_filtered")
merged_seurat_file_path <- file.path(data_directory, "seurat_processing", "merged_object.rds")

if(!file.exists(merged_seurat_file_path)){
    
    # Generate Seurat object #
    parse_matrix <- ReadParseBio(parse_output_dir)
    merged_seurat <- CreateSeuratObject(parse_matrix, min.cells = 100, 
                                        meta.data = file.path(parse_output_dir, "cell_metadata.csv"))
    
    cell_metadata <- read.csv(file.path(parse_output_dir, "cell_metadata.csv")) %>% 
      column_to_rownames("bc_wells")
    
    ## Add relevant metadata ## ----
    # Sorting out orig.ident #
    merged_seurat@meta.data$default_seurat_number <- merged_seurat@meta.data$orig.ident
    merged_seurat@meta.data$orig.ident <-  str_extract(row.names(merged_seurat@meta.data), "(?<=__)[^_]+$")
    Idents(merged_seurat) <- merged_seurat@meta.data$orig.ident
    
    if(all(row.names(cell_metadata) == row.names(merged_seurat@meta.data))){
      merged_seurat@meta.data <- cbind(merged_seurat@meta.data, cell_metadata)
    }
    
    # Add mitochondrial read percentage
    merged_seurat[["percent.mt"]] <-
      PercentageFeatureSet(merged_seurat, pattern = "^MT-")
    
    # Add ribosomal protein gene percentage
    merged_seurat[["percent.rb"]] <-
      PercentageFeatureSet(merged_seurat, pattern = "^RP[SL]")
    
    exp_metadata <- tibble("sample" = c("1b", "2b", "3b", "3c", "3d", "4b", "4c", "4d", "5b", "5c", "5d"),
                            "rcib10" = c(100, 0, 95, 95, 95, 90, 90, 90, 80, 80, 80),
                            "huvec" = c(0, 100, 5, 5, 5, 10, 10, 10, 20, 20, 20),
                            "target_cells" = c(10000, 10000, 2500, 5000, 10000, 2500, 5000, 10000, 2500, 5000, 10000))
    
    merged_seurat@meta.data <- 
      merged_seurat@meta.data %>% rownames_to_column("barcode") %>% left_join(exp_metadata) %>% 
      column_to_rownames("barcode") %>% 
      mutate(provider = "novogene")
    

  if(!dir.exists(file.path(data_directory, "seurat_processing"))){
    dir.create(file.path(data_directory, "seurat_processing"))
  }
  saveRDS(merged_seurat, file = merged_seurat_file_path)
}else{
  merged_seurat <- readRDS(merged_seurat_file_path)
}
