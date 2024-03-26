
#### 10X scRNA seq - Seurat creation ####
## Script used to read raw data from mounted volume and create merged Seurat objects ##
## 18/03/24 ##

## This script Exps on the NGS_SystemPipeR_AnalysisPipeline server ##

library(tidyverse)
library(Seurat)
library(dplyr)
library(stringr)

setwd(file.path("/efs", "multiomics", "git", "multiomics_scRNA_parse_evaluation","00_data"))

#### Load 10X data from directory ####
directory_vector <- c("1A_S1", "2A_S2", "3A_S3","4A_S4","5A_S5")
output <- vector("list", length=length(directory_vector))
data_directory <- file.path("10X")

for (i in 1:length(directory_vector)){
  output[[i]] <- Read10X(file.path(data_directory, directory_vector[i]))
  output[[i]] <- CreateSeuratObject(counts = output[[i]],
                                    project = paste0(directory_vector[i]))
  output[[i]]@meta.data <-
    output[[i]]@meta.data %>%
    mutate(sample = directory_vector[i])
  print(paste(directory_vector[i], "passed"))
}

# Create merged seurat object #
merged_seurat <-
  merge(output[[1]], y = c(output[2:5]), project = "multiomics")

# Add mitochondrial read percentage
merged_seurat[["percent.mt"]] <-
  PercentageFeatureSet(merged_seurat, pattern = "^MT-")

# Add ribosomal protein gene percentage
merged_seurat[["percent.ribo"]] <-
  PercentageFeatureSet(merged_seurat, pattern = "^RP[SL]")

#### Add relevant metadata ####
# merged_seurat@meta.data <- 
#   merged_seurat@meta.data %>% 
#   mutate(sample_name = x)

merged_seurat_file_path <- file.path(data_directory, "seurat_processing", "merged_object.rds")

if(!file.exists(merged_seurat_file_path)){
  if(!dir.exists(file.path(data_directory, "seurat_processing"))){
    dir.create(file.path(data_directory, "seurat_processing"))
  }
  saveRDS(merged_seurat, file = merged_seurat_file_path)
}else{
  merged_seurat <- readRDS(merged_seurat_file_path)
}
