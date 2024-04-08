#### Multiomics scRNA seq - Seurat creation ####
## Unintegrated clustering analysis - Parse data ##
## 05/04/2024 ##

library(tidyverse)
library(Seurat)
library(RColorBrewer)
library(GGally)
library(Hmisc)
library(tm)

#### Paths and loading data ####
setwd(file.path("/efs", "multiomics", "git", "multiomics_scRNA_parse_evaluation"))
data_directory <- file.path(file.path("00_data", "parse"))

merged_seurat_file_path <- file.path(data_directory, "seurat_processing", "merged_object.rds")

if(!exists(merged_seurat)){
  merged_seurat <- readRDS(merged_seurat_file_path)  
}

#### Normalization ####
#' Visualize plots to check cutoffs '#
Idents(merged_seurat) <- merged_seurat@meta.data$sample
VlnPlot(merged_seurat, "percent.mt", alpha = 0.1)
VlnPlot(merged_seurat, "nFeature_RNA")

merged_seurat_filtered <- subset(merged_seurat,
                                 subset = nFeature_RNA > 500 &
                                   nFeature_RNA < 10000 &
                                   percent.mt < 20)

merged_seurat_filtered <- NormalizeData(merged_seurat_filtered)

s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

merged_seurat_filtered <- CellCycleScoring(merged_seurat_filtered, 
                                           s.features = s.genes, 
                                           g2m.features = g2m.genes, 
                                           # set.ident = TRUE
                                           )


merged_seurat_filtered <- FindVariableFeatures(merged_seurat_filtered)

merged_seurat_filtered <- ScaleData(merged_seurat_filtered,
                                              vars.to.regress = c("S.Score", "G2M.Score", "percent.mt"),
                                              verbose = T,
                                              features = rownames(merged_seurat_filtered))


#### Run PCA/UMAPs ####
merged_seurat_filtered <- RunPCA(merged_seurat_filtered)

elbow_plot_pca <- ElbowPlot(merged_seurat_filtered, ndims = 50)


merged_seurat_filtered <- RunUMAP(merged_seurat_filtered,
                                  dims = 1:50,
                                  n.neighbors = 50, 
                                  n.epochs = 200, #'put it down to 10 or 20
                                  min.dist = 0.01, #'
                                  spread = 1)


#### Graphical-based clustering ####
merged_seurat_filtered <- FindNeighbors(merged_seurat_filtered, dims = 1:50)
merged_seurat_filtered <- FindClusters(merged_seurat_filtered, resolution = 0.05)
merged_seurat_filtered@meta.data$seurat_clusters_0.05 <- merged_seurat_filtered@meta.data$seurat_clusters

merged_seurat_filtered <- FindClusters(merged_seurat_filtered, resolution = 0.5)
merged_seurat_filtered@meta.data$seurat_clusters_0.5 <- merged_seurat_filtered@meta.data$seurat_clusters

merged_seurat_filtered@meta.data$seurat_clusters <- merged_seurat_filtered@meta.data$seurat_clusters_0.05

merged_dr_seurat_file_path <- file.path(data_directory, "seurat_processing", "merged_dim_red_object.rds")

if(!file.exists(merged_dr_seurat_file_path)){
  saveRDS(merged_seurat_filtered, file = merged_dr_seurat_file_path)
}else{
  merged_seurat_filtered <- readRDS(merged_dr_seurat_file_path)
}
