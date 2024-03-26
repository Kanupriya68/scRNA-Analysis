#### Multiomics scRNA seq - Seurat creation ####
## Unintegrated clustering analysis ##
## 18/03/24 ##

library(tidyverse)
library(Seurat)
library(RColorBrewer)
library(GGally)
library(Hmisc)
library(tm)

#### Paths and loading data ####
setwd(file.path("/efs", "multiomics", "git", "multiomics_scRNA_parse_evaluation","00_data"))
data_directory <- file.path(getwd(), "10X")

merged_seurat_file_path <- file.path(data_directory, "seurat_processing", "merged_object.rds")

merged_seurat <- readRDS(merged_seurat_file_path)

#### Normalization ####
#' Visualize plots to check cutoffs '#
VlnPlot(merged_seurat, "percent.mt")
VlnPlot(merged_seurat, "nFeature_RNA")

merged_seurat_filtered <- subset(merged_seurat,
                                 subset = nFeature_RNA > 500 &
                                   nFeature_RNA < 5000 &
                                   percent.mt < 20)

# merged_seurat_filtered@meta.data$sample_name <- 
#   factor(merged_seurat_filtered@meta.data$sample_name,
#          levels = merged_seurat_filtered@meta.data %>%
#            arrange(media, day) %>%
#            pull(sample_name) %>%
#            unique)

#' Need to run Normalize data prior to CC scoring, despite SCTransform replacing 
#' - according to https://github.com/satijalab/seurat/issues/1679
#' Alternatively, can also run SCTransform twice - once prior to CellCycleScoring()
#' and once after. I have gone for the NormalizeData approach, as the authors suggested this 

merged_seurat_filtered <- NormalizeData(merged_seurat_filtered)


s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

#Joining layers as CellCycleScoring throwing error stating problem with merging layers in Seurat object
merged_seurat_filtered <- JoinLayers(merged_seurat_filtered)

merged_seurat_filtered <- CellCycleScoring(merged_seurat_filtered, 
                                           s.features = s.genes, 
                                           g2m.features = g2m.genes, 
                                           # set.ident = TRUE
)

merged_seurat_filtered <- SCTransform(merged_seurat_filtered, 
                                      vars.to.regress = c("percent.mt", "S.Score","G2M.Score"),
                                      verbose = TRUE)



#### Run PCA/UMAPs ####
merged_seurat_filtered <- RunPCA(merged_seurat_filtered)
elbow_plot_pca <- ElbowPlot(merged_seurat_filtered, ndims = 50)


merged_seurat_filtered <- RunUMAP(merged_seurat_filtered,
                                  dims = 1:50,
                                  n.neighbors = 50, #'change to larger value and see
                                  n.epochs = 10, #'put it down to 10 or 20
                                  min.dist = 0.1, #'
                                  a = 2, #'
                                  b = 1, #'
                                  spread = 0.1 #'
)

#### Graphical-based clustering ####
merged_seurat_filtered <- FindNeighbors(merged_seurat_filtered, dims = 1:50)
merged_seurat_filtered <- FindClusters(merged_seurat_filtered, 
                                       resolution = 0.05)#try values 1 kmeans clusters

merged_dr_seurat_file_path <- file.path(data_directory, "seurat_processing", "merged_dim_red_object.rds")

if(!file.exists(merged_dr_seurat_file_path)){
  saveRDS(merged_seurat_filtered, file = merged_dr_seurat_file_path)
}else{
  merged_seurat_filtered <- readRDS(merged_dr_seurat_file_path)
}
