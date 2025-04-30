## DoubletFinder prediction ##
## Script used to predict doublets on raw CellRanger Seurat objects ##
## 17/06/2024 ##

library(Seurat)
library(dplyr)
library(DoubletFinder)
library(tibble)

#### Paths and loading data ####
setwd(file.path("/efs", "multiomics", "git", "multiomics_scRNA_parse_evaluation","00_data"))
data_directory <- file.path(getwd(), "10X")


merged_seurat_file_path <- file.path(data_directory, "seurat_processing", "merged_dim_red_object.rds")

merged_seurat_10x <- readRDS(merged_seurat_file_path)

#Read pre qc 10X data
metadata_pre_qc_df <- readRDS(file.path(data_directory, "seurat_processing", "metadata_objects","metadata_pre_qc.RDS"))

#Filter out low quality cells
merged_seurat_10x <- subset(merged_seurat_10x,
                                     subset = nFeature_RNA > 500 &
                                       nFeature_RNA < 5000 &
                                       percent.mt < 20)


## Find optimal parameters ##
sweep_list <- paramSweep(merged_seurat_10x, PCs = 1:20, sct = FALSE)
sweep_list <- summarizeSweep(sweep_list, GT = FALSE)
bcmvn <- find.pK(sweep_list)

bcmvn.max <- bcmvn[which.max(bcmvn$BCmetric),]
optimal.pk <- bcmvn.max$pK
optimal.pk <- as.numeric(levels(optimal.pk))[optimal.pk]

ncells <- ncol(merged_seurat_10x)
percent_doublets <- ncells/5976/100

nExp_poi <- round(percent_doublets*nrow(merged_seurat_10x@meta.data)) #Assuming 8% doublets in 10000 cell count

doublet_df <- doubletFinder(merged_seurat_10x,
              PCs = 1:10,
              pN = 0.25,
              pK = 0.09,
              nExp = nExp_poi,
              reuse.pANN = FALSE,
              sct = FALSE)

doublet_df_file_path <- file.path(data_directory, "seurat_processing", "doublet_df.rds")

if(!file.exists(doublet_df_file_path)){
  saveRDS(doublet_df, file = doublet_df_file_path)
}else{
  doublet_df <- readRDS(doublet_df_file_path)
}

#Rename samples as per cell proportion type
doublet_df@meta.data <- doublet_df@meta.data %>%
  rename(doublet = DF.classifications_0.25_0.09_3825)%>% #might need to change column name as it is a new name after running doubletfinder
  mutate(is_doublet = ifelse(doublet == "Doublet", TRUE, FALSE))%>%
  mutate(full_sample_name = case_when(str_detect(sample,"1A_S1")~"R0_H100_10000",
                                  str_detect(sample,"2A_S2")~"R100_H0_10000",
                                  str_detect(sample,"3A_S3")~"R80_H20_10000",
                                  str_detect(sample,"4A_S4")~"R90_H10_10000",
                                  str_detect(sample,"5A_S5")~"R95_H5_10000"))
#Plot
#### ggplot standard style theme 
standard_theme <-  theme(
  axis.title = element_text(face = "bold"),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  strip.background = element_rect(fill = "#f7f7f7"),
  legend.title = element_text(face = "bold"),
  plot.title = element_text(face = "bold"),
  strip.text = element_text(face = "bold")
)

qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo")
high_thresholds <- c(10000, NA, 20, NA)
low_thresholds <- c(500, NA, NA, NA)

doublet_bp <- 
  map(qc_features, function(feature) {
    ggplot(doublet_df@meta.data,
           aes(x = full_sample_name, y = !!sym(feature), fill = full_sample_name)) +
      geom_boxplot(outlier.shape = NA) +
      geom_point(data = doublet_df@meta.data %>% filter(is_doublet),
                 alpha = 0.05,
                 position = position_jitterdodge(), 
                 color = "red") + 
      geom_point(data = doublet_df@meta.data %>% filter(!is_doublet),
                 shape = '.', alpha = 0.025,
                 position = position_jitterdodge(),
                 color = "black") + 
      theme_classic() +
      xlab("Samples") + ylab(feature) +
      scale_fill_viridis_d("Samples")+
      standard_theme
  })

p1 <- doublet_bp[[1]]  + ylab("Number of Genes per cell") +
  geom_hline(yintercept = 5000, color = "red", linetype = "dashed") + 
  geom_hline(yintercept = 500, color = "red", linetype = "dashed") +
  scale_y_continuous(limits = c(0, 6000), breaks = seq(0, 6000, 500))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("10X")

p2 <- doublet_bp[[2]] + ylab("Number of UMIs per cell") + 
  scale_y_continuous(limits = c(0, 20000), breaks = seq(0, 20000, 2500))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("10X")

p3 <- doublet_bp[[3]] + ylab("Mitochondrial read percentage (%)") + 
  geom_hline(yintercept = 20, color = "red", linetype = "dashed") +
  scale_y_continuous(limits = c(0, 25), breaks = seq(0, 25, 5))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("10X")

p4 <- doublet_bp[[4]] + ylab("Ribosomal read percentage (%)") + 
  scale_y_continuous(limits = c(0, 50), breaks = seq(0, 50, 10))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  scale_y_continuous(limits = c(0, 30), breaks = seq(0, 30, 10))+
  ggtitle("10X")

ggarrange(p1,p2, common.legend = TRUE, legend = "right")
ggarrange(p3,p4, common.legend = TRUE, legend = "right")

#Filter out doublets

doublet_filtered_metadata_10X <- doublet_df@meta.data %>% filter(!is_doublet)
doublet_filtered_metadata_10X$barcode <- rownames(doublet_filtered_metadata_10X)

#10X filtered data
metadata_file_path_10X <- file.path(data_directory, "seurat_processing","metadata_objects","metadata_doublet_df.RDS")

if(!file.exists(metadata_file_path_10X)){
  saveRDS(doublet_filtered_metadata_10X, file = metadata_file_path_10X)
}else{
  doublet_filtered_metadata_10X <- readRDS(metadata_file_path_10X)
}

#Plot QC
cell_count_df <- 
  doublet_filtered_metadata_10X %>% 
  group_by(full_sample_name) %>%
  summarise(count = n()) %>% 
  ungroup %>%
  mutate(target_cells = 10000)

cc_post_doublet <- ggplot(cell_count_df) +
  geom_bar(aes(x = full_sample_name, 
               y = count,
               fill = full_sample_name),
           colour = "black",
           stat = "identity") +
  geom_errorbar(aes(x = full_sample_name,
                    ymin = target_cells,
                    ymax = target_cells),
                linetype = "dashed",
                colour = "red") +
  theme_bw() +
  ylab("Cell count") + xlab("Samples") +
  scale_fill_viridis_d("Samples") +
  standard_theme+
  theme(axis.text.x = element_text(angle = 90, size=8))

cc_post_doublet <- cc_post_doublet + ylim(0,15000) + ggtitle("10X Post Doublet removal")

#Import 10X qc plots 
data_directory_10x <- file.path(getwd(), "10X")
qc_plot_file_path <- file.path(data_directory_10x, "seurat_processing", "cc_pre_10x.rds")
cc_pre_10x <- readRDS(qc_plot_file_path)
cc_pre_10x <- cc_pre_10x + xlab("Samples") + scale_fill_viridis_d("Samples")


qc_plot_file_path <- file.path(data_directory_10x, "seurat_processing", "cc_post_10x.rds")
cc_post_10x <- readRDS(qc_plot_file_path)
cc_post_10x <- cc_post_10x + xlab("Samples") + scale_fill_viridis_d("Samples")

ggarrange(cc_pre_10x, cc_post_10x, cc_post_doublet ,common.legend = TRUE, legend = "right",
          nrow = 1, ncol = 3)

##############################################################################################
#Parse doublet prediction#################

data_directory_parse <- file.path(getwd(), "parse")
merged_seurat_file_path_parse <- file.path(data_directory_parse, "seurat_processing", "merged_dim_red_object.rds")

merged_seurat_parse <- readRDS(merged_seurat_file_path_parse)

#Filter out low quality cells
merged_seurat_parse <- subset(merged_seurat_parse,
                              subset = nFeature_RNA > 500 &
                                nFeature_RNA < 10000 &
                                percent.mt < 20)

## Find optimal parameters ##
sweep_list_parse <- paramSweep(merged_seurat_parse, PCs = 1:20, sct = FALSE)
sweep_list_parse <- summarizeSweep(sweep_list_parse, GT = FALSE)
bcmvn_parse <- find.pK(sweep_list_parse)

bcmvn.max_parse <- bcmvn_parse[which.max(bcmvn_parse$BCmetric),]
optimal.pk_parse <- bcmvn.max_parse$pK
optimal.pk_parse <- as.numeric(levels(optimal.pk_parse))[optimal.pk_parse]

ncells_parse <- ncol(merged_seurat_parse)
percent_doublets_parse <- ncells_parse/31250/100 #need to calculate this

nExp_poi_parse <- round(percent_doublets_parse*nrow(merged_seurat_parse@meta.data)) 

doublet_df_parse <- doubletFinder(merged_seurat_parse,
                            PCs = 1:10,
                            pN = 0.25,
                            pK = 0.09,
                            nExp = nExp_poi_parse,
                            reuse.pANN = FALSE,
                            sct = FALSE)

data_directory <- file.path(getwd(), "parse")
doublet_df_file_path_parse <- file.path(data_directory, "seurat_processing", "doublet_df_parse.rds")

if(!file.exists(doublet_df_file_path_parse)){
  saveRDS(doublet_df_parse, file = doublet_df_file_path_parse)
}else{
  doublet_df_parse <- readRDS(doublet_df_file_path_parse)
}

#Rename samples as per cell proportion type
doublet_df_parse@meta.data <- doublet_df_parse@meta.data %>%
  rename(doublet = DF.classifications_0.25_0.09_1318)%>% #might need to change column name as it is a new name after running doubletfinder
  mutate(is_doublet = ifelse(doublet == "Doublet", TRUE, FALSE))%>%
  mutate(full_sample_name = case_when(str_detect(sample,"1b")~"R0_H100_10000",
                                      str_detect(sample,"2b")~"R100_H0_10000",
                                      str_detect(sample,"3b")~"R80_H20_10000",
                                      str_detect(sample,"3c")~"R80_H20_2500",
                                      str_detect(sample,"3d")~"R80_H20_5000",
                                      str_detect(sample,"4b")~"R90_H10_10000",
                                      str_detect(sample,"4c")~"R90_H10_2500",
                                      str_detect(sample,"4d")~"R90_H10_5000",
                                      str_detect(sample,"5b")~"R95_H5_10000",
                                      str_detect(sample,"5c")~"R95_H5_2500",
                                      str_detect(sample,"5d")~"R95_H5_5000"))

#Plot
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb")
high_thresholds <- c(10000, NA, 20, NA)
low_thresholds <- c(500, NA, NA, NA)

doublet_bp_parse <- 
  map(qc_features, function(feature) {
    ggplot(doublet_df_parse@meta.data,
           aes(x = full_sample_name, y = !!sym(feature), fill = full_sample_name)) +
      geom_boxplot(outlier.shape = NA) +
      geom_point(data = doublet_df_parse@meta.data %>% filter(is_doublet),
                 alpha = 0.05,
                 position = position_jitterdodge(), 
                 color = "red") + 
      geom_point(data = doublet_df_parse@meta.data %>% filter(!is_doublet),
                 shape = '.', alpha = 0.025,
                 position = position_jitterdodge(),
                 color = "black") + 
      theme_classic() +
      xlab("Samples") + ylab(feature) +
      scale_fill_viridis_d("Samples")+
      standard_theme
  })

q1 <- doublet_bp_parse[[1]]  + ylab("Number of Genes per cell") +
  geom_hline(yintercept = 10000, color = "red", linetype = "dashed") + 
  geom_hline(yintercept = 500, color = "red", linetype = "dashed") +
  scale_y_continuous(limits = c(0, 10000), breaks = seq(0, 10000, 1000))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("Parse")

q2 <- doublet_bp_parse[[2]] + ylab("Number of UMIs per cell") + 
  scale_y_continuous(limits = c(0, 20000), breaks = seq(0, 20000, 2500))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("Parse")

q3 <- doublet_bp_parse[[3]] + ylab("Mitochondrial read percentage (%)") + 
  geom_hline(yintercept = 20, color = "red", linetype = "dashed") +
  scale_y_continuous(limits = c(0, 25), breaks = seq(0, 25, 5))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("Parse")

q4 <- doublet_bp_parse[[4]] + ylab("Ribosomal read percentage (%)") + 
  scale_y_continuous(limits = c(0, 50), breaks = seq(0, 50, 10))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  scale_y_continuous(limits = c(0, 30), breaks = seq(0, 30, 10))+
  ggtitle("Parse")

#ggarrange(p1,q1, common.legend = FALSE, legend = "right")
#ggarrange(p2,q2, common.legend = FALSE, legend = "right")
#ggarrange(p3,q3, common.legend = FALSE, legend = "right")
#ggarrange(p4,q4, common.legend = FALSE, legend = "right")

#Plot doublets in seurat clusters
s1 <- DimPlot(doublet_df, group.by = 'doublet')+
  ggtitle("10X - 8%")

s2 <- DimPlot(doublet_df_parse, group.by = 'doublet')+
  ggtitle("Parse - 2.05%")

s3 <- DimPlot(doublet_df_novogene, group.by = 'doublet')+
  ggtitle("Novogene Parse - 2.05%")

ggarrange(s1,s2,s3, common.legend = TRUE, legend = "right", ncol = 3, nrow = 1)

doublet_filtered_metadata_parse <- doublet_df_parse@meta.data %>% filter(!is_doublet)
doublet_filtered_metadata_parse$barcode <- rownames(doublet_filtered_metadata_parse)

#10X filtered data
metadata_file_path_parse <- file.path(data_directory_parse, "seurat_processing","metadata_objects","doublet_filtered_parse_metadata.rds")

if(!file.exists(metadata_file_path_parse)){
  saveRDS(doublet_filtered_metadata_parse, file = metadata_file_path_parse)
}else{
  doublet_filtered_metadata_parse <- readRDS(metadata_file_path_parse)
}

##############################################################################################
#Novogene doublet prediction#################

data_directory_novogene <- file.path(getwd(), "novogene_parse")
merged_seurat_file_path_novogene <- file.path(data_directory_novogene, "seurat_processing", "merged_dim_red_object.rds")

merged_seurat_novogene <- readRDS(merged_seurat_file_path_novogene)

#Filter out low quality cells
merged_seurat_novogene <- subset(merged_seurat_novogene,
                              subset = nFeature_RNA > 500 &
                                nFeature_RNA < 10000 &
                                percent.mt < 20)

## Find optimal parameters ##
sweep_list_novogene <- paramSweep(merged_seurat_novogene, PCs = 1:20, sct = FALSE)
sweep_list_novogene <- summarizeSweep(sweep_list_novogene, GT = FALSE)
bcmvn_novogene <- find.pK(sweep_list_novogene)

bcmvn.max_novogene <- bcmvn_novogene[which.max(bcmvn_novogene$BCmetric),]
optimal.pk_novogene <- bcmvn.max_novogene$pK
optimal.pk_novogene <- as.numeric(levels(optimal.pk_novogene))[optimal.pk_novogene]

ncells_novogene <- ncol(merged_seurat_novogene)
percent_doublets_novogene <- ncells_novogene/31250/100 #need to calculate this

nExp_poi_novogene <- round(percent_doublets_novogene*nrow(merged_seurat_novogene@meta.data)) 

doublet_df_novogene <- doubletFinder(merged_seurat_novogene,
                                  PCs = 1:10,
                                  pN = 0.25,
                                  pK = 0.09,
                                  nExp = nExp_poi_novogene,
                                  reuse.pANN = FALSE,
                                  sct = FALSE)

data_directory <- file.path(getwd(), "novogene_parse")
doublet_df_file_path_ng <- file.path(data_directory, "seurat_processing", "doublet_df_novogene.rds")

if(!file.exists(doublet_df_file_path_ng)){
  saveRDS(doublet_df_novogene, file = doublet_df_file_path_ng)
}else{
  doublet_df_novogene <- readRDS(doublet_df_file_path_ng)
}

#Rename samples as per cell proportion type
doublet_df_novogene@meta.data <- doublet_df_novogene@meta.data %>%
  rename(doublet = DF.classifications_0.25_0.09_1323)%>% #might need to change column name as it is a new name after running doubletfinder
  mutate(is_doublet = ifelse(doublet == "Doublet", TRUE, FALSE))%>%
  mutate(full_sample_name = case_when(str_detect(sample,"1b")~"R0_H100_10000",
                                      str_detect(sample,"2b")~"R100_H0_10000",
                                      str_detect(sample,"3b")~"R80_H20_10000",
                                      str_detect(sample,"3c")~"R80_H20_2500",
                                      str_detect(sample,"3d")~"R80_H20_5000",
                                      str_detect(sample,"4b")~"R90_H10_10000",
                                      str_detect(sample,"4c")~"R90_H10_2500",
                                      str_detect(sample,"4d")~"R90_H10_5000",
                                      str_detect(sample,"5b")~"R95_H5_10000",
                                      str_detect(sample,"5c")~"R95_H5_2500",
                                      str_detect(sample,"5d")~"R95_H5_5000"))

data_directory <- file.path(getwd(), "novogene_parse")
doublet_df_file_path_md <- file.path(data_directory, "seurat_processing", "metadata_objects","doublet_df_novogene_metadata.rds")

if(!file.exists(doublet_df_file_path_md)){
  saveRDS(doublet_df_novogene@meta.data, file = doublet_df_file_path_md)
}else{
  novogene_metadata_filtered <- readRDS(doublet_df_file_path_md)
}

#Plot
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb")
high_thresholds <- c(10000, NA, 20, NA)
low_thresholds <- c(500, NA, NA, NA)

doublet_bp_ng <- 
  map(qc_features, function(feature) {
    ggplot(doublet_df_novogene@meta.data,
           aes(x = full_sample_name, y = !!sym(feature), fill = full_sample_name)) +
      geom_boxplot(outlier.shape = NA) +
      geom_point(data = doublet_df_novogene@meta.data %>% filter(is_doublet),
                 alpha = 0.05,
                 position = position_jitterdodge(), 
                 color = "red") + 
      geom_point(data = doublet_df_novogene@meta.data %>% filter(!is_doublet),
                 shape = '.', alpha = 0.025,
                 position = position_jitterdodge(),
                 color = "black") + 
      theme_classic() +
      xlab("Samples") + ylab(feature) +
      scale_fill_viridis_d("Samples")+
      standard_theme
  })

t1 <- doublet_bp_ng[[1]]  + ylab("Number of Genes per cell") +
  geom_hline(yintercept = 10000, color = "red", linetype = "dashed") + 
  geom_hline(yintercept = 500, color = "red", linetype = "dashed") +
  scale_y_continuous(limits = c(0, 10000), breaks = seq(0, 10000, 1000))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("Novogene Parse")

t2 <- doublet_bp_ng[[2]] + ylab("Number of UMIs per cell") + 
  scale_y_continuous(limits = c(0, 20000), breaks = seq(0, 20000, 2500))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("Novogene Parse")

t3 <- doublet_bp_ng[[3]] + ylab("Mitochondrial read percentage (%)") + 
  geom_hline(yintercept = 20, color = "red", linetype = "dashed") +
  scale_y_continuous(limits = c(0, 25), breaks = seq(0, 25, 5))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  ggtitle("Novogene Parse")

t4 <- doublet_bp_ng[[4]] + ylab("Ribosomal read percentage (%)") + 
  scale_y_continuous(limits = c(0, 50), breaks = seq(0, 50, 10))+
  theme(axis.text.x = element_text(angle = 90, size = 8))+
  scale_y_continuous(limits = c(0, 30), breaks = seq(0, 30, 10))+
  ggtitle("Novogene Parse")

ggarrange(p1,q1,t1, common.legend = FALSE, legend = "right", ncol = 3,nrow = 1)
ggarrange(p2,q2,t2, common.legend = FALSE, legend = "right", ncol = 3, nrow = 1)
ggarrange(p3,q3,t3, common.legend = FALSE, legend = "right", ncol = 3, nrow = 1)
ggarrange(p4,q4,t4, common.legend = FALSE, legend = "right", ncol = 3, nrow = 1)
