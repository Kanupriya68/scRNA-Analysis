## QC visualization for 10X data
## 22/04/2024 ##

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
library(tools)
library(TidyMultiqc)

source(file.path("01_scripts", "utils.R"))
source(file.path("01_scripts", "10X", "seurat", "QC_utils.R"))

#### Cell count ####
cell_count_pre_df <- 
  metadata_pre_qc_df %>% 
  group_by(full_sample_name) %>%
  summarise(count = n()) %>% 
  ungroup%>%
  mutate(target_cells = case_when(str_detect(full_sample_name,"_10000")~"10000"))%>%
  mutate_at(c('count','target_cells'),as.numeric)


cell_count_post_df <- 
  metadata_post_qc_df %>% 
  group_by(full_sample_name) %>%
  summarise(count = n()) %>% 
  ungroup%>%
  mutate(target_cells = case_when(str_detect(full_sample_name,"_10000")~"10000"))%>%
  mutate_at(c('count','target_cells'),as.numeric)

cc_pre <- 
  ggplot(cell_count_pre_df) +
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
  ylab("Cell count") + xlab("Sample") +
  scale_fill_viridis_d("Sample") +
  ggtitle("Pre-QC")+
  standard_theme


cc_post <- ggplot(cell_count_post_df) +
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
  ylab("Cell count") + xlab("Sample") +
  scale_fill_viridis_d("Sample") +
  ggtitle("Post-QC")+
  standard_theme

ggarrange(cc_pre, cc_post, common.legend = TRUE, legend = "right")

#### QC plots ####
## Box plots ## ----
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo")
high_thresholds <- c(5000, NA, 20, NA)
low_thresholds <- c(500, NA, NA, NA)

pre_bp <- 
  pmap(list(qc_features, high_thresholds, low_thresholds), function(feature, high_limit, low_limit) {
    ggplot(metadata_pre_qc_df,
           aes(x = full_sample_name, y = !!sym(feature), fill = full_sample_name)) +
      geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
      geom_point(shape = '.', alpha = 0.025,
                 position = position_jitterdodge(), show.legend = FALSE) + 
      theme_classic() +
      ylab(feature) + xlab("Sample name") +
      geom_hline(yintercept = high_limit, color = "red", linetype = "dashed") + 
      geom_hline(yintercept = low_limit, color = "red", linetype = "dashed") + 
      scale_fill_viridis_d("") +
      standard_theme
  })

ggarrange(plotlist = pre_bp, common.legend = TRUE, legend = "right")

post_bp <- 
  pmap(list(qc_features, high_thresholds, low_thresholds), function(feature, high_limit, low_limit) {
    ggplot(metadata_post_qc_df,
           aes(x = full_sample_name, y = !!sym(feature), fill = full_sample_name)) +
      geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
      geom_point(shape = '.', alpha = 0.025,
                 position = position_jitterdodge(), show.legend = FALSE) + 
      theme_classic() +
      ylab(feature) + xlab("Sample name") +
      geom_hline(yintercept = high_limit, color = "red", linetype = "dashed") + 
      geom_hline(yintercept = low_limit, color = "red", linetype = "dashed") + 
      scale_fill_viridis_d("") +
      standard_theme
  })

post_bp[[3]] <- post_bp[[3]] + ylim(0, 100)
post_bp[[4]] <- post_bp[[4]] + ylim(0, 100)

ggarrange(plotlist = post_bp, common.legend = TRUE, legend = "right")

## Density plots ## ----

lower_limits_ridge <- c(500, NA, 0, 0)
upper_limits_ridge <- c(5000, NA, 20, 0)

ridge_pre <-  pmap(list(qc_features, lower_limits_ridge, upper_limits_ridge), 
                   function(ridge_feature, lower_limit_ridge, upper_limit_ridge) {
                     ggplot(metadata_pre_qc_df,
                            aes(color = full_sample_name,
                                x = !!sym(ridge_feature),
                                fill = full_sample_name)) + 
                       geom_density(alpha = 0.2) + 
                       theme_classic() +
                       ylab("Density") +
                       geom_vline(xintercept = lower_limit_ridge, color = "red", linetype = "dashed") +  # Lower limit
                       geom_vline(xintercept = upper_limit_ridge, color = "red", linetype = "dashed") +  # Upper limit
                       scale_colour_viridis_d("Lineage") + 
                       scale_fill_viridis_d("Lineage")
                   })

ridge_post <- pmap(list(qc_features, lower_limits_ridge, upper_limits_ridge), 
                   function(ridge_feature, lower_limit_ridge, upper_limit_ridge) {
                     ggplot(metadata_post_qc_df, 
                            aes(color = full_sample_name,
                                x = !!sym(ridge_feature),
                                fill = full_sample_name)) + 
                       geom_density(alpha = 0.2) + 
                       theme_classic() +
                       ylab("Density") +
                       geom_vline(xintercept = lower_limit_ridge, color = "red", linetype = "dashed") +  # Lower limit
                       geom_vline(xintercept = upper_limit_ridge, color = "red", linetype = "dashed") +  # Upper limit
                       scale_colour_viridis_d("Lineage") + 
                       scale_fill_viridis_d("Lineage")
                   })

ggarrange(plotlist = ridge_pre, common.legend = TRUE, legend = "right")
ggarrange(plotlist = ridge_post, common.legend = TRUE, legend = "right")


#### Cell identification ####
huvec_umap <- 
  ggplot(metadata_post_qc_df) + 
  geom_point(aes(x = umap_1,
                 y = umap_2,
                 colour = log(PECAM1)),
             alpha = 0.1,
             size = 0.5) +
  theme_bw() + 
  standard_theme +
  scale_colour_viridis_c("log PECAM1 expression")

huvec_umap_2 <- 
  ggplot(metadata_post_qc_df) + 
  geom_point(aes(x = umap_1,
                 y = umap_2,
                 colour = log(TXNRD2)),
             alpha = 0.1,
             size = 0.5) +
  theme_bw() + 
  standard_theme +
  scale_colour_viridis_c("log TXNRD2 expression")

ipsc_umap <- 
  ggplot(metadata_post_qc_df) + 
  geom_point(aes(x = umap_1,
                 y = umap_2,
                 colour = log(SOX2)),
             alpha = 0.1,
             size = 0.5) +
  theme_bw() + 
  standard_theme +
  scale_colour_viridis_c("log SOX2 expression")

#### Cell UMAPs by sample ####
pure_sample_umap <-
  ggplot(metadata_post_qc_df %>% 
           filter(sample %in% c("1A_S1", "2A_S2"))) + 
  geom_point(aes(x = umap_1,
                 y = umap_2,
                 colour = RNA_snn_res.0.05),
             alpha = 0.5,
             size = 0.5,
             show.legend = FALSE) +
  theme_bw() + 
  standard_theme +
  facet_wrap(~full_sample_name)

all_sample_umap <- 
  ggplot(metadata_post_qc_df) + 
  geom_point(aes(x = umap_1,
                 y = umap_2,
                 colour = RNA_snn_res.0.05),
             alpha = 0.25,
             size = 0.5,
             show.legend = FALSE) +
  theme_bw() + 
  standard_theme +
  facet_wrap(~full_sample_name)

#### Summary huvecs by sample ####
cell_type_summary_df <- 
  metadata_post_qc_df %>% 
  mutate(cell_info = case_when(str_detect(seurat_clusters,"0")~"Pluri",
         str_detect(seurat_clusters,"1")~"HUVEC",
         str_detect(seurat_clusters,"2")~"HUVEC"))%>%
  group_by(full_sample_name,cell_info) %>% 
  summarise(cluster_summary = n()) %>% 
  mutate(cell_type = cell_info,
         percentage = cluster_summary / sum(cluster_summary) * 100)

ggplot(cell_type_summary_df) +
  geom_bar(aes(x = cell_type,
               y = percentage,
               fill = cell_type),
           colour = "black",
           stat = "identity",
           show.legend = FALSE) +
  geom_text(aes(x = cell_type,
                y = 110,
                label = paste0(round(percentage, 2), "%")),
            size = 3) +
  theme_bw() +
  ylab("Percentage of cells") + xlab("Cell type") +
  standard_theme +
  scale_y_continuous(limits = c(0, 120), breaks = seq(0, 100, 20)) +
  facet_wrap(~full_sample_name)
