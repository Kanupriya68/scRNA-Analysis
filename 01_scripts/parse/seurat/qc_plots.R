## QC visualization for parse data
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
library(tools)
library(TidyMultiqc)

source(file.path("01_scripts", "utils.R"))
source(file.path("01_scripts", "parse", "seurat", "qc_utils.R"))

#### Cell count ####
cell_count_pre_df <- 
  metadata_pre_qc_df %>% 
  group_by(full_sample_name, rcib10, huvec, target_cells) %>%
  summarise(count = n()) %>% 
  ungroup


cell_count_post_df <- 
  metadata_post_qc_df %>% 
  group_by(full_sample_name, rcib10, huvec, target_cells) %>%
  summarise(count = n()) %>% 
  ungroup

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
  standard_theme


ggplot(cell_count_post_df) +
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
  standard_theme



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
ggplot(metadata_post_qc_df %>% 
         filter(sample %in% c("1b", "2b"))) + 
  geom_point(aes(x = umap_1,
                 y = umap_2,
                 colour = RNA_snn_res.0.05),
             # colour = "#0495cf",
             alpha = 0.5,
             size = 0.5,
             show.legend = FALSE) +
  theme_bw() + 
  standard_theme +
  facet_wrap(~full_sample_name)

ggplot(metadata_post_qc_df) + 
  geom_point(aes(x = umap_1,
                 y = umap_2,
                 colour = RNA_snn_res.0.05),
             # colour = "#0495cf",
             alpha = 0.25,
             size = 0.5,
             show.legend = FALSE) +
  theme_bw() + 
  standard_theme +
  facet_wrap(~full_sample_name)

#### Summary huvecs by sample ####
cell_type_summary_df <- 
  metadata_post_qc_df %>% group_by(full_sample_name, seurat_clusters) %>% 
  summarise(cluster_summary = n()) %>% 
  mutate(cell_type = ifelse(seurat_clusters == "0", "RCiB10", "Huvec"),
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


ggplot(metadata_post_qc_df) +
  geom_bar(aes(x = full_sample_name, 
               y = percent.mt,
               fill = full_sample_name),
           colour = "black",
           stat = "summary") +
  theme_bw() +
  ylab("Mitochondrial read abundance (%)") + xlab("Sample") +
  scale_fill_viridis_d("Sample") +
  standard_theme


ggplot(metadata_pre_qc_df) +
  geom_bar(aes(x = full_sample_name, 
               y = percent.mt,
               fill = full_sample_name),
           colour = "black",
           stat = "summary") +
  theme_bw() +
  ylab("Mitochondrial read abundance (%)") + xlab("Sample") +
  scale_fill_viridis_d("Sample") +
  standard_theme
