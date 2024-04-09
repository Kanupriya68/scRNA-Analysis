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
cell_count_df <- 
  metadata_post_qc_df %>% 
  group_by(sample, rcib10, huvec, target_cells) %>%
  summarise(count = n()) %>% 
  ungroup

ggplot(cell_count_df) +
  geom_bar(aes(x = sample, 
               y = count,
               fill = sample),
           colour = "black",
           stat = "identity") +
  geom_errorbar(aes(x = sample,
                    ymin = target_cells,
                    ymax = target_cells),
                linetype = "dashed",ss
                colour = "red") +
  theme_bw() +
  scale_fill_viridis_d() +
  standard_theme


