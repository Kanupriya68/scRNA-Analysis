## Ad-hoc report requests script ##
## Script to make ad-hoc requests for the final multi-omics parse evaluation report. ##
## 30/04/2025 ##

#### Init ####

library(Seurat)
library(dplyr)
library(tibble)
library(ggplot2)
library(tidyr)
library(forcats)
library(pheatmap)

# Load data
integrated_object_all_techs <- readRDS(file.path("00_data", "10X", "seurat_processing", "integrated_object_all_techs.rds"))
integrated_markers <- readRDS(file.path("00_data", "10X", "seurat_processing", "integrated_markers.rds"))


#### Data wrangling ####

# Top marker genes
top_marker_per_cluster <- integrated_markers %>%
  filter(pct.1 > 0.3) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
  pull(gene)

top5_marker_per_cluster <- integrated_markers %>%
  filter(pct.1 > 0.3) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
  pull(gene)

if(!file.exists(file.path("00_data", "10X", "seurat_processing", "markers", "integrated_clusters_pseudobulked.rds"))){
  # Set cluster identity
  levels_ordered <- paste0("c", 0:18)
  integrated_object_all_techs$clust_factor <- factor(
    paste0("c", integrated_object_all_techs$seurat_clusters),
    levels = levels_ordered
  )
  Idents(integrated_object_all_techs) <- "clust_factor"
  
  # Aggregate expression
  agg_expr <- AggregateExpression(
    integrated_object_all_techs,
    features = top_marker_per_cluster,
    group.by = "clust_factor",
    assays = "RNA",
    slot = "data"
  )
  saveRDS(agg_expr, file.path("00_data", "10X", "seurat_processing", "markers", "integrated_clusters_pseudobulked.rds"))
}else{
  agg_expr <- readRDS(file.path("00_data", "10X", "seurat_processing", "markers", "integrated_clusters_pseudobulked.rds"))
}

# Long-format expression table
avg_expr_long <- as.data.frame(agg_expr) %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "cluster", values_to = "avg_expression") %>%
  mutate(
    cluster = toupper(str_remove(cluster, "RNA.")),
    cluster = factor(cluster, levels = toupper(levels_ordered)),
    log_avg_expr = log1p(avg_expression)
  ) %>%
  group_by(gene) %>%
  mutate(z_score = scale(log_avg_expr)) %>%
  ungroup()

avg_expr_long$gene <- factor(avg_expr_long$gene, levels = unique(top_marker_per_cluster))

#### Requested figures ####
# Heatmap for top 5 markers per cluster - note there isn't 5 for all, and there are overlapping top hits for different clusters#
expr_mat <- agg_expr$RNA[top5_marker_per_cluster %>% unique(), ]
colnames(expr_mat) <- toupper(gsub("^RNA\\.", "", colnames(expr_mat)))
expr_mat_scaled <- t(scale(t(expr_mat)))

pheatmap(
  expr_mat_scaled,
  color = colorRampPalette(c("#0296e6", "white", "#fa3e05"))(100),
  main = "Top Markers per Cluster (Z-scored)",
  fontsize_row = 8,
  fontsize_col = 10,
  border_color = NA
)


#### Requested new logFC thresholds ####
Idents(integrated_object_all_techs) <- "RNA_snn_res.0.05"

cluster_markers <- FindAllMarkers(integrated_object_all_techs,
                                  logfc.threshold = -Inf,
                                  min.pct = 0,
                                  return.thresh = Inf)

write.csv(cluster_markers, file.path("00_data", "merged", "integrated_markers_0.05.csv"))
