library(Seurat)
library(SeuratObject)
library(ggplot2)
library(plyr)
library(dplyr)

out_dir <- "results/microglia_marker_analysis/"
dir.create(out_dir, showWarnings = F)

# read in integrated seurat
seu_subset <- LoadSeuratRds("results/seurat_cluster_microglia_subset/microglia_subset_seurat.RDS")

# read in DEG results
marker_files <- list.files("results/find_microglia_cluster_markers/",
                           ".RDS", full.names=T)

marker_list <- lapply(marker_files, function(file) {
  
  data <- readRDS(file)
  
  return(data)
  
})

marker_df <- bind_rows(marker_list)

sig_marker_df <- marker_df[marker_df$p_val_adj < 0.05 &
                             marker_df$avg_log2FC > 0.7 &
                             marker_df$delta_pct > 0.1,]

# for plotting, top genes for each

top_n <- 5

cluster_top <- lapply(marker_list, function(degs) {
  
  degs <- degs[degs$avg_log2FC > 0 &
                 degs$p_val_adj < 0.05,]
  degs <- degs[order(degs$delta_pct, decreasing = T),]
  
  return(head(degs, n=top_n))
  
})
cluster_top_df <- bind_rows(cluster_top)

cluster_top_df <- cluster_top_df[order(cluster_top_df$cluster),]

top_genes <- cluster_top_df[cluster_top_df$delta_pct > 0.1,]$gene

DotPlot(seu_subset, features=unique(top_genes)) + RotatedAxis() +
  labs(x=NULL, y="Cluster") + theme(panel.grid.major = element_line(color = "grey", linewidth = 0.2, linetype = "solid"))
ggsave(paste0(out_dir, "microglia_marker_dotplots.png"), width=18, height=7, bg="white")

# top based on fold change

# cluster_top_fc <- lapply(marker_list, function(degs) {
#   
#   degs <- degs[degs$avg_log2FC > 0 &
#                  degs$p_val_adj < 0.05,]
#   degs <- degs[order(degs$avg_log2FC, decreasing = T),]
#   
#   return(head(degs, n=top_n))
#   
# })
# cluster_top_fc_df <- bind_rows(cluster_top_fc)
# 
# cluster_top_fc_df <- cluster_top_fc_df[order(cluster_top_fc_df$cluster),]
# 
# DotPlot(seu_subset, features=unique(cluster_top_fc_df$gene)) + RotatedAxis() +
#   labs(x=NULL, y="Cluster") + theme(panel.grid.major = element_line(color = "grey", linewidth = 0.2, linetype = "solid"))

# yeah ... that sux
