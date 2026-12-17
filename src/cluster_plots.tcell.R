library(Seurat)
library(SeuratObject)
library(ggplot2)
library(RColorBrewer)
library(ggsci)
library(scRepertoire)
library(cowplot)

out_dir <- "results/clustering_plots/"
dir.create(out_dir, showWarnings = F)

# load in seurat objects
total_seu <- LoadSeuratRds("results/seurat_cluster_naming.integrate_subsets/subset_names_merged.no_low_count.seurat.RDS")

# filter down to tcells
tcell_seu <- subset(total_seu, subset = cell_category == "T Cells")

rm(total_seu)
gc()

tcell_seu$condition <- gsub("^[A-H]+\\-[A-Z0-9]+\\-", "", tcell_seu$orig.ident)

tcell_seu$condition <- factor(as.character(tcell_seu$condition),
                              levels=c("WT", "KO", "PS19-WT", "PS19-KO"))

condition_xref <- data.frame(condition=factor(c("WT", "KO", "PS19-WT", "PS19-KO"),
                                              levels=c("WT", "KO", "PS19-WT", "PS19-KO")),
                             condition_plot = factor(c("SYK^WT",
                                                       "SYK^{Delta*MG}",
                                                       "PS19~SYK^WT",
                                                       "PS19~SYK^{Delta*MG}"),
                                                     levels=c("SYK^WT",
                                                              "SYK^{Delta*MG}",
                                                              "PS19~SYK^WT",
                                                              "PS19~SYK^{Delta*MG}")))

metadata <- tcell_seu@meta.data

metadata$cell_id <- rownames(metadata)

metadata <- merge(metadata,
                  condition_xref)
rownames(metadata) <- metadata$cell_id

metadata <- metadata[colnames(tcell_seu),]

tcell_seu$condition_plot <- metadata$condition_plot

# change order of merged cell name
tcell_seu$merged_cell_name <- factor(as.character(tcell_seu$merged_cell_name),
                                     levels=sort(unique(as.character(tcell_seu$merged_cell_name)), decreasing = F))

# find markers for doing dot plots

init_markers <- c("Cd4","Cd3d","Cd8a","Cd8b1")

Idents(tcell_seu) <- "merged_cell_name"

DotPlot(tcell_seu,
        features=init_markers,
        idents=rev(levels(tcell_seu$merged_cell_name))) +
  RotatedAxis() +labs(x=NULL, y=NULL) +
  theme(axis.text.y=element_text(size=16))

# find naive t cell markers
naive_markers <- FindMarkers(tcell_seu,
                             ident.1 = "Naive T Cells",
                             test.use = "wilcox")

naive_markers$delta_pct <- naive_markers$pct.1 - naive_markers$pct.2

naive_markers <- naive_markers[order(naive_markers$delta_pct,
                                     decreasing = T),]


more_markers <- c("Zbtb16","Cd40lg","Socs2")

DotPlot(tcell_seu,
        features=c(init_markers,
                   more_markers),
        idents=rev(levels(tcell_seu$merged_cell_name))) +
  RotatedAxis() +labs(x=NULL, y=NULL) +
  theme(axis.text.y=element_text(size=16))
ggsave(paste0(out_dir, "tcell_sub.marker_dot_plot.png"), width=7, height=4,
       bg="white")




