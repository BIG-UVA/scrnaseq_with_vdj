library(Seurat)
library(irGSEA)
library(msigdbr)  # For gene sets
library(dplyr)
library(tibble)
library(ggplot2)
library(viridis)

# Initial setup ----------------------------------------------------------------

# create output directory for results
out_dir <- "results/aucell_irgsea_workflow.tcell/"
dir.create(out_dir, showWarnings = F)

# load in seurat objects
total_seu <- LoadSeuratRds("results/seurat_cluster_naming.integrate_subsets/subset_names_merged.no_low_count.seurat.RDS")
tcell_seu <- subset(total_seu, subset = cell_category == "T Cells")

rm(total_seu)
gc()

tcell_seu <- UpdateSeuratObject(tcell_seu)

# Load in msigdbr and get gene sets --------------------------------------------
hallmark_gene_sets <- msigdbr(species = "Mus musculus", collection = "H")
reactome_gene_sets <- msigdbr(species = "Mus musculus", collection = "C2", subcollection = "CP:REACTOME")
wikipath_gene_sets <- msigdbr(species = "Mus musculus", collection = "C2", subcollection = "CP:WIKIPATHWAYS")
kegg_gene_sets <- msigdbr(species = "Mus musculus", collection = "C2", subcollection = "CP:KEGG_LEGACY")

gobp_gene_sets <- msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP")
gomf_gene_sets <- msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:MF")

# function to convert data frames to lists
list_convert <- function(gene_sets) {
  gene_sets %>%
    split(x = .$gene_symbol, f = .$gs_name)
}

# put into one big list
total_gene_sets <- list(hallmark=list_convert(hallmark_gene_sets),
                        kegg=list_convert(kegg_gene_sets),
                        reactome=list_convert(reactome_gene_sets),
                        wikipathways=list_convert(wikipath_gene_sets),
                        gobp=list_convert(gobp_gene_sets),
                        gomf=list_convert(gomf_gene_sets))

# Run irGSEA across genesets ---------------------------------------------------

methods <- c("AUCell","UCell","singscore",
             "ssgsea")

print("Run Hallmark")

tcell_seu <- irGSEA.score(object = tcell_seu, 
                     assay = "RNA", 
                     slot = "counts", 
                     seeds = 123, 
                     ncores = 4,
                     min.cells = 3, 
                     min.feature = 0,
                     custom = T, 
                     geneset = total_gene_sets$hallmark, 
                     method = methods,
                     aucell.MaxRank = NULL, 
                     ucell.MaxRank = NULL, 
                     kcdf = 'Gaussian')

# rename assays

for (method in methods) {

  tcell_seu <- RenameAssays(tcell_seu, method, paste0(method,"_hallmark"))
  
}

print("Run KEGG")

tcell_seu <- irGSEA.score(object = tcell_seu, 
                          assay = "RNA", 
                          slot = "counts", 
                          seeds = 123, 
                          ncores = 4,
                          min.cells = 3, 
                          min.feature = 0,
                          custom = T, 
                          geneset = total_gene_sets$kegg, 
                          method = methods,
                          aucell.MaxRank = NULL, 
                          ucell.MaxRank = NULL, 
                          kcdf = 'Gaussian')

# rename assays

for (method in methods) {
  
  tcell_seu <- RenameAssays(tcell_seu, method, paste0(method,"_kegg"))
  
}

print("Run Reactome")

tcell_seu <- irGSEA.score(object = tcell_seu, 
                          assay = "RNA", 
                          slot = "counts", 
                          seeds = 123, 
                          ncores = 4,
                          min.cells = 3, 
                          min.feature = 0,
                          custom = T, 
                          geneset = total_gene_sets$reactome, 
                          method = methods,
                          aucell.MaxRank = NULL, 
                          ucell.MaxRank = NULL, 
                          kcdf = 'Gaussian')

# rename assays

for (method in methods) {
  
  tcell_seu <- RenameAssays(tcell_seu, method, paste0(method,"_reactome"))
  
}

print("Run Wikipathays")

tcell_seu <- irGSEA.score(object = tcell_seu, 
                          assay = "RNA", 
                          slot = "counts", 
                          seeds = 123, 
                          ncores = 4,
                          min.cells = 3, 
                          min.feature = 0,
                          custom = T, 
                          geneset = total_gene_sets$wikipathways, 
                          method = methods,
                          aucell.MaxRank = NULL, 
                          ucell.MaxRank = NULL, 
                          kcdf = 'Gaussian')

for (method in methods) {
  
  tcell_seu <- RenameAssays(tcell_seu, method, paste0(method,"_wikipath"))
  
}

print("Run GO BP")

tcell_seu <- irGSEA.score(object = tcell_seu, 
                          assay = "RNA", 
                          slot = "counts", 
                          seeds = 123, 
                          ncores = 4,
                          min.cells = 3, 
                          min.feature = 0,
                          custom = T, 
                          geneset = total_gene_sets$gobp, 
                          method = methods,
                          aucell.MaxRank = NULL, 
                          ucell.MaxRank = NULL, 
                          kcdf = 'Gaussian')

for (method in methods) {
  
  tcell_seu <- RenameAssays(tcell_seu, method, paste0(method,"_gobp"))
  
}


print("Run GO MF")

tcell_seu <- irGSEA.score(object = tcell_seu, 
                          assay = "RNA", 
                          slot = "counts", 
                          seeds = 123, 
                          ncores = 4,
                          min.cells = 3, 
                          min.feature = 0,
                          custom = T, 
                          geneset = total_gene_sets$gomf, 
                          method = methods,
                          aucell.MaxRank = NULL, 
                          ucell.MaxRank = NULL, 
                          kcdf = 'Gaussian')

for (method in methods) {
  
  tcell_seu <- RenameAssays(tcell_seu, method, paste0(method,"_gomf"))
  
}


# Save Seurat object -----------------------------------------------------------

SaveSeuratRds(tcell_seu, file=paste0(out_dir, "tcell_seurat.aucell_workflow.RDS"))


# Differential expression between pathways -------------------------------------

tcell_meta <- tcell_seu@meta.data
tcell_meta$cell_id <- rownames(tcell_meta)

cd8_ps19wt <- tcell_meta[tcell_meta$condition == "PS19-WT" &
                           tcell_meta$merged_cell_name == "CD8+",]$cell_id

cd8_ps19ko <- tcell_meta[tcell_meta$condition == "PS19-KO" &
                           tcell_meta$merged_cell_name == "CD8+",]$cell_id

gsea_assays <- Assays(tcell_seu)
gsea_assays <- gsea_assays[!gsea_assays %in% c("RNA","SCT")]

gsea_deps <- lapply(gsea_assays, function(assay) {
  

  print(assay)
  
  deps <- FindMarkers(GetAssay(tcell_seu,assay),
                      cells.1 = cd8_ps19ko,
                      cells.2 = cd8_ps19wt,
                      logfc.threshold = 0)
  deps <- rownames_to_column(deps, "pathway")
  
  deps$analysis <- assay
  
  return(deps)
})


gsea_deps_df <- bind_rows(gsea_deps)

# drop the infinities
gsea_deps_df <- gsea_deps_df[!is.infinite(gsea_deps_df$avg_log2FC),]
gsea_deps_df <- gsea_deps_df[gsea_deps_df$pct.1 > 0.5 |
                               gsea_deps_df$pct.2 > 0.5,]


# redo umap
DefaultAssay(tcell_seu) <- "RNA"

tcell_seu <- RunPCA(tcell_seu, npcs = 20)

max_pc_dim <- 10

tcell_seu <- RunUMAP(tcell_seu, dims = 1:max_pc_dim, reduction="pca", reduction.name="umap.tcell_pca")

tcell_seu$condition <- gsub("^[A-H]+\\-[A-Z0-9]+\\-", "", tcell_seu$orig.ident)

tcell_seu$condition <- factor(as.character(tcell_seu$condition),
                              levels=c("WT", "KO", "PS19-WT", "PS19-KO"))

DimPlot(tcell_seu, reduction="umap.tcell_pca",
        group.by= "merged_cell_name",
        split.by = "condition", ncol=2)

# irGSEA.density.scatterplot(object = tcell_seu,
#                            method = "AUCell_hallmark",
#                            show.geneset = "HALLMARK-INTERFERON-GAMMA-RESPONSE",
#                            reduction = "umap.tcell_pca")
# 
# 
# 
# DefaultAssay(tcell_seu) <- "AUCell_hallmark"
# #DefaultDimReduc(tcell_seu) <- "umap.tcell_pca"
# 
# FeaturePlot(tcell_seu,
#             features="HALLMARK-INTERFERON-GAMMA-RESPONSE",
#             reduction = "umap.tcell_pca",
#             split.by = "condition", ncol=2)
# 
# 
# DefaultAssay(tcell_seu) <- "AUCell_kegg"
# 
# FeaturePlot(tcell_seu,
#             features="KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
#             reduction = "umap.tcell_pca",
#             split.by="condition")
# 
# irGSEA.density.scatterplot(object = tcell_seu,
#                            method = "AUCell_kegg",
#                            show.geneset = "KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
#                            reduction = "umap.tcell_pca")
# 
# 
# tcell_seu_ps19ko <- subset(tcell_seu, subset = condition == "PS19-KO")
# tcell_seu_ps19wt <- subset(tcell_seu, subset = condition == "PS19-WT")
# 
# irGSEA.density.scatterplot(object = tcell_seu_ps19ko,
#                            method = "AUCell_kegg",
#                            show.geneset = "KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
#                            reduction = "umap.tcell_pca")
# irGSEA.density.scatterplot(object = tcell_seu_ps19wt,
#                            method = "AUCell_kegg",
#                            show.geneset = "KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
#                            reduction = "umap.tcell_pca")


tcell_seu_ps19 <- subset(tcell_seu, subset = condition %in% c("PS19-KO", "PS19-WT"))

DefaultAssay(tcell_seu_ps19) <- "singscore_kegg"

# sort the cells
pathway_vals <- GetAssay(tcell_seu_ps19)
pathway_vals <- pathway_vals$data

pathway_vals <- pathway_vals["KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",]
pathway_vals <- sort(pathway_vals)

umap_coords <- Embeddings(tcell_seu_ps19, reduction="umap.tcell_pca")
umap_coords <- rownames_to_column(as.data.frame(umap_coords), "cell_id")

pathway_vals_df <- data.frame(cell_id=names(pathway_vals),
                              pathway_val=pathway_vals)

plot_data <- merge(umap_coords,
                   pathway_vals_df,
                   by="cell_id")

plot_data <- merge(plot_data,
                   tcell_meta,
                   by="cell_id")

plot_data <- plot_data[order(plot_data$pathway_val),]

ggplot(plot_data,
       aes(x=umaptcellpca_1,
           y=umaptcellpca_2,
           color=pathway_val,
           shape=merged_cell_name)) +
  geom_point(size=3, alpha=1) +
  theme_bw() +
  facet_wrap(~ condition) +
  scale_color_viridis(option="viridis") +
  labs(x="UMAP1", y="UMAP2", shape=NULL, color="Pathway\nScore",
       title="KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY")
ggsave(paste0(out_dir, "kegg_tcell_receptor_signaling.singscore_umap.png"), 
       width=8, height=4)




FeaturePlot(tcell_seu_ps19[,rev(names(pathway_vals))],
            features="KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
            reduction = "umap.tcell_pca",
            cols=c("lightgrey","blue"),
            pt.size = 3, alpha=0.6) 





DefaultAssay(tcell_seu_ps19) <- "UCell_kegg"

FeaturePlot(tcell_seu_ps19,
            features="KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
            reduction = "umap.tcell_pca",
            split.by="condition")

DefaultAssay(tcell_seu_ps19) <- "singscore_kegg"

FeaturePlot(tcell_seu_ps19,
            features="KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
            reduction = "umap.tcell_pca",
            split.by="condition",
            pt.size=3, alpha=0.6)

DefaultAssay(tcell_seu_ps19) <- "ssgsea_kegg"

FeaturePlot(tcell_seu_ps19,
            features="KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
            reduction = "umap.tcell_pca",
            split.by="condition",
            pt.size=3, alpha=0.6)



irGSEA.density.scatterplot(object=tcell_seu,
                           method = "AUCell_kegg",
                           show.geneset = "KEGG-T-CELL-RECEPTOR-SIGNALING-PATHWAY",
                           reduction = "umap.unintegrated")

DimPlot(tcell_seu, reduction="umap.unintegrated",
        group.by = "condition")

