library(scRepertoire)
library(Seurat)


# load in data
out_dir <- "results/screpertoire_explore/"

dir.create(out_dir, showWarnings = F, recursive = T)

# read in all the samples
contig_files <- list("A-Q637-PS19-KO"="../processed_samples/A-Q637-PS19-KO/vdj_t/filtered_contig_annotations.csv",
                 "B-Q617-WT"="../processed_samples/B-Q617-WT/vdj_t/filtered_contig_annotations.csv",
                 "C-Q635-KO"="../processed_samples/C-Q635-KO/vdj_t/filtered_contig_annotations.csv",
                 "D-Q619-PS19-WT"="../processed_samples/D-Q619-PS19-WT/vdj_t/filtered_contig_annotations.csv",
                 "E-W136-PS19-WT"="../processed_samples/E-W136-PS19-WT/vdj_t/filtered_contig_annotations.csv",
                 "F-W137-KO"="../processed_samples/F-W137-KO/vdj_t/filtered_contig_annotations.csv",
                 "G-W138-WT"="../processed_samples/G-W138-WT/vdj_t/filtered_contig_annotations.csv",
                 "H-E806-PS19-KO"="../processed_samples/H-E806-PS19-KO/vdj_t/filtered_contig_annotations.csv")

# read in contigs
contig_list <- lapply(contig_files, function(file) {
  
  read.csv(file)
  
})

# combine contigs into clones
combined_tcr <- combineTCR(contig_list,
                           samples=names(contig_list),
                           removeNA = FALSE, 
                           removeMulti = FALSE, 
                           filterMulti = FALSE)


# add in type
combined_tcr <- addVariable(combined_tcr,
                            variable.name = "type",
                            variables=c("PS19-KO",
                                        "WT",
                                        "KO",
                                        "PS19-WT",
                                        "PS19-WT",
                                        "KO",
                                        "WT",
                                        "PS19-KO"))

# start some quanting plots

clonalQuant(combined_tcr,
            cloneCall="strict", 
            chain = "both", 
            scale = TRUE) +
  theme(axis.text.x = element_text(angle=35, hjust=0.7),
        legend.position = "none") +
  labs(x=NULL) + ylim(0,100)

clonalQuant(combined_tcr,
            cloneCall = "strict",
            group.by = "type",
            scale=T) +
  theme(legend.position = "none") +
  labs(x=NULL) 

# clonal abundance
clonalAbundance(combined_tcr,
                cloneCall = "strict",
                scale=F)

clonalAbundance(combined_tcr,
                cloneCall = "strict",
                scale=T)

clonalLength(combined_tcr,
             cloneCall = "nt",
             chain="both")

# merge in with Seurat
int_seu <- LoadSeuratRds("results/seurat_cluster_naming.microglia/cell_named.microglia_subtype.seurat.RDS")
metadata <- int_seu@meta.data

test_barcodes <- combined_tcr[[1]]$barcode

# merge em in
int_seu <- combineExpression(combined_tcr,
                             int_seu,
                             cloneCall="gene",
                             group.by = "sample",
                             proportion = T)
colorblind_vector <- hcl.colors(n=7, palette = "inferno", fixup = TRUE)


DimPlot(int_seu, group.by = "cloneSize", reduction="umap.harmony", raster=F) +
  scale_color_manual(values=rev(colorblind_vector[c(1,3,4,5,7)])) +
  labs(x="UMAP 1", y="UMAP 2")
ggsave(paste0(out_dir, "total_umap.clone_size.png"), width=8, height=6)


DimPlot(int_seu, group.by = "cloneSize", reduction="umap.harmony",
        split.by = "orig.ident", ncol=3, raster=F) +
  scale_color_manual(values=rev(colorblind_vector[c(1,3,4,5,7)]))
ggsave(paste0(out_dir, "per_sample_umap.clone_size.png"), width=10, height=8)

Idents(int_seu) <- "cell_cluster.microglia_subtype"

clonalOverlay(int_seu, reduction="umap.harmony", facet.by = "orig.ident")



