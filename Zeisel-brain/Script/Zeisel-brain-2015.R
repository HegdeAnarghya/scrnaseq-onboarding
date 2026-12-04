# Question: Which brain cell types expressgenes associated to ageing most strongly in young mice?

# Install and Load packages
# install.packages(c("Seurat", "BiocManager", "dplyr", "patchwork"))
# BiocManager::install("scRNAseq")
library(Seurat)
library(dplyr)
library(patchwork)
library(SingleCellExperiment)
library(scRNAseq)
library(msigdbr)

# Download and create the object
sce <- scRNAseq::fetchDataset("zeisel-brain-2015", "2023-12-14", realize.assays = TRUE)
counts <- as(counts(sce), "CsparseMatrix")
brain <- CreateSeuratObject(counts, meta.data = as.data.frame(colData(sce)), min.cells = 3, min.features = 200)
brain

# Quality control
grep("^mt", rownames(brain), value = TRUE) # Check if mitochondrial genes are present
brain[["percent.mt"]] <- PercentageFeatureSet(brain, pattern = "^mt-")

# visualize QC
brain$orig.ident <- "zeisel"
Idents(brain) <- "orig.ident"
png("qc_violin_zeisel.png", width = 3000, height = 1500, res = 300)
VlnPlot(brain, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1) & NoLegend()
dev.off()

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used for anything calculated by the object, i.e. columns in object metadata, PC scores etc.

plot1 <- FeatureScatter(brain, feature1 = "nCount_RNA", feature2 = "percent.mt") 
plot2 <- FeatureScatter(brain, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") 
png("qc_FeatureScatter_zeisel.png", width = 3000, height = 1500, res = 300)
plot1 + plot2
dev.off()

# Skipping subset(): Many cells have more than 2500 genes and up to 8k, so large share would be lost if subsetted.
# Many cells have >5% mt; min.features =200 were already applied.

# check data:
table(brain$nFeature_RNA < 2500 & brain$percent.mt < 5)
table(brain$percent.mt < 30)
# which cell types would lose cells?
table(brain$level1class, brain$percent.mt < 30)

# No filtering applied. A 30 % mt cut-off would remove 34 cells which are mostly endothelial-mural and astrocytes_ependymal

# Normalize data and find variable features
brain <- NormalizeData(brain)
brain <- FindVariableFeatures(brain, nfeatures = 2000)

top10 <- head(VariableFeatures(brain), 10)

png("VariableFeaturePlot.png", width = 3000, height = 1500, res = 300)
LabelPoints(plot = VariableFeaturePlot(brain), points = top10, repel = TRUE)
dev.off()

brain <- ScaleData(brain)
brain <- RunPCA(brain)

png("elbow_zeisel.png", width = 2000, height = 1500, res = 300)
ElbowPlot(brain, ndims = 40)
dev.off()
# Main elbow at PC 10 but with a decline after. So choosing dims 1:15 (including the margin here)

brain <- FindNeighbors(brain, dims = 1:15)
brain <- FindClusters(brain, resolution = 0.5)
brain <-RunUMAP(brain, dims = 1:15)

png("umap_zeisel.png", width = 2400, height = 1800, res = 300)
print(DimPlot(brain, reduction = "umap", label = TRUE))
dev.off()

# comparing clusters with author's cell types
table(brain$seurat_clusters, brain$level1class)

# check if any clusters have high mt
png("mt_by_cluster_zeisel.png", width = 2400, height = 1200, res = 300)
print(VlnPlot(brain, features = "percent.mt", group.by = "seurat_clusters", pt.size = 0.1) & NoLegend())
dev.off()
# Clusters 5 and 6 have the longest tails.

# Find markers
markers <- FindAllMarkers(brain, only.pos = TRUE)

top <- markers %>%
  group_by(cluster) %>%
  filter(avg_log2FC > 1, p_val_adj < 0.05) %>%
  slice_max(avg_log2FC, n = 10) %>%
  ungroup()

write.csv(markers, "markers_zeisel.csv", row.names = FALSE)

# markers of random clusters (to assess real subtypes, doublets and shared expressions)
top <- markers %>%
  group_by(cluster) %>%
  filter(avg_log2FC > 1, p_val_adj < 0.05, pct.1 > 0.25) %>%
  slice_max(avg_log2FC, n = 10) %>%
  ungroup()

top %>% filter(cluster %in% c(7, 10, 13, 16, 17)) %>%
  select(cluster, gene, avg_log2FC, pct.1, pct.2) %>%
  print(n = 50)

# the authors' finer labels
t2 <- table(brain$seurat_clusters, brain$level2class)
for (cl in c("7", "10", "13", "16", "17")) {
  cat("\nCluster", cl, "\n")
  print(t2[cl, t2[cl, ] > 0])
}
# The resultant 5 clusters are mostly mixtures (expressed in multiple clusters)
# Cluster 7, 10, 13, 16, 17

# A little digression 
# (the genes in the below gene list are some well-known genes in the respective category)
genes <- list(
  nutrient   = c("Mtor", "Igf1r", "Foxo3", "Prkaa2", "Sirt1", "Sirt6"),
  senescence = c("Cdkn1a", "Cdkn2a", "Trp53"),
  inflamm    = c("C1qa", "C1qb", "B2m", "Gfap", "Apoe")
)
setdiff(unlist(genes), rownames(brain))   # check missing genes
genes <- lapply(genes, intersect, rownames(brain))

png("dotplot_ageing_genes.png", width = 3600, height = 1800, res = 300)
print(DotPlot(brain, features = genes, group.by = "level1class") + RotatedAxis())
dev.off()

h <- msigdbr(species = "Mus musculus", collection = "H")
wanted <- c("HALLMARK_MTORC1_SIGNALING", "HALLMARK_INFLAMMATORY_RESPONSE",
            "HALLMARK_P53_PATHWAY")
sets <- lapply(wanted, function(s) intersect(h$gene_symbol[h$gs_name == s], rownames(brain)))

brain <- AddModuleScore(brain, features = sets, name = "hallmark")
colnames(brain@meta.data)[match(paste0("hallmark", 1:3), colnames(brain@meta.data))] <-
  c("mTORC1", "Inflammatory", "p53")

png("hallmark_scores.png", width = 3600, height = 1500, res = 300)
print(VlnPlot(brain, features = c("mTORC1", "Inflammatory", "p53"),
              group.by = "level1class", pt.size = 0, ncol = 3) & NoLegend())
dev.off()
# The above exploratory finding shows that in young mouse cortex and hippocampus, 
# inflammatory-response and p53-pathway gene-set scores differed by cell type.
# Microglia has the highest score and would be a reasonable candidate cell type to explore and examine ageing in mice


# Visualize markers
Idents(brain) <- "seurat_clusters"
sel <- c("Snap25", "Gad1", "Tbr1", "Mbp", "Aqp4", "C1qa", "Cldn5", "Acta2", "Foxj1")
sel <- intersect(sel, rownames(brain))

png("featureplot_markers.png", width = 3000, height = 2700, res = 300)
print(FeaturePlot(brain, features = sel, ncol = 3))
dev.off()

top <- markers %>%
  group_by(cluster) %>%
  filter(avg_log2FC > 1, p_val_adj < 0.05, pct.1 > 0.25) %>%
  slice_max(avg_log2FC, n = 5) %>%
  ungroup()

brain <- ScaleData(brain, features = union(VariableFeatures(brain), top$gene))

png("heatmap_markers.png", width = 3600, height = 4200, res = 300)
print(DoHeatmap(brain, features = top$gene) + NoLegend())
dev.off()

# Assign cell type names (derived from author's labels)
new.ids <- c("CA1 pyramidal", "Oligodendrocyte", "CA1 pyramidal", "SS pyramidal",
             "Interneuron", "Endothelial-mural", "Astrocyte-ependymal",
             "Mixed oligo/neuron", "Oligodendrocyte", "SS pyramidal",
             "Smooth muscle (mixed)", "Microglia", "Oligodendrocyte",
             "Mixed interneuron/ependymal", "CA1 pyramidal", "Oligodendrocyte",
             "Unresolved", "Microglia-like (mixed)", "Oligodendrocyte")
names(new.ids) <- levels(brain)
brain <- RenameIdents(brain, new.ids)
brain$celltype <- Idents(brain)

png("umap_annotated.png", width = 3600, height = 2400, res = 300)
print(DimPlot(brain, reduction = "umap", label = TRUE, repel = TRUE) + NoLegend())
dev.off()

# top genes driving PC1 and PC2
png("vizdimloadings.png", width = 2800, height = 2000, res = 300)
print(VizDimLoadings(brain, dims = 1:2, reduction = "pca"))
dev.off()

# single heatmap for PC1
png("dimheatmap_pc1.png", width = 2000, height = 2000, res = 300)
DimHeatmap(brain, dims = 1, cells = 500, balanced = TRUE)
dev.off()

# PCs 1 to 15, the ones used for clustering
png("dimheatmap_pc1_15.png", width = 3000, height = 5000, res = 300)
DimHeatmap(brain, dims = 1:15, cells = 500, balanced = TRUE)
dev.off()
