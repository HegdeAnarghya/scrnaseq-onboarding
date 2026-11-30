# Introduction to cRNA-seq integration

# Goals: 1. Identify cell sub-populations that are present in both datasets.
# 2. Obtain cell type markers that are conserved in both control and stimulated cells.
# 3. Compare the datasets to find cell-type specific responses to stimulation.

# Load required packages
library(shiny)
library(Seurat)
library(glmGamPoi)
# packageVersion("glmGamPoi")
# remotes::install_github("satijalab/seurat-data")
library(SeuratData)
library(patchwork)
library(ggplot2)
library(metap)
library(multtest)
library(cowplot)

# install SeuratData datasets
InstallData('ifnb')

# load dataset
ifnb <- LoadData('ifnb')

# split the RNA measurements into two layers
# one for control cells, one for stimulated cells

ifnb[["RNA"]] <- split(ifnb[["RNA"]], f = ifnb$stim)
ifnb

# Perform analysis without integration

# Run standard analysis workflow
ifnb <- NormalizeData(ifnb)
ifnb <- FindVariableFeatures(ifnb)
ifnb <- ScaleData(ifnb)
ifnb <- RunPCA(ifnb)
ifnb <- FindNeighbors(ifnb, dims=1:30, reduction = 'pca')
ifnb <- FindClusters(ifnb, resolution = 2)

ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = 'pca', reduction.name = 'umap.unintegrated')
d <- DimPlot(ifnb, reduction = 'umap.unintegrated', group.by=c('stim','seurat_clusters'))
ggsave("Dimplot.png", plot=d, width = 12, height = 8)

# Perform integration/alignment
ifnb <- IntegrateLayers(
  object = ifnb, method = CCAIntegration,
  orig.reduction = "pca", new.reduction = 'integrated.cca',
  verbose = FALSE
)

# re-join layers after integration
ifnb[["RNA"]] <- JoinLayers(ifnb[["RNA"]])

ifnb <- FindNeighbors(ifnb, reduction = "integrated.cca", dims = 1:30)
ifnb <- FindClusters(ifnb, resolution = 1)

ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = 'integrated.cca')

# Visualization
d1 <- DimPlot(ifnb, reduction = 'umap', group.by = c('stim', 'seurat_annotations'))
ggsave("Dimplot1.png", plot=d1, width = 12, height = 8)

# To visualize two conditions side-by side
d2 <- DimPlot(ifnb, reduction = "umap", split.by = "stim")
ggsave("Dimplot2.png", plot=d2, width = 12, height = 8)

# Identify conserved cell type markers
Idents(ifnb) <- "seurat_annotations"
nk.markers <- FindConservedMarkers(ifnb, ident.1 = "NK", grouping.var = "stim", verbose = FALSE)
head(nk.markers)

# Plot 2-3 strong marker genes for each of the 14 clusters
Idents(ifnb) <- factor(
  Idents(ifnb),
  levels = c("pDC", "Eryth","Mk", "DC", "CD14 Mono", "CD16 Mono", "B Activated", "B", "CD8 T", "NK", "T activated", "CD4 Naive T", "CD4 Memory T"))

markers.to.plot <- c("CD3D","CREM","HSPH1","SELL","GIMAP5","CACYBP","GNLY","NKG7","CCL5","CD8A","MS4A1","CD79A","MIR155HG","NME1","FCGR3A","VMO1","CCL2","S100A9","HLA-DQA1","GPR183","PPBP","GNG11","HBA2","HBB","TSPAN13","IL3RA","IGJ","PRSS57")
dp <- DotPlot(ifnb, features = markers.to.plot, cols = c('blue', 'red'), dot.scale = 8, split.by = "stim") + RotatedAxis()
ggsave("Dotplot.png", plot=dp, width = 12, height = 8)

# Identify differentially expressed genes across conditions

theme_set(theme_cowplot())

aggregate_ifnb <- AggregateExpression(ifnb,group.by = c("seurat_annotations","stim"),return.seurat = TRUE)
genes.to.label = c("ISG15", "LY6E", "IFI6", "ISG20", "MX1", "IFIT2", "IFIT1", "CXCL10", "CCL8")

p1 <- CellScatter(aggregate_ifnb, "CD14 Mono_CTRL","CD14 Mono_STIM",highlight = genes.to.label)
p2 <- LabelPoints(plot = p1, points = genes.to.label, repel = TRUE)

p3 <- CellScatter(aggregate_ifnb, "CD4 Naive T_CTRL","CD4 Naive T_STIM",highlight = genes.to.label)
p4 <- LabelPoints(plot = p3, points = genes.to.label, repel = TRUE)

p <- p2 + p4
ggsave("CellScatter.png", plot=p, width = 12, height = 8)

# Find Markers
ifnb$celltype.stim <- paste(ifnb$seurat_annotations, ifnb$stim, sep = "_")
Idents(ifnb) <- "celltype.stim"
b.interferon.response <- FindMarkers(ifnb, ident.1 = "B_STIM", ident.2 = "B_CTRL", verbose = FALSE)
head(b.interferon.response, n = 15)

f <- FeaturePlot(ifnb, features = c("CD3D", "GNLY", "IFI6"), split.by = "stim", max.cutoff = 3, cols = c("grey", "red"), reduction='umap')
ggsave("FeaturePlot.png", plot=f, width = 12, height = 8)

plots <- VlnPlot(ifnb, features = c("LYZ", "ISG15", "CXCL10"), split.by = "stim", group.by = "seurat_annotations", pt.size = 0, combine = FALSE)
v <- wrap_plots(plots = plots, ncol = 1)
ggsave("VlnPlot.png", plot=v, width = 12, height = 8)

# ====
# Perform integration with SCTransform-normalized datasets
ifnb <- LoadData('ifnb')

# split datasets and process without integration
ifnb[["RNA"]] <- split(ifnb[["RNA"]], f=ifnb$stim)
ifnb <- SCTransform(ifnb)
ifnb <- RunPCA(ifnb)
ifnb <- RunUMAP(ifnb,dims = 1:30)
a <- DimPlot(ifnb,reduction = 'umap',group.by = c("stim","seurat_annotations"))
ggsave("DimPlot-anno.png", plot=a, width = 12, height = 8)


# integrate datasets
ifnb <- IntegrateLayers(object = ifnb, 
                        method = CCAIntegration,
                        normalization.method="SCT",
                        verbose = F)
ifnb <- FindNeighbors(ifnb,reduction = 'integrated.dr',dims = 1:30)
ifnb <- FindClusters(ifnb,resolution = 0.6)

ifnb <- RunUMAP(ifnb,dims = 1:30,reduction = 'integrated.dr')
a1 <- DimPlot(ifnb,reduction = 'umap',group.by = c("stim","seurat_annotations"))
ggsave("Dimplot-anno1.png", plot = a1, width = 12, height= 8)

# perform differential expression
ifnb <- PrepSCTFindMarkers(ifnb)
ifnb$celltype.stim <- paste(ifnb$seurat_annotations, ifnb$stim, sep = "_")
Idents(ifnb) <- 'celltype.stim'
b.interferon.response <- FindMarkers(ifnb, ident.1 = "B_STIM", ident.2 = "B_CTRL", verbose = FALSE)
head(b.interferon.response, n = 15)

# Save the seurat object
saveRDS(ifnb, file = "ifnb_processed.rds")
