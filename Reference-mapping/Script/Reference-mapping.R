# Mapping and annotating query datasets

# Load required packages
library(Seurat)
library(SeuratData)
library(ggplot2)

InstallData('panc8')

# dataset preprocessing
panc8 <- LoadData('panc8')
table(panc8$tech)

# we will use data from 2 technologies for the reference
pancreas.ref <- subset(panc8, tech %in% c("celseq2", "smartseq2"))
pancreas.ref[["RNA"]] <- split(pancreas.ref[["RNA"]], f = pancreas.ref$tech)

# pre-process dataset (without integration)
pancreas.ref <- NormalizeData(pancreas.ref)
pancreas.ref <- FindVariableFeatures(pancreas.ref)
pancreas.ref <- ScaleData(pancreas.ref)
pancreas.ref <- RunPCA(pancreas.ref)
pancreas.ref <- FindNeighbors(pancreas.ref, dims=1:30)
pancreas.ref <- FindClusters(pancreas.ref)

pancreas.ref <- RunUMAP(pancreas.ref, dims = 1:30)
d <- DimPlot(pancreas.ref,group.by = c("celltype","tech"))
ggsave("DimPlot1.png", plot = d, width = 12, height = 8)

# Integrating datasets into a shared reference
pancreas.ref <- IntegrateLayers(
  object = pancreas.ref, method = CCAIntegration,
  orig.reduction = "pca", new.reduction = 'integrated.cca',
  verbose = FALSE)
pancreas.ref <- FindNeighbors(pancreas.ref,reduction='integrated.cca',dims=1:30)
pancreas.ref <- FindClusters(pancreas.ref)

pancreas.ref <- RunUMAP(pancreas.ref,reduction='integrated.cca',dims=1:30)
d1 <- DimPlot(pancreas.ref,group.by = c("tech","celltype"))
ggsave("DimPlot2.png", plot = d1, width = 12, height = 8)


# Cell type classification using an integrated reference

# select two technologies for the query datasets
pancreas.query <- subset(panc8, tech %in% c("fluidigmc1", "celseq"))
pancreas.query <- NormalizeData(pancreas.query)
pancreas.anchors <- FindTransferAnchors(reference = pancreas.ref, query = pancreas.query, dims = 1:30, reference.reduction="pca")
predictions <- TransferData(anchorset = pancreas.anchors, refdata = pancreas.ref$celltype, dims = 1:30)
pancreas.query <- AddMetaData(pancreas.query, metadata = predictions)

pancreas.query$prediction.match <- pancreas.query$predicted.id == pancreas.query$celltype
table(pancreas.query$prediction.match)

table(pancreas.query$predicted.id)

v <- VlnPlot(pancreas.query, c("REG1A", "PPY", "SST", "GHRL", "VWF", "SOX10"), group.by = "predicted.id") 
ggsave("VlnPlot1.png", plot = v, width = 12, height = 8)

# Unimodal UMAP Projection
pancreas.ref <- RunUMAP(pancreas.ref, dims = 1:30, reduction = "integrated.cca", return.model = TRUE)
pancreas.query <- MapQuery(
  anchorset = pancreas.anchors, 
  reference = pancreas.ref,
  query = pancreas.query,
  refdata = list(celltype = 'celltype'),
  reference.reduction = "pca", 
  reduction.model = 'umap'
)

# Visualizing the query cells alongside the reference
p1 <- DimPlot(pancreas.ref, reduction = "umap", group.by = "celltype", label = TRUE,
              label.size = 3 ,repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(pancreas.query, reduction = "ref.umap", group.by = "predicted.celltype", label = TRUE, 
              label.size = 3 ,repel = TRUE) + NoLegend() + ggtitle("Query transferred labels")
p <- p1 + p2
ggsave("Dimplot-alongside.png", plot = p, width = 12, height = 8)
