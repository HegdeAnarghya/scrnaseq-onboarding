# Cell-Cycle Scoring and Regression

# Load required packages
library(Seurat)
library(ggplot2)

# Read in the expression matrix
# The first row is header row, the first column is rownames
exp.mat <- read.table(file = "nestorawa_forcellcycle_expressionMatrix.txt", header = TRUE, as.is = TRUE, row.names = 1)

# Segregating the list of cell markers into markers of G2/M phase and markers of S phase
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

# Create the seurat object and complete the initialization steps
marrow <- CreateSeuratObject(counts = Matrix::Matrix(as.matrix(exp.mat), sparse = T))
marrow <- NormalizeData(marrow)
marrow <- FindVariableFeatures(marrow, selection.method = 'vst')
marrow <- ScaleData(marrow, features = rownames(marrow))

# Run PCA
marrow <- RunPCA(marrow, features = VariableFeatures(marrow), ndims.print = 6:10, nfeatures.print = 10)

png("DimHeatmap1.png", width = 1600, height = 1200, res = 200)
DimHeatmap(marrow, dims = c(8, 10))
dev.off()

# Assign cell-cycle scores

marrow <- CellCycleScoring(marrow, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

# view cell cycle scores an phase assignments
head(marrow[[]])

# Visualize the distribution of cell cycle markers across
png("RidgePlot.png", width = 1600, height = 1200, res = 200)
RidgePlot(marrow, features = c("PCNA","TOP2A","MCM6","MKI67"), ncol = 2)
dev.off()

# Running a PCA on cell cycle genes reveals that cells separate entirely by phase
# marrow <- RunPCA(marrow, features = c(s.genes, g2m.genes))

# check
head(rownames(marrow))

sum(s.genes %in% rownames(marrow))
sum(g2m.genes %in% rownames(marrow))

length(s.genes)
length(g2m.genes)

# checking scaled data
dim(marrow[["RNA"]]@scale.data) # error

# inspecting available layers
Layers(marrow[["RNA"]])

# check how many s phase and g2m genes are available for PCA
scaled.genes <- rownames(LayerData(marrow, assay = "RNA", layer = "scale.data"))

sum(s.genes %in% scaled.genes)
sum(g2m.genes %in% scaled.genes)

# creating a clean gene list and running PCA
cc.genes <- unique(c(s.genes, g2m.genes))

cc.genes <- intersect(cc.genes, scaled.genes)

length(cc.genes)

# PCA
marrow <- RunPCA(
  marrow,
  features = cc.genes
)

# Score cells according to their cell-cycle phase
marrow <- CellCycleScoring(
  marrow,
  s.features = s.genes,
  g2m.features = g2m.genes
)

# check if the scores were added to the metadata
head(marrow@meta.data[, c("S.Score", "G2M.Score", "Phase")])

png("DimPlot.png", width = 1600, height = 1200, res = 200)
DimPlot(marrow)
dev.off()

# Data check

# Number of cells
ncol(marrow)

# Number of genes
nrow(marrow)

# Available dimensional reductions
Reductions(marrow)

# Check the number of cells in each phase
table(marrow$Phase)

# Regress out (subtract) cell cycle scores during data scaling
marrow <- ScaleData(marrow, vars.to.regress = c('S.Score', 'G2M.Score'), features = rownames(marrow))

# Now, a PCA on the variable genes no longer returns components associated with cell cycle
marrow <- RunPCA(marrow, features = VariableFeatures(marrow), nfeatures.print = 10)

# When running a PCA on only cell cycle genes, cells no longer separate by cell-cycle phase
# using filtered gene list created earlier
cc.genes <- unique(c(s.genes, g2m.genes))

cc.genes <- intersect(cc.genes, scaled.genes)

marrow <- RunPCA(marrow, features = cc.genes)

png("DimPlot2.png", width = 1600, height = 1200, res = 200)
DimPlot(marrow)
dev.off()

# Alternative workflow:
marrow$CC.Difference <- marrow$S.Score - marrow$G2M.Score
marrow <- ScaleData(marrow, vars.to.regress = 'CC.Difference', features = rownames(marrow))

#cell cycle effects strongly mitigated in PCA
marrow <- RunPCA(marrow, features = VariableFeatures(marrow), nfeatures.print = 10)

# when running a PCA on cell cycle genes, actively proliferating cells remain distinct from G1 cells
#however, within actively proliferating cells, G2M and S phase cells group together
# Combine the cell-cycle genes
cc.genes <- unique(c(s.genes, g2m.genes))

# Keep only genes present in scaled.data
cc.genes <- intersect(cc.genes, scaled.genes)

# Run PCA
marrow <- RunPCA(marrow, features = cc.genes)

png("DimPlot3.png", width = 1600, height = 1200, res = 200)
DimPlot(marrow)
dev.off()
