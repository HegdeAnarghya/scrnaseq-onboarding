# Exploring the stem cell data

# Load required packages
library(Seurat)
library(dplyr)
library(ggplot2)

set.seed(1)

# Loading the skin_seurat.rds
path <- gx_get(16)
skin <- readRDS(path)

skin
table(skin$subj, skin$age)

# the stem/progenitor-like group: authors' cluster 7
stem <- subset(skin, cells = colnames(skin)[as.character(skin$authors_cluster) == "7"])
stem
table(stem$subj, stem$age)

# The paper mentions Cluster 7 and 15 as epidermal stem cells and other undifferentiated progenitors
# (KRT5, KRT14, TP63, ITGA6, ITGB1)
# The paper mentions cluster 5 as differentiated keratinocytes (KRT1, KRT10, SBSN, KRTDAP)

basal <- c("KRT5", "KRT14", "TP63", "ITGA6", "ITGB1") # From paper: stem / undifferentiated
diff <- c("KRT1", "KRT10", "SBSN", "KRTDAP") # From paper: differentiated keratinocytes
other <- "DCN"   # one of the fibroblast marker, as a negative control

genes <- c(basal, diff, other)
setdiff(genes, rownames(skin))  # genes missing from the data (expecting empty)

# Plot 1: all authors' clusters (compare 7 and 15 with 5 and with the fibroblast clusters 1, 2, 3, 9)
ggsave("stem_markers_by_cluster.png",
       DotPlot(skin, features = genes, group.by = "authors_cluster") + RotatedAxis(),
       width = 11, height = 6, dpi = 300)

# Plot 2: cluster 7 only, one row per donor (is it the same cell type in all donors?)
ggsave("stem_markers_by_donor.png",
       DotPlot(stem, features = genes, group.by = "subj") + RotatedAxis(),
       width = 9, height = 4, dpi = 300)
