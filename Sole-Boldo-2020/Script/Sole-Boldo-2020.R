# Assumed question: Does dermal fibroblast gene-set score differ between young and old men?
# Dataset used: Solé-Boldo et al. 2020, GEO GSE130973 (5 male donors, sun-protected skin)

# Setup:
set.seed(1) # helps in making random steps(UMAP, clustering) repeatable

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(msigdbr)

# check memory availability
system("cat /sys/fs/cgroup/memory.max")

# 1. Downloading the Filtered 10x files
# "Filtered" = droplets containing cells only; the "raw" files also contain empty droplets.
options(timeout = 1800) # allows 30 mins per download
dir.create("skin", showWarnings = FALSE)
base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130973/suppl/"
files <- c("GSE130973_barcodes_filtered.tsv.gz",  # one tag per cell; suffix -1..-5 = sample
           "GSE130973_genes_filtered.tsv.gz",     # Ensembl ID + gene symbol per row
           "GSE130973_matrix_filtered.mtx.gz")    # sparse counts, genes x cells
for (f in files) {
  if (!file.exists(file.path("skin", f))) # skip already downloaded files
    download.file(paste0(base, f), file.path("skin", f), mode = "wb") # "wb" = binary; prevents corruption
}
file.size(file.path("skin", files)) / 1e6 # MB; matrix must be ~62 MB

file.copy("skin/authors_metadata.csv", "authors_metadata.csv", overwrite = TRUE)
gx_put("authors_metadata.csv")

# 2. Extract Donor labels from authors' object
# The count matrix does not have donor/age information while the authors' Seurat object has them.
meta_file <- "skin/authors_metadata.csv"
if (!file.exists(meta_file)) {
  f <- "GSE130973_seurat_analysis_lyko.rds.gz"
  download.file(paste0(base, f), file.path("skin", f), mode = "wb")
  file.size(file.path("skin", f))     # must be ~ 460 mb, otherwise re-download
  # The file is gzip-compressed TWICE and readRDS() removes only one layer
  # (error: "unknown input format"), so remove the outer layer first.
  system("gunzip -c skin/GSE130973_seurat_analysis_lyko.rds.gz > skin/lyko.rds")
  old <- readRDS("skin/lyko.rds")
  write.csv(old@meta.data, meta_file)  # keep only the per-cell table
  rm(old); gc(); unlink("skin/lyko.rds")  # free RAM and ~460 MB of disk
}
meta <- read.csv(meta_file, row.names = 1)
colnames(meta)

# Confirm which barcode suffix belongs to which donor and age group
bc <- readLines(gzfile("skin/GSE130973_barcodes_filtered.tsv.gz"))
length(bc); length(unique(bc)) # 16062 cells = all unique
mean(bc %in% rownames(meta)) # ~ 0.96
suffix <- sub(".*-", "", rownames(meta))
table(meta$subj, suffix) # expecting one-to-one
table(meta$age, suffix) # expecting 1-2: young, 3-5: old

# 3. Building the Seurat object
# ReadMtx: feature.column = 2 -> uses gene Symbols (column 1 holds Ensembl IDs)
mat <- ReadMtx(mtx = "skin/GSE130973_matrix_filtered.mtx.gz",
               cells = "skin/GSE130973_barcodes_filtered.tsv.gz",
               features = "skin/GSE130973_genes_filtered.tsv.gz",
               feature.column = 2, cell.column = 1)

keep <- intersect(colnames(mat), rownames(meta)) # check for cells present in both sources
length(keep) # expect 15457

# min.cells = 3: drops genes seen in <3 cells; min.features = 200: drops cells with <200 genes
skin <- CreateSeuratObject(mat[, keep],
                           meta.data = meta[keep, c("subj", "age", "percent.mito")],
                           min.cells = 3, min.features = 200)
rm(mat); gc()
skin$authors_cluster <- factor(meta[colnames(skin), "integrated_snn_res.0.4"])

table(skin$subj, skin$age)

# Cells lost by min.features =200 (expect: 264, all from S2)
lost <- setdiff(keep, colnames(skin))
length(lost); table(meta[lost, "subj"])
summary(meta[lost, "nFeature_RNA"])

# 4. Quality control, per donor
# Per donor because, a low-quality donor must not be mistaken for an age effect
# percent.mt: dying cells lose cytoplasmic RNA (due to membrane leakage) but keep mitochondrial RNA
skin[["percent.mt"]] <- PercentageFeatureSet(skin, pattern = "^MT-")
summary(skin$percent.mt) # authors' cutoff is ~5

ggsave("qc_violin_skin.png",
       VlnPlot(skin, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
               group.by = "subj", pt.size = 0, ncol = 3) & NoLegend(),
       width = 12, height = 5, dpi = 300)

# 5. Standard Seurat workflow on ALL skin cells
skin <- NormalizeData(skin)
skin <- FindVariableFeatures(skin, nfeatures =2000)
skin <- ScaleData(skin)
skin <- RunPCA(skin)
ggsave("elbow_skin.png", ElbowPlot(skin, ndims = 40), width = 6, height = 5, dpi = 300)
# Elbow: variance per PC; where it flattens, the remaining PCs are mostly noise.
# Judgement call: dims = 1:20 (since skin has many cell types)

skin <- FindNeighbors(skin, dims = 1:20)
skin <- FindClusters(skin, resolution = 0.5)
skin <- RunUMAP(skin, dims = 1:20)

# Donor-effect check: does a cluster come entirely from one donor?
tab <- table(skin$seurat_clusters, skin$subj)
tab

round(prop.table(tab, 1), 2)       # row shares; ~1.0 in one donor = donor-specific (cluster 4 = 99% S3)
table(skin$seurat_clusters, skin$authors_cluster)           # clusters vs authors' integrated clusters

ggsave("umap_skin.png",
       DimPlot(skin, group.by = "seurat_clusters", label = TRUE) +
         DimPlot(skin, group.by = "subj") + DimPlot(skin, group.by = "age"),
       width = 16, height = 5, dpi = 300)

saveRDS(skin, "skin_seurat.rds")
file.size("skin_seurat.rds") / 1e6
gx_put("skin_seurat.rds")


# 6. Which clusters are fibroblasts?
# # Marker genes: fibroblasts DCN/COL1A1/COL1A2/COL3A1/LUM/PDGFRA/FBLN1/CFD;
# immune PTPRC; keratinocytes KRT5/KRT14; endothelial PECAM1/VWF; mural ACTA2/RGS5.
# Dot size = % of cells expressing; colour = relative average (comparable only between groups).
markers_all <- c("DCN", "COL1A1", "COL1A2", "COL3A1", "LUM", "PDGFRA", "FBLN1", "CFD",
                 "PTPRC", "KRT5", "KRT14", "PECAM1", "VWF", "ACTA2", "RGS5")
ggsave("markers_by_authors_cluster.png",
       DotPlot(skin, features = markers_all, group.by = "authors_cluster") + RotatedAxis(),
       width = 14, height = 6, dpi = 300)
ggsave("markers_by_our_cluster.png",
       DotPlot(skin, features = markers_all, group.by = "seurat_clusters") + RotatedAxis(),
       width = 14, height = 6, dpi = 300)
table(skin$authors_cluster, skin$subj)

# Using the authors' integrated clusters 1, 2, 3, 9: they mix donors, so cell-type assignment
# is less affected by donor effects. (not integrated here but age and donor are perfectly confounded, so integration could remove real age signal)

# 7. Subset fibroblasts and re-run workflow
fib_ids <- c("1", "2", "3", "9")
fib <- subset(skin, cells = colnames(skin)[as.character(skin$authors_cluster) %in% fib_ids])
fib$authors_cluster <- droplevels(fib$authors_cluster)
fib # expect 5948 cells
table(fib$subj, fib$age)
round(prop.table(table(fib$subj, fib$authors_cluster), 1), 2) # subtype mix per donor

# Variable genes and PCs are recomputed because the strongest variation across ALL
# skin cells is cell type; inside fibroblasts the structure is subtler.
fib <- NormalizeData(fib)
fib <- FindVariableFeatures(fib, nfeatures = 2000)
fib <- ScaleData(fib)
fib <- RunPCA(fib)
ggsave("elbow_fib.png", ElbowPlot(fib, ndims = 30), width = 6, height = 5, dpi = 300)

fib_dims <- 1:15
fib <- FindNeighbors(fib, dims = fib_dims)
fib <- FindClusters(fib, resolution = 0.5)
fib <- RunUMAP(fib, dims = fib_dims)
ggsave("umap_fib.png",
       DimPlot(fib, group.by = "seurat_clusters", label = TRUE) +
         DimPlot(fib, group.by = "authors_cluster", label = TRUE) +
         DimPlot(fib, group.by = "subj") + DimPlot(fib, group.by = "age"),
       width = 20, height = 5, dpi = 300)

tab_fc <- table(fib$seurat_clusters, fib$subj); tab_fc # check for donor-specific clusters

# 8. What are the 4 fibroblast subtypes?
# Wilcoxon test per subtype vs the rest; downsampled to 500 cells per group for speed.
# p-values are optimistic: the groups were defined from the same data.

Idents(fib) <- "authors_cluster"
fm <- FindAllMarkers(fib, only.pos = TRUE, logfc.threshold = 0.5,
                     min.pct = 0.25, max.cells.per.ident = 500)
fm %>% group_by(cluster) %>% filter(p_val_adj < 0.05) %>%
  slice_max(avg_log2FC, n = 10) %>% ungroup() %>% print(n = Inf)

write.csv(fm, "fibroblast_subtype_markers.csv", row.names = FALSE)

# 9. Fixing gene sets before scoring
# Using published sets (MSigDB) so that we are not obligated to pick genes that give nice result
h  <- msigdbr(species = "Homo sapiens", collection = "H")    # Hallmark sets
c2 <- msigdbr(species = "Homo sapiens", collection = "C2")   # large table; freed below
unique(c2$gs_name[grepl("SEN_MAYO|EXTRACELLULAR_MATRIX_ORGANIZATION", c2$gs_name)]) 

pick <- c("HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
          "HALLMARK_P53_PATHWAY", "HALLMARK_MTORC1_SIGNALING",
          "SAUL_SEN_MAYO", "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION")
allsets <- rbind(h, c2)
sets <- lapply(pick, function(s) unique(allsets$gene_symbol[allsets$gs_name == s]))
names(sets) <- pick
rm(h, c2, allsets); gc()

# Coverage: the data uses an older gene annotation, so some set genes may be missing
t(sapply(sets, function(g) c(total = length(g), found = sum(g %in% rownames(fib)))))
# flagging a set if under ~70% of its genes are found.

# 10. Scoring each fibroblast
# AddModuleScore = mean expression of the set minus mean of expression-matched control
# genes (binned by average expression). It is RELATIVE: 0 has no biological meaning.
set_genes <- lapply(sets, intersect, rownames(fib))
set_genes <- set_genes[sapply(set_genes, length) >= 10]      # drop near-empty sets

score_cols <- c()
for (nm in names(set_genes)) {
  fib <- AddModuleScore(fib, features = list(set_genes[[nm]]), name = "tmp", seed = 1)
  short <- sub("^(HALLMARK_|SAUL_|REACTOME_)", "", nm)       # shorter column name
  fib[[short]] <- fib$tmp1; fib$tmp1 <- NULL
  score_cols <- c(score_cols, short)
}
score_cols


saveRDS(fib, "skin_fibroblasts_scored.rds")
file.size("skin_fibroblasts_scored.rds") / 1e6
gx_put("skin_fibroblasts_scored.rds")

# 11. Comparing groups PER DONOR
# ~6,000 cells but only 5 people; cells from one person are not independent
# (pseudoreplication), so averaged per donor and plot 5 dots per gene set.
md <- fib@meta.data
donor_tab <- md %>% group_by(subj, age) %>%
  summarise(n = n(), across(all_of(score_cols), mean), .groups = "drop")
print(donor_tab, width = Inf)

long <- pivot_longer(donor_tab, all_of(score_cols), names_to = "set", values_to = "score")
long$age <- factor(long$age, levels = c("YOUNG", "OLD"))

p <- ggplot(long, aes(age, score, colour = subj)) +
  geom_point(size = 3) +
  stat_summary(aes(x = age, y = score, group = age), inherit.aes = FALSE,
               fun = mean, fun.min = mean, fun.max = mean,
               geom = "crossbar", width = 0.5) +             # group mean
  facet_wrap(~ set, scales = "free_y") + theme_bw()
ggsave("donor_scores.png", p, width = 12, height = 7, dpi = 300)  

# No p-values: with 2 vs 3 donors there are 10 possible groupings, so even perfect
# separation gives a two-sided exact p of 0.2. I report differences and ranges instead.
diff_tab <- long %>% group_by(set) %>%
  summarise(young = mean(score[age == "YOUNG"]), old = mean(score[age == "OLD"]),
            old_minus_young = old - young,
            fully_separated = max(score[age == "YOUNG"]) < min(score[age == "OLD"]) |
              min(score[age == "YOUNG"]) > max(score[age == "OLD"]),
            .groups = "drop")
print(diff_tab, width = Inf)                                

# Within each subtype: separates "different subtype mix" from "different expression".
# Groups under 30 cells are dropped (my choice); subtype 9 has only 29 cells in S4.
sub_tab <- md %>% group_by(subj, age, authors_cluster) %>% filter(n() >= 30) %>%
  summarise(cells = n(), across(all_of(score_cols), mean), .groups = "drop")
print(sub_tab, n = Inf, width = Inf)  

# 12. Robustness checks
# (a) Sequencing depth: remove the linear effect of genes detected per cell, then
# compare donors again (S5 has the fewest genes per cell).
for (s in score_cols) md[[paste0(s, "_adj")]] <- resid(lm(md[[s]] ~ log10(md$nFeature_RNA)))
adj_tab <- md %>% group_by(subj, age) %>%
  summarise(median_genes = median(nFeature_RNA), across(ends_with("_adj"), mean), .groups = "drop")
print(adj_tab, width = Inf)

# (b) Leave one donor out: does the old-minus-young direction hold?
# Leaving out a young donor leaves 1 vs 3, so that run is only a sign check.
loo <- bind_rows(lapply(unique(as.character(long$subj)), function(d) {
  x <- long %>% filter(subj != d) %>% group_by(set, age) %>%
    summarise(m = mean(score), .groups = "drop") %>%
    pivot_wider(names_from = age, values_from = m)
  x$diff <- x$OLD - x$YOUNG; x$left_out <- d; x
}))
loo %>% select(set, left_out, diff) %>%
  pivot_wider(names_from = left_out, values_from = diff)
# Call a result "consistent" only if the sign agrees in the raw data, depth-adjusted
# data, all leave-one-out runs and the main subtypes. Otherwise: inconclusive.

# 13. Save everything
write.csv(donor_tab, "donor_scores.csv", row.names = FALSE)
write.csv(diff_tab,  "group_differences.csv", row.names = FALSE)
write.csv(sub_tab,   "subtype_scores.csv", row.names = FALSE)

for (f in c("donor_scores.csv", "group_differences.csv", "subtype_scores.csv",
            "fibroblast_subtype_markers.csv", "qc_violin_skin.png", "elbow_skin.png",
            "umap_skin.png", "elbow_fib.png", "umap_fib.png", "donor_scores.png",
            "markers_by_authors_cluster.png", "markers_by_our_cluster.png")) gx_put(f)
