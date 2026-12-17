# Pseudobulk DE: OLD vs YOUNG fibroblasts

# objective: Identify age-associated gene expression changes across all fibroblasts.

# Biological replicates: 
# Young donors: S1, S2
# Old donors: S3, S4, S5

# DE methods used on same genes:
# edgeR (quasi-likelihood)
# limma-voom
# DESeq2

# Interpretation:
# Positive logFC = higher expression in old donors
# Negative logFC = higher expression in young donors

# Load required packages
library(Seurat)
library(dplyr)
library(tibble)

library(edgeR)
library(limma)
library(DESeq2)

set.seed(1)

# 1. Load the saved fibroblast object 
path <- gx_get(17)       # Retrieves the saved fibroblast object from galaxy storage
fib  <- readRDS(path)
table(fib$subj, fib$age)  # expect S1 903, S2 889, S3 1185, S4 591, S5 2380

# 2. Aggregate RAW counts per donor 

# Sum the raw RNA counts across all fibroblast cells belonging to each donor
# This creates one pseudobulk expression profile per donor
# Donors (rather than individual cells) are treated as biological replicates

# Raw counts are used because edgeR and DESeq2 require count data as input.

pb <- AggregateExpression(fib, group.by = "subj", assays = "RNA")$RNA

# Convert the aggregated count matrix into a standard matrix of integers
# Integer counts are required for the negative binomial models used by edgeR and DESeq2
pb <- round(as.matrix(pb))

# Assign the age group to each donor
# Young is set as the reference group, so positive logFC represents higher expression in old donors
age <- factor(ifelse(colnames(pb) %in% c("S1", "S2"), "YOUNG", "OLD"),
              levels = c("YOUNG", "OLD"))   # YOUNG is the reference level
# Check the total number of aggregated RNA counts per donor
# Helps identify differences in sequencing depth between samples
data.frame(donor = colnames(pb), age, total_counts = colSums(pb)) 

# 3. Filter low-count genes 
# Remove genes with insufficient expression across the samples
# Low expressed genes provide little statistical information and can increase the multiple-testing burden

# filterByExpr() uses edgeR's expression filtering criteria.
# Filtering is performed ONCE so all three DE methods analyse exactly the same genes.
keep <- filterByExpr(DGEList(pb, group = age), group = age) 

# Retain only genes that passes the expression filter
pb_f <- pb[keep, ]
# check. Provides the total number of genes tested in the DE analysis
c(genes_before = nrow(pb), genes_after = nrow(pb_f))                  

# Define the experimental design
# Creating a design matrix describing the comparison between young and old donors
# The intercept represents young (ref group)
# The coefficient ageOLD represents the difference OLD-YOUNG
design <- model.matrix(~ age)       

# 4. edgeR (quasi-likelihood)

# Create an edgeR DGEList containing the filtered pseudobulk counts and group information
y <- DGEList(counts = pb_f, group = age)

# Apply TMM normalisation to account for differences in library sizes and RNA composition between donors
y <- calcNormFactors(y)                     # TMM normalisation (library-size differences)
y <- estimateDisp(y, design)                # dispersion estimates

# Fit a quasi-likelihood negative binomial model.
# The quasi-likelihood framework provides robust statistical testing
# Test the ageOLD coefficient to identify genes differentially expressed between old and young fibroblast samples.

# n = Inf returns all tested genes.
# sort.by = "none" preserves the original gene order.
# rownames_to_column() stores gene names in an explicit column.

res_edger <- topTags(
  glmQLFTest(glmQLFit(y, design), coef = "ageOLD"),
  n = Inf,
  sort.by = "none"
)$table %>%
  rownames_to_column("gene")

# 6. Differential expression analysis using limma-voom

# Transform the count data into log2 counts per million (log-CPM).
# voom also estimates precision weights based on the mean-variance relationship.
# These weights allow limma to model RNA-seq count data using linear models.

v <- voom(y, design)

# Fit a linear model to the voom-transformed expression data.
# Apply empirical Bayes moderation to improve variance estimation, particularly important when the number of biological replicates is small.

# Test ageOLD to identify genes with higher or lower expression in old donors.
# Return all genes and convert gene names into a column.

res_voom <- topTable(
  eBayes(lmFit(v, design)),
  coef = "ageOLD",
  number = Inf,
  sort.by = "none"
) %>%
  rownames_to_column("gene")



# 7. Differential expression analysis using DESeq2

# Create a DESeq2 dataset using the same filtered raw counts.
# colData contains the age information for each donor.
# The design specifies age as the variable being tested.

dds <- DESeqDataSetFromMatrix(
  countData = pb_f,
  colData = data.frame(age = age, row.names = colnames(pb_f)),
  design = ~ age
)

# Run the DESeq2 pipeline:
# - Estimate size factors for library normalisation.
# - Estimate gene-wise dispersions.
# - Fit negative binomial models.
# - Perform Wald tests for differential expression.

dds <- DESeq(dds)

# Extract the comparison OLD versus YOUNG.
# Positive log2FoldChange = higher expression in OLD.
# Negative log2FoldChange = higher expression in YOUNG.

# padj represents the multiple-testing-adjusted P-value (FDR).
# Some padj values may be NA because of independent filtering or outlier handling.

res_deseq <- as.data.frame(
  results(dds, contrast = c("age", "OLD", "YOUNG"))
) %>%
  rownames_to_column("gene")


# 8. Combine results from all three differential expression methods

# Combine the three result tables into one table using gene names.

# For each gene, retain:
# - logFC: estimated direction and magnitude of expression change.
# - p: nominal P-value.
# - fdr: multiple-testing-adjusted P-value.

# Combining the results allows direct comparison of effect sizes and statistical evidence across the three methods.

comb <- res_edger %>%
  select(
    gene,
    logFC_edgeR = logFC,
    p_edgeR = PValue,
    fdr_edgeR = FDR
  ) %>%
  left_join(
    res_voom %>%
      select(
        gene,
        logFC_voom = logFC,
        p_voom = P.Value,
        fdr_voom = adj.P.Val
      ),
    by = "gene"
  ) %>%
  left_join(
    res_deseq %>%
      select(
        gene,
        logFC_deseq = log2FoldChange,
        p_deseq = pvalue,
        fdr_deseq = padj
      ),
    by = "gene"
  )

# 9. Compare the number of FDR-significant genes between methods

# Count how many genes pass FDR < 0.05 and FDR < 0.10 in each method.
# FDR correction accounts for the large number of genes tested simultaneously.

# na.rm = TRUE excludes genes with missing adjusted P-values.

sapply(
  c(edgeR = "fdr_edgeR", voom = "fdr_voom", DESeq2 = "fdr_deseq"),
  function(col) c(
    fdr_below_0.05 = sum(comb[[col]] < 0.05, na.rm = TRUE),
    fdr_below_0.10 = sum(comb[[col]] < 0.10, na.rm = TRUE)
  )
) 


# 10. Compare logFC estimates between the three methods

# Calculate pairwise Pearson correlations between log fold changes.
# This evaluates whether the three methods agree on the direction and magnitude of age-associated gene expression changes.

# High correlations indicate agreement in estimated effect sizes.
# pairwise.complete.obs allows correlations to be calculated using all available pairs when some estimates are missing.

round(
  cor(
    comb[, c("logFC_edgeR", "logFC_voom", "logFC_deseq")],
    use = "pairwise.complete.obs"
  ),
  2
) 

# 11. Donor-level expression consistency check

# Calculate TMM-normalised log2 counts per million for each gene and donor.
# These values allow us to compare the expression levels of individual donors after accounting for differences in library size and RNA composition.

lcpm <- cpm(y, log = TRUE, prior.count = 1)

# Explicitly define young and old donor groups.
young <- c("S1", "S2")
old   <- c("S3", "S4", "S5")

# Extract the expression values for the genes included in the combined DE table.
l <- lcpm[comb$gene, , drop = FALSE]

# Check whether the expression level in every old donor is higher than the expression level in both young donors.
# This is a stringent donor-level consistency criterion.
comb$all_old_above_young <- apply(
  l, 1,
  function(x) min(x[old]) > max(x[young])
)

# Check the opposite pattern:
# Expression must be higher in every young donor than in every old donor.
comb$all_young_above_old <- apply(
  l, 1,
  function(x) max(x[old]) < min(x[young])
)


# 12. Identify consensus age-associated genes

# Define consensus genes using three complementary criteria:

# 1. Direction of change must agree across all three DE methods.
# 2. Nominal P-value must be below 0.05 in all three methods.
# 3. Expression must show consistent ordering across individual donors.

# Nominal P-values are used here because FDR significance is limited.

comb <- comb %>%
  mutate(
    
    # Genes with positive logFC in all three methods:
    # consistently higher expression in OLD donors.
    up_all_methods =
      logFC_edgeR > 0 &
      logFC_voom > 0 &
      logFC_deseq > 0,
    
    # Genes with negative logFC in all three methods:
    # consistently higher expression in YOUNG donors.
    down_all_methods =
      logFC_edgeR < 0 &
      logFC_voom < 0 &
      logFC_deseq < 0,
    
    # Require nominal P < 0.05 in all three methods.
    p_all_below_0.05 =
      p_edgeR < 0.05 &
      p_voom < 0.05 &
      p_deseq < 0.05
  )


# Select genes consistently increased in OLD donors.
# All three methods must agree, all P-values must be below 0.05, and all old donors must have higher expression than both young donors.
# Arrange genes by edgeR P-value, from most to least significant.

cons_up <- comb %>%
  filter(
    up_all_methods,
    p_all_below_0.05,
    all_old_above_young
  ) %>%
  arrange(p_edgeR)


# Select genes consistently decreased in old donors.
# All three methods must agree, all P-values must be below 0.05, and all young donors must have higher expression than every old donor.

cons_down <- comb %>%
  filter(
    down_all_methods,
    p_all_below_0.05,
    all_young_above_old
  ) %>%
  arrange(p_edgeR)


# Summarise the total number of genes tested and the number of consensus genes increased or decreased in OLD donors.

c(
  tested = nrow(comb),
  consensus_up_in_old = nrow(cons_up),
  consensus_down_in_old = nrow(cons_down)
) 


# Display the 20 most statistically significant consensus genes with increased expression in OLD donors.
print(head(cons_up, 20))

# Display the 20 most statistically significant consensus genes with decreased expression in OLD donors.
print(head(cons_down, 20))


# 13. Multidimensional scaling (MDS): visualise donor-level expression patterns

# MDS represents the similarity between donor pseudobulk samples in two dimensions.
# Samples with similar overall expression profiles appear closer together.

# This allows for the investigation whether donors cluster according to age and whether there is substantial variation between individual donors.

# Red = OLD donors.
# Blue = YOUNG donors.

png("pb_mds.png", width = 1200, height = 1000, res = 200)

# Generate the MDS plot using normalised log-CPM expression values.
plotMDS(
  lcpm,
  labels = colnames(lcpm),
  col = ifelse(age == "OLD", "red", "blue")
)

dev.off()


# 14. Save and export the results

write.csv(
  comb,
  "pseudobulk_DE_all_methods.csv",
  row.names = FALSE
)

write.csv(
  cons_up,
  "pseudobulk_consensus_up_in_old.csv",
  row.names = FALSE
)

write.csv(
  cons_down,
  "pseudobulk_consensus_down_in_old.csv",
  row.names = FALSE
)

# Upload all result files and the MDS plot to Galaxy storage.
for (f in c(
  "pseudobulk_DE_all_methods.csv",
  "pseudobulk_consensus_up_in_old.csv",
  "pseudobulk_consensus_down_in_old.csv",
  "pb_mds.png"
)) gx_put(f)
