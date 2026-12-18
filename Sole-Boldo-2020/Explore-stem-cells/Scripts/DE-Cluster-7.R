# Pseudobulk DE analysis: Cluster 7 (Stem fibroblasts)

# Objective:
# Identify genes that are differentially expressed between OLD and YOUNG
# donors specifically within cluster 7.

# Donors:YOUNG: S1, S2; OLD: S3, S4, S5

# Biological replicate = individual donor and not individual cell.

# Three statistical methods are used:
# 1. edgeR (quasi-likelihood)
# 2. limma-voom
# 3. DESeq2

# Interpretation:
# Positive logFC = higher expression in OLD donors.
# Negative logFC = lower expression in OLD donors.

# 1. Load required packages
library(Seurat)   
library(edgeR)    
library(limma)    
library(DESeq2)  
library(dplyr)    
library(tibble) 

# 2. Define the pseudobulk differential expression function

# This function performs the complete pseudobulk DE analysis on a given group of cells of cluster 7

# min_cells = 30 means that a donor must contribute at least 30 cells to be included in the analysis.

# This prevents donors with very few cells from contributing unreliable pseudobulk expression profiles.

run_pb <- function(obj, min_cells = 30) {
  
  # Count how many cells each donor contributes.
  n <- table(obj$subj)
  
  # Retain only donors with at least 30 cells.
  use <- names(n)[n >= min_cells]
  
  # Remove cells belonging to donors below the minimum cell threshold.
  # This ensures that each pseudobulk sample is supported by enough cells.
  obj <- subset(obj, cells = colnames(obj)[obj$subj %in% use])
  
  
  # 2.1 Aggregate raw counts per donor
  
  # Sum raw RNA counts across all cells belonging to the same donor.
  # This produces one pseudobulk expression profile per donor.
  
  # Using raw counts because edgeR and DESeq2 require count data, rather than normalised or scaled expression values.
  pb <- round(as.matrix(
    AggregateExpression(obj, group.by = "subj", assays = "RNA")$RNA
  ))
  
  
  # 2.2 Assign donor age groups
  
  # Classify S1 and S2 as YOUNG and S3, S4 and S5 as OLD.
  
  # YOUNG is specified as the reference group.
  # Therefore, positive logFC values indicate higher expression in OLD.
  age <- factor(
    ifelse(colnames(pb) %in% c("S1", "S2"), "YOUNG", "OLD"),
    levels = c("YOUNG", "OLD")
  )
  
  
  # 2.3 Filter lowly expressed genes
  
  # Remove genes with insufficient expression to be reliably tested.
  
  # filterByExpr uses expression levels and library sizes to determine which genes have sufficient counts for differential expression.
  
  # The same filtered gene set is used by all three methods to make their results directly comparable.
  pb <- pb[filterByExpr(DGEList(pb, group = age), group = age), ]
  
  
  # 2.4 Define the statistical design
  
  # Specify the comparison between OLD and YOUNG donors.
  
  # The coefficient ageOLD represents OLD minus YOUNG.
  # Therefore:
  # Positive logFC = higher in OLD.
  # Negative logFC = higher in YOUNG.
  design <- model.matrix(~ age)
  
  
  # 3. Differential expression using edgeR 
  
  # Convert the pseudobulk count matrix into an edgeR DGEList object.
  y <- DGEList(pb, group = age)
  
  # Apply TMM normalisation to account for differences in library sizes and RNA composition between donors.
  y <- calcNormFactors(y)
  
  # Estimate biological variability (dispersion) between donors.
  y <- estimateDisp(y, design)
  
  # Fit the quasi-likelihood model and test for differences between OLD and YOUNG donors.
  
  # The quasi-likelihood framework provides robust statistical inference for differential expression.
  r_e <- topTags(
    glmQLFTest(glmQLFit(y, design), coef = "ageOLD"),
    n = Inf,
    sort.by = "none"
  )$table %>%
    rownames_to_column("gene")
  
  
  # 4. Differential expression using limma-voom 
  
  # Transform counts into log2 counts per million (log-CPM).
  # Voom also estimates precision weights to account for the mean-variance relationship in RNA-seq data.
  v <- voom(y, design)
  
  # Fit a linear model and apply empirical Bayes moderation to improve variance estimation across genes.
  
  # This provides an independent assessment of age-related differential expression.
  r_v <- topTable(
    eBayes(lmFit(v, design)),
    coef = "ageOLD",
    number = Inf,
    sort.by = "none"
  ) %>%
    rownames_to_column("gene")
  
  
  # 5. Differential expression using DESeq2 
  
  # Create a DESeq2 dataset using the same filtered raw count matrix.
  
  # Each column represents one donor and the age variable identifies the corresponding experimental group.
  dds <- DESeqDataSetFromMatrix(
    pb,
    data.frame(age = age, row.names = colnames(pb)),
    ~ age
  )
  
  # Run the DESeq2 pipeline:
  # - Estimate size factors for normalisation.
  # - Estimate gene-wise dispersions.
  # - Fit negative binomial models.
  # - Perform Wald tests for differential expression.
  dds <- DESeq(dds)
  
  # Extract results for OLD versus YOUNG.
  r_d <- as.data.frame(
    results(dds, contrast = c("age", "OLD", "YOUNG"))
  ) %>%
    rownames_to_column("gene")
  
  
  # 6. Combine results from all three methods
  
  # Merge edgeR, limma-voom and DESeq2 results into one table.
  
  # Keeping logFC, nominal p-values and adjusted p-values (FDR) allows us to compare the direction and statistical significance of each gene across the three methods.
  out <- r_e %>%
    select(
      gene,
      logFC_edgeR = logFC,
      p_edgeR = PValue,
      fdr_edgeR = FDR
    ) %>%
    left_join(
      r_v %>%
        select(
          gene,
          logFC_voom = logFC,
          p_voom = P.Value,
          fdr_voom = adj.P.Val
        ),
      by = "gene"
    ) %>%
    left_join(
      r_d %>%
        select(
          gene,
          logFC_deseq = log2FoldChange,
          p_deseq = pvalue,
          fdr_deseq = padj
        ),
      by = "gene"
    )
  
  
  # 7. Check expression consistency across individual donors
  
  # Calculate TMM-normalised log2 counts per million for every donor.
  # This allows us to examine the expression of each gene in individual donors rather than relying exclusively on group-level statistics.
  lcpm <- cpm(y, log = TRUE, prior.count = 1)
  
  # Retain expression values for the genes tested in all three methods.
  l <- lcpm[out$gene, , drop = FALSE]
  
  # Identify the available young and old donors.
  yg <- intersect(c("S1", "S2"), use)
  og <- intersect(c("S3", "S4", "S5"), use)
  
  # Check whether every OLD donor has higher expression than every YOUNG donor for each gene.
  
  # This is a stringent consistency criterion across donors.
  up_ord <- apply(
    l, 1,
    function(x) min(x[og]) > max(x[yg])
  )
  
  # Check whether every YOUNG donor has higher expression than every OLD donor for each gene.
  down_ord <- apply(
    l, 1,
    function(x) max(x[og]) < min(x[yg])
  )
  
  
  # 8. Define consensus differentially expressed genes
  
  # Identify genes with nominal p < 0.05 in all three methods.
  
  # NA values can occur when DESeq2 cannot calculate a p-value for a particular gene.
  p3 <- with(
    out,
    p_edgeR < 0.05 &
      p_voom < 0.05 &
      p_deseq < 0.05
  )
  
  # Define consensus genes UPREGULATED in OLD donors.
  
  # A gene must satisfy all four conditions:
  # 1. Positive logFC in edgeR.
  # 2. Positive logFC in limma-voom.
  # 3. Positive logFC in DESeq2.
  # 4. Nominal p < 0.05 in all three methods.
  # 5. Every OLD donor has higher expression than every YOUNG donor.
  out$cons_up <-
    with(out,
         logFC_edgeR > 0 &
           logFC_voom > 0 &
           logFC_deseq > 0) &
    p3 & up_ord
  
  # Define consensus genes DOWNREGULATED in OLD donors.
  
  # The same criteria are applied in the opposite direction:
  # all three methods must show negative logFC and every YOUNG
  # donor must have higher expression than every OLD donor.
  out$cons_down <-
    with(out,
         logFC_edgeR < 0 &
           logFC_voom < 0 &
           logFC_deseq < 0) &
    p3 & down_ord
  
  
  # Return the complete results, donor expression matrix,
  # pseudobulk counts and donors included in the analysis.
  
  # These outputs allows to examine DE results and individual
  # donor expression profiles separately.
  list(
    res = out,
    lcpm = lcpm,
    pb = pb,
    donors = use
  )
}


# 9. Run pseudobulk differential expression on cluster 7 

# Run the function on the stem fibroblast population (cluster 7).

# This restricts the analysis to the cells already identified
# and stored in the object called 'stem'.
st <- run_pb(stem)


# 10. Check the donors and pseudobulk count data 

# Identify which donors were retained after applying the minimum cell threshold.
# Expected: S1, S2, S3, S4 and S5.
st$donors

# Calculate the total number of aggregated RNA counts per donor.
# This helps assess differences in sequencing depth between samples.
colSums(st$pb)

# Count the number of genes retained after filtering and tested
# by the three differential expression methods.
nrow(st$res)                                    


# 11. Summarise FDR-significant genes 

# Count the number of genes passing FDR < 0.05 and FDR < 0.10
# separately for edgeR, limma-voom and DESeq2.

# FDR corrects for multiple hypothesis testing.
# This provides a more stringent assessment of statistical significance
# than nominal p-values alone.
sapply(
  c(edgeR = "fdr_edgeR", voom = "fdr_voom", DESeq2 = "fdr_deseq"),
  function(col) c(
    fdr_below_0.05 = sum(st$res[[col]] < 0.05, na.rm = TRUE),
    fdr_below_0.10 = sum(st$res[[col]] < 0.10, na.rm = TRUE)
  )
)                                              


# 12. Count consensus upregulated and downregulated genes 

# Count genes satisfying the strict consensus criteria defined above.
#
# These genes must show:
# - The same direction of change in all three methods.
# - Nominal p < 0.05 in all three methods.
# - Consistent expression ordering across individual donors.
c(
  consensus_up = sum(st$res$cons_up, na.rm = TRUE),
  consensus_down = sum(st$res$cons_down, na.rm = TRUE)
)                                                 


# 13. Examine the top consensus genes

# Select the main columns for reporting:
# gene name, edgeR logFC, nominal p-value and FDR.
cols <- c("gene", "logFC_edgeR", "p_edgeR", "fdr_edgeR")

# Display the 15 strongest consensus genes with higher expression
# in OLD donors, ordered by edgeR nominal p-value.
print(
  head(
    st$res[which(st$res$cons_up), cols][
      order(st$res$p_edgeR[which(st$res$cons_up)]),
    ],
    15
  )
)                                                

# Display the 15 strongest consensus genes with lower expression
# in OLD donors (higher expression in YOUNG donors).
print(
  head(
    st$res[which(st$res$cons_down), cols][
      order(st$res$p_edgeR[which(st$res$cons_down)]),
    ],
    15
  )
)                                              


# 14. Examine important identity markers

# Define a set of genes associated with basal/stem-like epithelial identity
# and fibroblast identity.

# These markers are examined to check whether the cluster's expression
# profile is consistent with the expected cell identity.
mk <- intersect(
  c(
    "KRT5", "KRT14", "TP63", "ITGA6", "ITGB1",
    "KRT1", "KRT10", "SBSN", "KRTDAP",
    "DCN", "COL1A1"
  ),
  st$res$gene
)

# Display differential expression results for the identity markers.
# This shows their direction of change and statistical significance.
print(st$res[st$res$gene %in% mk, cols])          


# 15. Examine identity marker expression in individual donors

# Display TMM-normalised log2 CPM values for the selected markers
# across all included donors.

# This helps determine whether marker expression is consistent
# across individual donors or driven by particular samples.

# It also provides context for interpreting the differential
# expression results.
round(st$lcpm[mk, ], 2)                         


# 16. Save the differential expression results

# Save the complete differential expression results, including:
# - logFC values from all three methods.
# - Nominal p-values and FDR values.
# - Consensus upregulation and downregulation classifications.

# This CSV can be used for downstream analysis, visualisation
# and biological interpretation.
write.csv(
  st$res,
  "pseudobulk_stem_cluster7.csv",
  row.names = FALSE
)

# Upload the saved CSV to the Galaxy workspace for future access.
gx_put("pseudobulk_stem_cluster7.csv")
