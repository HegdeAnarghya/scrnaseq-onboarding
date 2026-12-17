# Pseudobulk Differential Expression within individual fibroblast subtypes

# Objective:
# Identify age-associated gene expression changes within individual fibroblast subtypes, independently of differences in subtype composition.

# Biological replicates:
# Young donors: S1, S2
# Old donors:   S3, S4, S5

# Subtypes analysed:
# Subtypes 1, 2 and 3.

# Subtype 9 is excluded because donor S4 has only 29 cells in this subtype.

# Three DE methods:
# 1. edgeR (quasi-likelihood)
# 2. limma-voom
# 3. DESeq2

# Interpretation:
# Positive logFC = higher expression in old donors.
# Negative logFC = higher expression in young donors.

# Main question:
# Are the age-associated expression changes observed in whole fibroblasts also present within individual fibroblast subtypes?

# Load required R packages
library(edgeR)     
library(limma)     
library(DESeq2)    
library(dplyr)     
library(tibble)    

# 1. Define a function to perform pseudobulk DE within one fibroblast subtype

# This function performs the complete pseudobulk differential expression workflow for one selected fibroblast subtype.

# Input:
# obj = Seurat object containing cells from one fibroblast subtype.
# min_cells = minimum number of cells required per donor (default = 30).

# Output:
# A combined table containing DE results from edgeR, limma-voom and DESeq2, together with donor-level expression consistency information.

run_pb <- function(obj, min_cells = 30) {
  
  # 1.1. Identify donors with sufficient cells
  # Count the number of cells contributed by each donor.
  # This allows us to check whether each donor has enough cells to generate a reasonably representative pseudobulk profile.
  
  n <- table(obj$subj)
  
  # Retain only donors with at least the predefined minimum number of cells.
  # This avoids generating pseudobulk samples from very small cell populations.
  
  use <- names(n)[n >= min_cells]
  
  # 1.2. Remove donors with insufficient cell numbers
  # Subset the Seurat object to retain only cells belonging to eligible donors.
  # This ensures that all subsequent analyses use donors meeting the minimum cell-number requirement.
  
  obj <- subset(
    obj,
    cells = colnames(obj)[obj$subj %in% use]
  )
  
  # 1.3. Generate pseudobulk expression profiles
  
  # Aggregate (sum) raw RNA counts across all cells belonging to the same donor.
  
  # Because the input object contains only one fibroblast subtype, each resulting pseudobulk sample represents that subtype in one donor.
  
  # This is important because it allows us to compare age-associated expression changes within a subtype, rather than allowing differences
  # in the proportions of different subtypes to influence the comparison.
  
  pb <- round(
    as.matrix(
      AggregateExpression(
        obj,
        group.by = "subj",
        assays = "RNA"
      )$RNA
    )
  )
  
  
  # 1.4. Assign age groups to the pseudobulk samples
  
  # Assign each donor to its corresponding age group.
  # S1 and S2 = YOUNG.
  # S3, S4 and S5 = OLD.
  
  # YOUNG is the reference level, so positive logFC represents higher expression in OLD donors.
  
  age <- factor(
    ifelse(colnames(pb) %in% c("S1", "S2"), "YOUNG", "OLD"),
    levels = c("YOUNG", "OLD")
  )
  
  # 1.5. Filter lowly expressed genes
  
  # Apply edgeR's filterByExpr() to remove genes with insufficient expression.
  
  # Filtering reduces the number of genes tested and removes genes that provide insufficient information for reliable statistical testing.
  # The same filtered genes will subsequently be used by all three methods.
  
  pb <- pb[
    filterByExpr(DGEList(pb, group = age), group = age),
  ]
  
  # 1.6. Define the experimental design
  
  # Create the design matrix for the comparison between OLD and YOUNG donors.
  
  # The coefficient ageOLD represents OLD-YOUNG.
  # Positive values indicate higher expression in OLD donors.
  # Negative values indicate higher expression in YOUNG donors.
  
  design <- model.matrix(~ age)
  
  
  # 1.7. edgeR differential expression analysis
  
  # Create a DGEList containing the filtered pseudobulk counts.
  # A DGEList stores count data and information required for edgeR analysis.
  
  y <- DGEList(pb, group = age)
  
  # Apply TMM normalisation to account for differences in library sizes and RNA composition between donor samples.
  
  y <- calcNormFactors(y)
  
  # Estimate biological dispersion between donors.
  # Dispersion accounts for variability beyond technical counting noise.
  
  y <- estimateDisp(y, design)
  
  # Fit a quasi-likelihood negative binomial model.
  # This allows robust statistical testing of differential expression.
  
  # Test the ageOLD coefficient to identify genes that differ between old and young donors.
  
  # n = Inf returns all tested genes.
  # sort.by = "none" preserves the original gene order.
  # rownames_to_column() stores gene names in an explicit column.
  
  r_e <- topTags(
    glmQLFTest(
      glmQLFit(y, design),
      coef = "ageOLD"
    ),
    n = Inf,
    sort.by = "none"
  )$table %>%
    rownames_to_column("gene")
  
  
  # 1.8. limma-voom differential expression analysis
  
  # Transform the count data into log2 counts per million (log-CPM).
  # voom also estimates precision weights based on the mean-variance relationship.
  
  # These weights allow linear modelling of RNA-seq expression data.
  
  v <- voom(y, design)
  
  # Fit a linear model using the voom-transformed expression values.
  # Apply empirical Bayes moderation to improve variance estimation.
  
  # Test ageOLD to identify genes with higher or lower expression in old donors.
  # Return all tested genes and store gene names in a separate column.
  
  r_v <- topTable(
    eBayes(lmFit(v, design)),
    coef = "ageOLD",
    number = Inf,
    sort.by = "none"
  ) %>%
    rownames_to_column("gene")
  
  
  # 1.9. DESeq2 differential expression analysis
  
  # Create a DESeq2 dataset using the same filtered pseudobulk count matrix.
  # The age information is assigned to each donor.
  # The design specifies age as the variable being tested.
  
  dds <- DESeqDataSetFromMatrix(
    pb,
    data.frame(age = age, row.names = colnames(pb)),
    ~ age
  )
  
  # Run the DESeq2 pipeline:
  # - Estimate size factors for library normalisation.
  # - Estimate gene-wise dispersions.
  # - Fit negative binomial models.
  # - Perform Wald tests for differential expression.
  
  dds <- DESeq(dds)
  
  # Extract the comparison OLD versus YOUNG.
  # padj contains FDR-adjusted P-values.
  # Some values may be NA due to independent filtering or outlier handling.
  
  r_d <- as.data.frame(
    results(dds, contrast = c("age", "OLD", "YOUNG"))
  ) %>%
    rownames_to_column("gene")
  
  # 1.10. Combine results from all three methods
  
  # Merge the edgeR, limma-voom and DESeq2 results using gene names.
  # For each gene, retain:
  # - logFC: estimated magnitude and direction of expression change.
  # - p: nominal P-value.
  # - fdr: multiple-testing-adjusted P-value.
  
  # This allows us to compare the three methods and identify genes showing consistent age-associated expression changes.
  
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
  
  
  # 1.11. Calculate normalised expression for individual donors
  # Calculate TMM-normalised log2 counts per million.
  # These values allow us to compare gene expression between individual donors after accounting for differences in library size and RNA composition.
  
  l <- cpm(
    y,
    log = TRUE,
    prior.count = 1
  )[out$gene, , drop = FALSE]
  
  
  # 1.12. Define young and old donors included in this subtype
  
  # Identify which young and old donors passed the minimum cell-number filter.
  # This ensures that the donor-level comparisons use only eligible samples.
  
  yg <- intersect(c("S1", "S2"), use)
  og <- intersect(c("S3", "S4", "S5"), use)
  
  
  # 1.13. Check donor-level expression consistency
  # Identify genes for which EVERY old donor has higher expression than every young donor.
  
  # This is a stringent criterion that checks whether the expression difference is consistent across individual biological replicates.
  
  out$all_old_above_young <- apply(
    l,
    1,
    function(x) min(x[og]) > max(x[yg])
  )
  
  
  # Identify genes showing the opposite pattern:
  # Every young donor has higher expression than every old donor.
  
  out$all_young_above_old <- apply(
    l,
    1,
    function(x) max(x[og]) < min(x[yg])
  )
  
  
  # Return the combined differential expression table for this subtype.
  return(out)
}


# 2. Run the pseudobulk analysis separately within each fibroblast subtype

# Define the fibroblast subtypes to be analysed.
# Subtypes 1, 2 and 3 are included because all five donors have sufficient cell numbers for the planned analysis.

subs <- c("1", "2", "3")


# Run the run_pb() function separately for each subtype.

# First, subset the original fibroblast Seurat object to one subtype.
# Then, perform donor-level pseudobulk aggregation and DE analysis.

# This produces three independent subtype-specific result tables.

res_sub <- lapply(
  subs,
  function(s) run_pb(
    subset(fib, subset = authors_cluster == s)
  )
)


# Assign informative names to the three result tables.
# res_sub$sub1 = subtype 1 results.
# res_sub$sub2 = subtype 2 results.
# res_sub$sub3 = subtype 3 results.

names(res_sub) <- paste0("sub", subs)

# 3. Define consensus criteria for genes increased or decreased with age

# Define genes increased in OLD donors.

# A gene must satisfy all the following conditions:
# 1. Positive logFC in edgeR, limma-voom and DESeq2.
# 2. Nominal P-value < 0.05 in all three methods.
# 3. Every old donor must have higher expression than every young donor.

# This provides a stringent consensus definition.

is_up <- function(d) {
  with(
    d,
    logFC_edgeR > 0 &
      logFC_voom > 0 &
      logFC_deseq > 0 &
      p_edgeR < 0.05 &
      p_voom < 0.05 &
      p_deseq < 0.05 &
      all_old_above_young
  )
}


# Define genes decreased in OLD donors.

# A gene must satisfy the opposite conditions:
# 1. Negative logFC in all three methods.
# 2. Nominal P-value < 0.05 in all three methods.
# 3. Every young donor must have higher expression than every old donor.

is_down <- function(d) {
  with(
    d,
    logFC_edgeR < 0 &
      logFC_voom < 0 &
      logFC_deseq < 0 &
      p_edgeR < 0.05 &
      p_voom < 0.05 &
      p_deseq < 0.05 &
      all_young_above_old
  )
}


# 4. Summarise differential expression results for each subtype

# Calculate the following statistics separately for subtypes 1, 2 and 3:

# genes_tested:
# Total number of genes tested after expression filtering.

# fdr05_edgeR:
# Number of genes with edgeR FDR < 0.05.

# fdr05_voom:
# Number of genes with limma-voom FDR < 0.05.

# fdr05_deseq:
# Number of genes with DESeq2 FDR < 0.05.

# consensus_up:
# Number of genes consistently increased in OLD donors.

# consensus_down:
# Number of genes consistently decreased in OLD donors.

# This allows us to compare the extent of age-associated expression changes across the three fibroblast subtypes.

t(
  sapply(
    res_sub,
    function(d) c(
      genes_tested = nrow(d),
      fdr05_edgeR = sum(d$fdr_edgeR < 0.05),
      fdr05_voom = sum(d$fdr_voom < 0.05),
      fdr05_deseq = sum(d$fdr_deseq < 0.05, na.rm = TRUE),
      consensus_up = sum(is_up(d), na.rm = TRUE),
      consensus_down = sum(is_down(d), na.rm = TRUE)
    )
  )
) 

# 5. Examine fibroblast subtype composition across donors

# Calculate the proportion of each fibroblast subtype within each donor.

# table() counts the number of cells belonging to each donor-subtype combination.
# prop.table(..., 1) converts these counts into proportions within each donor.

# This allows us to investigate whether the relative abundance of fibroblast subtypes differs between young and old donors.

round(
  prop.table(
    table(fib$subj, fib$authors_cluster),
    1
  ),
  2
)  


# 6. Extract the top consensus genes for each subtype

# Loop through the three subtype-specific result tables.
# For each subtype, display the top 10 genes increased and decreased in OLD donors.

for (nm in names(res_sub)) {
  
  # Retrieve the differential expression results for the current subtype.
  d <- res_sub[[nm]]
  
  # 6.1. Genes with higher expression in OLD donors
  
  # Print a heading identifying the subtype and direction of expression change.
  cat("\n==", nm, "higher in OLD ==\n")
  
  # Select genes satisfying the predefined consensus criteria for increased expression in OLD donors.
  
  # Retain gene name, edgeR logFC and edgeR nominal P-value.
  # Order genes by increasing P-value and display the top 10.
  
  print(
    head(
      d[
        which(is_up(d)),
        c("gene", "logFC_edgeR", "p_edgeR")
      ][
        order(d$p_edgeR[which(is_up(d))]),
      ],
      10
    )
  )
  
  
  # 6.2. Genes with lower expression in OLD donors
  
  # Print a heading identifying the subtype and direction of expression change.
  cat("\n==", nm, "lower in OLD ==\n")
  
  # Select genes satisfying the predefined consensus criteria for decreased expression in OLD donors.
  
  # Retain gene name, edgeR logFC and edgeR nominal P-value.
  # Order genes by increasing P-value and display the top 10.
  
  print(
    head(
      d[
        which(is_down(d)),
        c("gene", "logFC_edgeR", "p_edgeR")
      ][
        order(d$p_edgeR[which(is_down(d))]),
      ],
      10
    )
  )
}


# 7. Compare whole-fibroblast and subtype-specific expression changes

# Objective:
# Investigate whether genes identified in the whole fibroblast analysis also show age-associated expression changes within individual subtypes.
#
# This helps distinguish:
# - Within subtype expression changes.
# - Potential changes associated with fibroblast subtype composition.

# Using the whole-fibroblast differential expression results stored in `comb`.


# 7.1. Load whole-fibroblast results if they are not already available

# Check whether the combined whole-fibroblast results table exists in memory.
# If not, retrieve the previously saved CSV file from Galaxy storage.

if (!exists("comb")) {
  comb <- read.csv(gx_get(31))
}


# 7.2. Select whole-fibroblast consensus genes

# Retain genes that satisfied the original whole-fibroblast consensus criteria.

# These genes must have:
# - The same direction of change across all three DE methods.
# - Nominal P-values below 0.05 in all three methods.
# - Consistent expression ordering across individual donors.

# Store their whole-fibroblast edgeR logFC as the reference for comparison with the subtype-specific logFC values.

whole <- comb %>%
  filter(
    (up_all_methods & p_all_below_0.05 & all_old_above_young) |
      (down_all_methods & p_all_below_0.05 & all_young_above_old)
  ) %>%
  select(
    gene,
    logFC_whole = logFC_edgeR
  )

# 7.3. Add subtype-specific expression results to the comparison table

# Start with the whole-fibroblast consensus genes.
# The aim is to examine how these genes behave within subtypes 1, 2 and 3.

cmp <- whole

# Loop through the subtype-specific result tables.
for (nm in names(res_sub)) {
  
  # Extract the gene name, edgeR logFC and edgeR nominal P-value
  # from the current subtype.
  d <- res_sub[[nm]] %>%
    select(
      gene,
      lf = logFC_edgeR,
      p = p_edgeR
    )
  
  # Rename the columns to identify the corresponding subtype.
  # For example:
  # logFC_sub1 and p_sub1.
  # logFC_sub2 and p_sub2.
  # logFC_sub3 and p_sub3.
  
  names(d)[2:3] <- paste0(
    c("logFC_", "p_"),
    nm
  )
  
  # Merge the current subtype results with the whole-fibroblast table.
  # left_join() retains all whole-fibroblast consensus genes, including genes that were not tested in a particular subtype.
  
  cmp <- left_join(cmp, d, by = "gene")
}


# 7.4. Create matrices containing subtype-specific logFC and P-values

# Extract the logFC values for subtypes 1, 2 and 3.
# Each row represents a gene and each column represents a subtype.

lf <- as.matrix(
  cmp[, paste0("logFC_", names(res_sub))]
)

# Extract the corresponding nominal P-values.
# These will be used to evaluate the statistical evidence for expression changes within individual subtypes.

pp <- as.matrix(
  cmp[, paste0("p_", names(res_sub))]
)


# 7.5. Count how many subtypes were successfully tested for each gene

# Count the number of subtypes in which each gene has a non-missing logFC.

# A gene tested in all three subtypes has n_tested = 3.
# Genes missing from one or more subtypes cannot be fully evaluated across all three subtypes.

cmp$n_tested <- rowSums(
  !is.na(lf)
)


# 7.6. Count how many subtypes agree with the whole-fibroblast direction

# Compare the sign of each subtype-specific logFC with the whole-fibroblast logFC.
# sign() identifies whether the expression change is positive or negative.

# For example:
# If a gene has positive logFC in the whole-fibroblast analysis and positive logFC in all three subtypes, n_same_dir = 3.

# This identifies genes showing consistent directions of expression change between whole fibroblasts and individual subtypes.

cmp$n_same_dir <- rowSums(
  sign(lf) == sign(cmp$logFC_whole),
  na.rm = TRUE
)


# 7.7. Count subtypes showing the same direction with nominal P < 0.05

# Count the number of subtypes in which:
# 1. The logFC direction agrees with the whole-fibroblast result.
# 2. The subtype-specific nominal P-value is below 0.05.

# This identifies the number of subtypes providing nominal statistical evidence for the same age-associated expression change.

cmp$n_p_below_05 <- rowSums(
  sign(lf) == sign(cmp$logFC_whole) & pp < 0.05,
  na.rm = TRUE
)

# 7.8. Classify genes according to their whole-fibroblast and subtype behaviour

# Assign each gene to one of four categories.

# 1. Not testable in all 3 subtypes:
#    The gene was not tested in at least one subtype.

# 2. Within-subtype change:
#    The gene has the same expression direction as the whole-fibroblast
#    analysis in all three subtypes, with nominal P < 0.05 in at least one.

# 3. Composition-like:
#    The gene shows the same direction as the whole-fibroblast result
#    in no more than one subtype.

# 4. Unclear:
#    The gene does not meet the criteria for the other categories.

# This classification is a directional comparison and does not constitute a formal statistical decomposition of compositional and transcriptional effects.

cmp$class <- case_when(
  
  # Genes that could not be evaluated in all three subtypes.
  cmp$n_tested < 3 ~ "not testable in all 3 subtypes",
  
  # Genes showing consistent direction across all three subtypes,
  # with nominal statistical evidence in at least one subtype.
  cmp$n_same_dir == 3 & cmp$n_p_below_05 >= 1 ~ "within-subtype change",
  
  # Genes showing the same direction in no more than one subtype.
  cmp$n_same_dir <= 1 ~ "composition-like",
  
  # All remaining genes are classified as unclear.
  TRUE ~ "unclear"
)


# 7.9. Summarise the classification results

# Count how many whole-fibroblast consensus genes belong to each category.

# This provides an overview of how many age-associated genes appear
# to retain their expression changes within individual fibroblast subtypes.

table(cmp$class)

# 8. Save subtype-specific and composition-versus-expression results

# Export the complete differential expression table for each subtype.

# Each file contains:
# - Gene names.
# - edgeR logFC, P-values and FDR.
# - limma-voom logFC, P-values and FDR.
# - DESeq2 logFC, P-values and FDR.
# - Donor-level expression consistency information.

for (nm in names(res_sub)) {
  
  write.csv(
    res_sub[[nm]],
    paste0("pseudobulk_", nm, ".csv"),
    row.names = FALSE
  )
}


# Export the comparison between whole-fibroblast and subtype-specific results.

# This file contains the whole-fibroblast logFC, subtype-specific logFC values,
# P-values, directionality comparisons and final gene classifications.

write.csv(
  cmp,
  "composition_vs_expression.csv",
  row.names = FALSE
)


# 9. Upload all output files to Galaxy storage

for (f in c(
  paste0("pseudobulk_", names(res_sub), ".csv"),
  "composition_vs_expression.csv"
)) {
  gx_put(f)
}

