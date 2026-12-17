# Skin ageing: do fibroblast gene-set scores differ between young and old men?

## Goal
- To investigate if dermal fibroblast gene-set scores differ between young and old men.
- Since this is a 5-donor pilot, only the possible hypotheses are to be suggested.

## Data
- Solé-Boldo et al. 2020 (Commun Biol), GEO GSE130973, sun-protected skin, 10x v2.
- 5 male donors: 2 young (25, 27 y) and 3 old (53, 69, 70 y).
- 16,062 cells in the GEO matrix; 15,457 in the authors' object.
- Excluded S2 cells with <200 genes (i.e, 264 cells). Fibroblasts: S1 903, S2 889, S3 1,185, S4 591, S5 2,380.

## Methods
- **Donor labels:** barcode suffix -1…-5 = S1…S5; the authors' metadata confirmed S1–S2 as young and S3–S5 as old.
- **Authors' file:** gzip-compressed twice; The outer layer was removed with `gunzip`.
- **QC:** per donor; The authors had removed cells with >7,500 genes or >5% mitochondrial reads (paper Methods); In this workflow, ≥200 genes per cell were kept.
- **Tutorial steps:** LogNormalize → 2,000 variable genes → scale (variable genes only) → PCA → neighbours → Louvain (res 0.5) → UMAP, 20 PCs.
- **No integration:** age and donor are perfectly confounded, so integrating could remove real age signal.
- **Fibroblasts:** authors' integrated clusters 1, 2, 3, 9; They were checked against the paper (same clusters, 5,948 cells, 1,792 young + 4,156 old).
- **Subtype names:** from the paper's markers, the top-10 markers contained 4 of its 5 for each subtype.
  - 1 = secretory-reticular
  - 2 = pro-inflammatory
  - 3 = secretory-papillary
  - 9 = mesenchymal
- **Fibroblast re-run:** variable genes, PCA, clustering and UMAP on fibroblasts only, 15 PCs (chosen from the elbow plot; this does not affect the scores).
- **Gene sets, fixed before scoring:** Hallmark inflammatory response, TNF-α/NF-κB, p53, mTORC1; SenMayo; Reactome ECM organisation.
- **Coverage:** 91–98% of each set found in this data.
- **Scoring:** `AddModuleScore`, relative to expression-matched control genes.
- **Statistics:** one mean per donor. No p-values: with 2 vs 3 donors the smallest possible two-sided exact p is 0.2.
- **Checks:** depth adjustment, leave-one-donor-out, within-subtype comparison.

## Results
- **Donor-specific clusters:** 9 of 13 fibroblast clusters have >90% of cells from one donor or from the two young donors together.
- **UMAP (visual reading):** S3 forms its own island; young S1 and S2 overlap.
- **Depth:** median genes per cell S1 1,279, S2 1,231, S3 1,515, S4 1,072, S5 766 (not ordered by age).
- **Subtype 9 share of fibroblasts:** 19–20% in young donors, 3–8% in old donors.

| Gene set | Young | Old | Old − young | Depth-adjusted | Leave-one-out | Within subtypes |
|---|---|---|---|---|---|---|
| TNF-α/NF-κB | 0.251 | 0.292 | +0.041 (separated) | + | + in 5/5 (min +0.027) | + in 4/4 (sep. in 2) |
| Inflammatory response | 0.031 | 0.050 | +0.019 (separated) | + | + in 5/5 (min +0.006, without S2) | + in 4/4 (sep. in 2) |
| p53 | 0.121 | 0.137 | +0.016 | + | + in 5/5 (+0.001 without S3) | + in 4/4 (sep. in 1) |
| SenMayo | 0.135 | 0.149 | +0.014 | + | − without S2 | small, none separated |
| mTORC1 | 0.075 | 0.081 | +0.006 | + | mixed signs | ≤ +0.009, none separated |
| ECM organisation | 0.175 | 0.155 | −0.020 | − | − in 4/5 (+0.001 without S1) | − in 4/4 (sep. in 1) |

- **Positive control:** the pro-inflammatory subtype (2) has the highest inflammatory score in all 5 donors.

## Interpretation
- TNF-α/NF-κB and inflammatory-response scores are higher in old donors, in the same direction in every check.
- It is not just a subtype-mix effect: the direction holds in all four subtypes, and subtypes 1 and 9 (lowest scores) have a similar combined share in both groups.
- The gaps are small: the lowest old donor (S4) is only 0.003–0.004 above the highest young donor (S1).
- Young group is carried by S2: it has the lowest depth-adjusted score in 4 of 6 sets.
- Two of six sets separate completely; It is expected that about 1.2 of 6 by chance (20% each), and the two sets may share genes (overlap not counted yet).
- The paper also reports upregulated immune-response genes in aged fibroblasts; this is the same dataset, so it is not replication.
- ECM organisation is lower in old, mainly in subtype 1; this is only partly in line with the paper's reduced collagen expression in aged secretory clusters (subtype 3 shows no change).
- p53 is weak and S3-dependent; SenMayo and mTORC1 show no consistent pattern.

## Conclusion
- In this pilot, old fibroblasts scored higher for TNF-α/NF-κB signalling and inflammatory response, consistently across the checks.
- Effect sizes are close to donor-to-donor variation and age cannot be separated from donor identity, so this was treated as a hypothesis for a larger cohort, not evidence of ageing.
- No consistent evidence were found for a senescence-signature, p53 or mTORC1 difference. Note that this does not show they are absent.
- Scores reflect relative RNA expression, not pathway activity, senescence or biological age.

## Limitations
- 5 men only; age is tied to donor identity.
- Smallest possible two-sided exact p is 0.2.
- Donors differ in depth and strongly in cluster structure.
- The authors' QC removed more young cells (S1 346, S2 159, versus 100 across the old donors).
- Subtype 9 has only two old donors with ≥30 cells.
- The "old" group spans 53–70 y. Individual ages were not checked.

## To do
- [ ] Composition-standardised donor scores
- [ ] Count gene overlap between the inflammatory and TNF sets
- [ ] Map S3–S5 to 53/69/70 y (paper Supplementary Table 1)
- [ ] Replicate in an independent cohort with more donors

## Files
- `Sole-Boldo_2020.R`: full script
- `donor_scores.csv`, `group_differences.csv`, `subtype_scores.csv`: results

## References
- Tutorial: https://satijalab.org/seurat/articles/pbmc3k_tutorial
- Paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC7181753