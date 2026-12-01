# scMetabCombnR

Pathway activity in single-cell RNA-seq, combining two published approaches in
one R package:

- the **pathway activity per cell type** of Xiao, Dai & Locasale (2019), with
  its normalisation on low-dropout reference genes, its label-permutation
  test and its analysis of the heterogeneity within cell types;
- the **per-cell gene-set scores** of scMetabolism (Wu et al. 2022): VISION,
  AUCell, ssGSEA and GSVA, plus UCell.

Both run on any GMT file, so the analysis is not limited to metabolism. On top
of them the package gives:

- two comparisons of conditions with **samples as the unit**: on the mean
  score per sample (`condition_contrast()`) and on the summed counts per
  sample (`pseudobulk_contrast()`);
- effect sizes between cell types and whether they repeat in every sample
  (`cell_type_effects()`);
- a check of whether scores follow the number of detected genes
  (`score_diagnostics()`), and a comparison of conditions at an equal number
  of detected genes (`condition_contrast(adjust_detected = TRUE)`);
- imputation with ALRA or scImpute as a step of its own (`sc.impute()`);
- the scoring methods side by side (`combine_methods()`);
- metabolic gene sets of Reactome and Human-GEM, and the collections of
  MSigDB through msigdbr (`msigdb_gmt()`).

The vignette `vignette("interferon", package = "scMetabCombnR")` walks through
a public data set with a known answer.

This is a development version. Function names and outputs may still change.

## Installation

```r
install.packages(c("remotes", "BiocManager"))
remotes::install_github("BioinfoIPBLN/scMetabCombnR",
                        repos = BiocManager::repositories())
```

Some features need a package that is not installed by default; the function
says which one when it is missing:

| Package | Needed for |
| --- | --- |
| VISION (`remotes::install_github("YosefLab/VISION@v3.0.2")`) | `method = "VISION"` and `method = "combined"` |
| UCell | `method = "UCell"` |
| fgsea | `pathway_heterogeneity()` |
| msigdbr | `msigdb_gmt()` |
| SingleCellExperiment | a SingleCellExperiment as input |
| openxlsx | the `.xlsx` copies of the tables |
| pwalign or Biostrings | `semantic_analyses(name_similarity = TRUE)` |
| iheatmapr | the interactive heat map of `pathway_activity()` |
| Seurat, sctransform, glmGamPoi, future | `sc.normalize(method = "sctransform")` |
| rsvd | `imputation = TRUE` and `sc.impute(method = "ALRA")` |
| scImpute (`remotes::install_github("Vivianstats/scImpute")`) | `sc.impute(method = "scImpute")` |

Human gene symbols are expected.

## Workflow

The input is a Seurat object whose identities (`Idents()`) are the cell types,
or a SingleCellExperiment whose `colLabels()` are. The scores are stored in
the object that was given, and every function below works on both.
If the data come from several samples, keep the sample of each cell in the
metadata: the sample is the unit for any comparison between conditions.

The expression values have to be counts, or values on the linear scale such
as TPM for full-length data. The functions warn when the values look
log-transformed (no whole numbers and nothing of 20 or above); public
tables labelled as counts are sometimes normalised already.

```r
library(scMetabCombnR)
library(Seurat)

seu <- readRDS("seurat_object.rds")
```

### 1. Score the gene sets

```r
set.seed(1)
seu <- sc.compute.activity.score(seu, method = "AUCell",
                                 metabolism.type = "REACTOME_METABOLISM",
                                 ncores = 8, num.permut = 1000,
                                 out.filepath = "scores",
                                 out.filename = "reactome")
```

`method` is one or several of `"VISION"`, `"AUCell"`, `"UCell"`, `"ssGSEA"`
and `"gsva"`; `"combined"` stands for VISION and AUCell. `metabolism.type`
names the gene sets (see [Gene sets](#gene-sets)). Gene sets with fewer than
10 or more than 500 genes detected in the data are not scored (`min.genes`,
`max.genes`).

The scores of each method are stored in the object as an assay named
`METABOLISM_<method>`, and the tables per cell type in
`obj@misc$scMetabCombnR`:

```r
scores <- metabolism_scores(seu)     # gene sets x cells
tables <- metabolism_results(seu)    # gene sets x cell types
metabolism_gene_sets(seu)            # which gene sets were scored
```

| Table | Content |
| --- | --- |
| `score_collapsed_cell_type` | mean score in the cell type |
| `effect_size` | difference to the other cells, in pooled standard deviations |
| `zscore` | distance from the mean expected under shuffled labels |
| `pvals` | permutation p-value, two-sided, never zero |
| `padj` | adjusted over the gene sets within the cell type |

With `out.filepath` the tables are also written there (comma-separated):
`<out.filename>_<method>.txt` (scores per cell),
`<out.filename>_<method>_cell_types_collapsed.txt`,
`<out.filename>_pvals.txt` and
`<out.filename>_final_table_cell_types_pvals.txt` (all tables per cell type
together). With several methods the last two also carry the method:
`<out.filename>_<method>_pvals.txt` and
`<out.filename>_<method>_final_table_cell_types_pvals.txt`.

### 2. Check the scores

```r
diagnostic <- score_diagnostics(seu)
summary(diagnostic$cor_detected_within)
```

A score that correlates with the number of detected genes per cell measures
sequencing depth or RNA content. This is known for ssGSEA and GSVA scores of
single cells (Noureen et al. 2022). AUCell reports, when it runs, how many
cells have fewer detected genes than its window (`aucMaxRank`); in those cells
part of the score comes from genes ranked at random. `aucMaxRank = "auto"`
sets the window to the number of genes that 90% of the cells have detected,
if that is smaller than the default of AUCell.

### 3. Compare conditions, with samples as the unit

```r
contrast <- condition_contrast(seu, condition = "phase", sample = "sample")
head(contrast[order(contrast$p_value), ])
```

For every cell type the scores are averaged per sample and the sample means
are compared between the two conditions with limma. This is the test to
report for a comparison between conditions. For a paired design give the
donor as `block`.

```r
adjusted <- condition_contrast(seu, condition = "phase", sample = "sample",
                               adjust_detected = TRUE)
```

If the cells of one condition have more detected genes, their scores are
higher for most gene sets with the scorers that follow the number of
detected genes. `adjust_detected = TRUE` compares the conditions at an equal
number of detected genes: the slope of the score on that number is estimated
among the cells of the same sample, within the cell type, and the sample
means are moved to a common number before the test. When the condition
itself changes how many genes are detected, as in activated cells that hold
more RNA, the adjustment removes that part of the difference too, so give
both results.

```r
summed <- pseudobulk_contrast(seu, "REACTOME_METABOLISM", condition = "phase", sample = "sample")
```

`pseudobulk_contrast()` asks the same question without a score per cell: the
counts of each sample are summed within the cell type, and every gene set is
tested on the sums with the rotation test `fry()` of limma. It needs raw
counts.

### 4. Differences between cell types

```r
effects <- cell_type_effects(seu, sample = "sample")
top <- top_gene_sets(seu, n = 20)
DotPlot.metabolism(seu, pathway = top, phenotype = "cell_type", norm = "y")
BoxPlot.metabolism(seu, pathway = top[1:10], phenotype = "cell_type", ncol = 1)
```

`cell_type_effects()` gives the effect size of every gene set in every cell
type and the number of samples in which the difference has the same sign.
`top_gene_sets()` ranks by effect size: scores of different gene sets are not
on a common scale, so their size or sum does not say which gene sets matter.

### 5. Several scoring methods

```r
seu <- sc.compute.activity.score(seu, method = c("AUCell", "UCell"),
                                 metabolism.type = "REACTOME_METABOLISM", ncores = 8)
side_by_side <- combine_methods(seu)
```

One row per gene set and cell type with the values of every method, the
number of methods with an adjusted p-value below 0.05 and whether all methods
agree on the direction. Agreement between methods is a description, not a
test. `semantic_analyses()` does the same from the written tables and
clusters the gene sets by the genes they share.

### 6. Pathway activity of Xiao et al. (2019)

```r
norm <- sc.normalize(seu, method = "deconvolution", rate_minimal_detection = 0.75)
# droplet data with few reference genes: sc.normalize(seu, method = "library_size")
# full-length data as in the paper, imputed with scImpute before the normalisation:
# seu <- sc.impute(seu, method = "scImpute", type = "TPM", gene_length = gene_length)
# norm <- sc.normalize(seu, assay = "imputed")

set.seed(1)
activity <- pathway_activity(norm, gmtFile = "REACTOME_METABOLISM",
                             label_cells = as.character(Idents(seu)),
                             sample = seu$sample,
                             num_perm = 5000, cores = 8,
                             outDir = "pathway_activity", out.filename = "reactome")
```

`sc.normalize()` takes the genes detected in at least 75% of the cells of
every cell type as reference and computes scran size factors on them, within
cell types. Droplet data often have too few such genes; the function then
warns, and `method = "library_size"` divides by the total count of each cell
instead. `pathway_activity()` returns the activity, p-value, adjusted
p-value and z-score of every gene set in every cell type, the genes that
entered each gene set and, with `sample`, in how many samples the activity is
on the same side of 1. With `outDir` it also writes the tables and plots.

Xiao et al. imputed their TPM with scImpute before the normalisation.
`sc.impute()` does that step, or the ALRA imputation of scMetabolism, and
returns the object with the imputed matrix in an assay called `imputed`.
Imputation changes the results by itself and is off everywhere by default;
`?sc.impute` gives what was measured.

### 7. Heterogeneity within cell types

```r
set.seed(1)
heterogeneity <- pathway_heterogeneity(norm, gmtFile = "REACTOME_METABOLISM",
                                       label_cells = as.character(Idents(seu)),
                                       cores = 8)
head(heterogeneity$enrichment)
heterogeneity$plot
```

Within each cell type, a principal component analysis gives every gene a
score for how much it varies among the cells, and fgsea tests which gene sets
hold the genes with the highest scores (Xiao et al. 2019). The result says
that a gene set differs among the cells of a cell type, not why: sequencing
depth, cell cycle and mixed subpopulations all contribute. The result also
depends on the scale of the input, because the function takes `log2(x + 1)`:
ten times the same values gave another top gene set in most tumours of the
data of Xiao et al. Use TPM or counts scaled with `library_size`, and the
same scale for results that are to be compared.

## How to read the p-values

- **Cells as the unit.** The p-values of `sc.compute.activity.score()` and
  `pathway_activity()` come from shuffling the cell-type labels of single
  cells. Cells of one sample are not independent, so these p-values describe
  the data set at hand. With tens of thousands of cells most gene sets get a
  small p-value; use the effect size and the consistency over samples to
  judge a difference between cell types.
- **Samples as the unit.** `condition_contrast()` and `pseudobulk_contrast()`
  are the tests for a comparison between conditions. With three samples per
  condition they detect only large and consistent differences.
- **Two-sided.** The p-value of Xiao et al. (2019) is one-sided, on the side
  where the observed value falls. On data without any difference it is below
  0.05 in about 10% of the tests. The default here is two-sided;
  `alternative = "observed.direction"` gives the original.
- **Never zero.** A p-value from `m` shuffles is `(b + 1) / (m + 1)`
  (Phipson & Smyth 2010) and cannot be smaller than `2 / (m + 1)`. With
  thousands of gene sets, rank them by `zscore` or `effect_size`.
- **Each method on its own scores.** Until version 0.1.1 the p-values of
  `sc.compute.activity.score()` were computed from the expression matrix and
  were the same for every scoring method.

## Gene sets

`bundled_gene_sets()` lists the collections that come with the package:

| Keyword | Gene sets | Source | Licence |
| --- | --- | --- | --- |
| `"REACTOME"` | 82 metabolic pathways | Reactome, as distributed with scMetabolism | CC0 |
| `"REACTOME_METABOLISM"` | 325 pathways | every human pathway below "Metabolism" in Reactome release 98 | CC0 |
| `"HUMAN_GEM"` | 138 subsystems | Human-GEM 2.1.1, each subsystem with the genes of its reactions | CC BY 4.0 |

Wherever gene sets are asked for (`metabolism.type`, `gmtFile`), a keyword,
the path to a `.gmt` file or a named list of gene symbols can be given:

```r
reactome_all <- msigdb_gmt("C2", "CP:REACTOME")     # needs msigdbr
canonical <- msigdb_gmt("C2", "CP")                 # all canonical pathways
mine <- list(MY_SET = c("HK2", "PFKP", "PKM", "LDHA", "ENO1", "GAPDH", "PGK1", "TPI1", "ALDOA", "GPI"))
seu <- sc.compute.activity.score(seu, metabolism.type = mine)
```

The gene sets of MSigDB have their own licence terms and are not part of the
package. The KEGG gene sets of scMetabolism were part of it up to version
0.2.1 and were removed, because KEGG does not allow its data to be
redistributed; `msigdb_gmt("C2", "CP:KEGG_LEGACY")` gives the KEGG gene sets
of MSigDB. See `inst/extdata/README.md`.

## Resources

The expression matrix stays sparse. The permutation test of
`pathway_activity()` computes the mean expression of every gene per cell type
once per permutation and derives all gene sets from it, so its cost does not
grow with the number of gene sets. AUCell ranks and scores the cells in blocks
of 2,000 on the requested cores; each worker holds one dense block (about
0.6 GB for 38,000 genes). ssGSEA and GSVA convert the whole matrix to a dense
one inside GSVA, which for 50,000 cells and 38,000 genes is about 15 GB.

Scoring and permutations run in parallel with forked processes (`ncores`,
`ncores.permut`), so more than one core needs Linux or macOS.

## Credits

The package builds on code from:

- Xiao Z, Dai Z, Locasale JW. Metabolic landscape of the tumor
  microenvironment at single cell resolution. *Nat Commun* 2019;10:3763.
  [LocasaleLab/Single-Cell-Metabolic-Landscape](https://github.com/LocasaleLab/Single-Cell-Metabolic-Landscape)
  (MIT).
- Wu Y, Yang S, Ma J, et al. Spatiotemporal immune landscape of colorectal
  cancer liver metastasis at single-cell level. *Cancer Discov*
  2022;12:134-153. [wu-yc/scMetabolism](https://github.com/wu-yc/scMetabolism).
- Linderman GC, Zhao J, Kluger Y. ALRA.
  [KlugerLab/ALRA](https://github.com/KlugerLab/ALRA) (MIT).
- `estimateSizeFactorsForMatrix()` from DESeq2 and `gmtPathways()` from fgsea.

`citation("scMetabCombnR")` gives the reference of the package and of the
two papers above. Please also cite the papers of the methods you use: VISION
(DeTomaso et al. 2019), AUCell (Aibar et al. 2017), UCell (Andreatta &
Carmona 2021), GSVA and ssGSEA (Hänzelmann et al. 2013; Barbie et al. 2009),
scran (Lun et al. 2016), limma (Ritchie et al. 2015), fgsea (Korotkevich et
al. 2021), ALRA (Linderman et al. 2022), scImpute (Li & Li 2018); and the
sources of the gene sets: Reactome (Milacic et al. 2024), Human-GEM
(Robinson et al. 2020), MSigDB (Liberzon et al. 2011).

## Licence

GPL-3.
