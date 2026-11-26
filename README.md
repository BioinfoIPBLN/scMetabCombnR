# scMetabCombnR

Pathway activity in single-cell RNA-seq, combining two published approaches in
one R package:

- the **pathway activity per cell type** of Xiao, Dai & Locasale (2019), with
  its normalisation on low-dropout reference genes and its label-permutation
  test;
- the **per-cell gene-set scores** of scMetabolism (Wu et al. 2022): VISION,
  AUCell, ssGSEA and GSVA.

Both run on any GMT file, so the analysis is not limited to metabolism. On top
of them the package gives:

- a comparison of two conditions with **samples as the unit**
  (`condition_contrast()`);
- effect sizes between cell types and whether they repeat in every sample
  (`cell_type_effects()`);
- a check of whether scores follow the number of detected genes
  (`score_diagnostics()`);
- the scoring methods side by side (`combine_methods()`).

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
| openxlsx | the `.xlsx` copies of the tables |
| pwalign or Biostrings | `semantic_analyses(name_similarity = TRUE)` |
| iheatmapr | the interactive heat map of `pathway_activity()` |
| Seurat, sctransform, glmGamPoi, future | `sc.normalize(method = "sctransform")` |
| rsvd | `imputation = TRUE` |

Human gene symbols are expected.

## Workflow

The input is a Seurat object whose identities (`Idents()`) are the cell types.
If the data come from several samples, keep the sample of each cell in the
metadata: the sample is the unit for any comparison between conditions.

```r
library(scMetabCombnR)
library(Seurat)

seu <- readRDS("seurat_object.rds")
```

### 1. Score the gene sets

```r
set.seed(1)
seu <- sc.compute.activity.score(seu, method = "AUCell",
                                 metabolism.type = "KEGG",
                                 ncores = 8, num.permut = 1000,
                                 out.filepath = "scores",
                                 out.filename = "kegg")
```

`method` is one or several of `"VISION"`, `"AUCell"`, `"ssGSEA"` and `"gsva"`;
`"combined"` stands for VISION and AUCell. `metabolism.type` is `"KEGG"`,
`"REACTOME"` or the path to a `.gmt` file. Gene sets with fewer than 10 or
more than 500 genes detected in the data are not scored (`min.genes`,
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
part of the score comes from genes ranked at random.

### 3. Compare conditions, with samples as the unit

```r
contrast <- condition_contrast(seu, condition = "phase", sample = "sample")
head(contrast[order(contrast$p_value), ])
```

For every cell type the scores are averaged per sample and the sample means
are compared between the two conditions with limma. This is the test to
report for a comparison between conditions. For a paired design give the
donor as `block`.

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
seu <- sc.compute.activity.score(seu, method = c("AUCell", "ssGSEA"),
                                 metabolism.type = "KEGG", ncores = 8)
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

set.seed(1)
activity <- pathway_activity(norm, gmtFile = "KEGG",
                             label_cells = as.character(Idents(seu)),
                             sample = seu$sample,
                             num_perm = 5000, cores = 8,
                             outDir = "pathway_activity", out.filename = "kegg")
```

`sc.normalize()` takes the genes detected in at least 75% of the cells of
every cell type as reference and computes scran size factors on them, within
cell types. `pathway_activity()` returns the activity, p-value, adjusted
p-value and z-score of every gene set in every cell type, the genes that
entered each gene set and, with `sample`, in how many samples the activity is
on the same side of 1. With `outDir` it also writes the tables and plots.

## How to read the p-values

- **Cells as the unit.** The p-values of `sc.compute.activity.score()` and
  `pathway_activity()` come from shuffling the cell-type labels of single
  cells. Cells of one sample are not independent, so these p-values describe
  the data set at hand. With tens of thousands of cells most gene sets get a
  small p-value; use the effect size and the consistency over samples to
  judge a difference between cell types.
- **Samples as the unit.** `condition_contrast()` is the test for a
  comparison between conditions. With three samples per condition it detects
  only large and consistent differences.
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

| `metabolism.type` | Gene sets | Source |
| --- | --- | --- |
| `"KEGG"` | 85 metabolic pathways | KEGG, as distributed with the Xiao et al. pipeline and scMetabolism |
| `"REACTOME"` | 82 metabolic pathways | Reactome, as distributed with scMetabolism |
| path to a `.gmt` file | any | for example the MSigDB collections |

MSigDB files are not bundled. Download them from
<https://www.gsea-msigdb.org/gsea/msigdb> and pass the path.

The Reactome gene sets are public domain (CC0). The KEGG gene sets are
copyright of Kanehisa Laboratories: academic use is free, any other use needs
a licence from KEGG. See `inst/extdata/README.md`.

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

Please cite the papers of the methods you use: VISION (DeTomaso et al. 2019),
AUCell (Aibar et al. 2017), GSVA and ssGSEA (Hänzelmann et al. 2013; Barbie et
al. 2009), scran (Lun et al. 2016), limma (Ritchie et al. 2015).

## Licence

GPL-3.
