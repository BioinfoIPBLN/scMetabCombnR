# scMetabCombnR

Pathway activity in single-cell RNA-seq, combining two published approaches in
one R package:

- the **pathway activity per cell type** of Xiao, Dai & Locasale (2019), with
  its normalisation on low-dropout reference genes and its label-permutation
  test;
- the **per-cell gene-set scores** of scMetabolism (Wu et al. 2022): VISION,
  AUCell, ssGSEA and GSVA.

Both run on any GMT file, so the analysis is not limited to metabolism. The
package adds a table that puts the scoring methods side by side, a comparison
of the significant gene sets by the genes they share, and dot and box plots.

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

```r
library(scMetabCombnR)
library(Seurat)

seu <- readRDS("seurat_object.rds")
cell_types <- as.character(Idents(seu))
```

### 1. Normalise

Genes detected in at least 75% of the cells of every cell type are used as
reference to compute scran deconvolution size factors.

```r
norm <- sc.normalize(seu, method = "deconvolution",
                     rate_minimal_detection = 0.75, outDir = "normalised")
```

The normalised matrix is returned (sparse). With `outDir` it is also written
to `normalised/Deconvolution_umi.rds`, next to a box plot of the relative
expression of the reference genes per cell type
(`deconvolution_ratio_distribution.pdf`). The other methods are
`"upper_quartile"`, `"tmm"`, `"rle"` and `"sctransform"`.

### 2. Score the gene sets and test them

```r
obj <- CreateSeuratObject(counts = norm)
obj$cell_type <- cell_types
Idents(obj) <- cell_types

obj <- sc.compute.activity.score(obj, method = "AUCell",
                                 metabolism.type = "KEGG",
                                 ncores = 8, num.permut = 1000,
                                 out.filepath = "scores",
                                 out.filename = "kegg_aucell")
```

`method` is `"VISION"`, `"AUCell"`, `"ssGSEA"`, `"gsva"`, or `"combined"` to
run VISION, AUCell and ssGSEA one after the other. `metabolism.type` is
`"KEGG"`, `"REACTOME"` or the path to a `.gmt` file.

The scores of each method are stored in the object as an assay named
`METABOLISM_<method>`, and the tables per cell type in
`obj@misc$scMetabCombnR`. Read them with:

```r
scores <- metabolism_scores(obj)          # gene sets x cells
tables <- metabolism_results(obj)         # $score_collapsed_cell_type, $pvals
metabolism_methods(obj)                   # methods stored in the object
```

If `out.filepath` is given, the same tables are written there:

| File | Content |
| --- | --- |
| `<out.filename>_<method>.txt` | score of every gene set in every cell |
| `<out.filename>_<method>_cell_types_collapsed.txt` | mean score per cell type |
| `<out.filename>_pvals.txt` | permutation p-value per gene set and cell type |
| `<out.filename>_final_table_cell_types_pvals.txt` | mean scores and p-values together |

The tables are comma-separated. Without `out.filepath` nothing is written.
Call `set.seed()` before the function to make the p-values reproducible.

### 3. Plot

```r
top <- names(sort(rowSums(metabolism_scores(obj)), decreasing = TRUE))[1:20]
DotPlot.metabolism(obj, pathway = top, phenotype = "cell_type", norm = "y")
BoxPlot.metabolism(obj, pathway = top[1:10], phenotype = "cell_type", ncol = 1)
```

### 4. Combine the methods

After running VISION, AUCell and ssGSEA into the same folder:

```r
semantic_analyses(
  input = list.files("scores", pattern = "_final_table_cell_types_pvals.txt$",
                     full.names = TRUE),
  gmtFile = system.file("extdata", "KEGG_metabolism_nc.gmt",
                        package = "scMetabCombnR"),
  overlap_number = 2, nCores = 8,
  out.filepath = "scores", out.filename = "combined",
  name_similarity = FALSE)
```

`combined_pvals_2_out_of_3.txt` holds, for every gene set that is significant
in at least `overlap_number` methods, the scores, p-values and adjusted
p-values of each method and the number of methods that are significant in each
cell type. The gene sets are then clustered by the Jaccard index of their
genes. `name_similarity = TRUE` also clusters them by pairwise alignment of
their names. The dendrograms and heat maps go to one file,
`combined_similarity_plots.pdf`.

### 5. Pathway activity per cell type

The original statistic of Xiao et al. (2019), with its gene filters:

```r
activity <- pathway_activity(matrix_UMI_norm = norm,
                             gmtFile = system.file("extdata", "KEGG_metabolism_nc.gmt",
                                                   package = "scMetabCombnR"),
                             outDir = "pathway_activity", out.filename = "kegg",
                             label_cells = cell_types, num_perm = 5000, cores = 8)
```

It returns the activity and p-value tables and the genes that entered each
gene set. With `outDir` it also writes the tables, a heat map, a violin plot
and one PDF with a bar plot per gene set. `locasale_gsea_funct()` is the
former name of the function and still works.

## How the p-values are computed

Both `sc.compute.activity.score()` and `pathway_activity()` use the test of
Xiao et al. (2019). The statistic of a gene set in a cell type is the weighted
mean, over its genes, of the mean expression of the gene in that cell type
divided by its average across cell types. A gene weighs the reciprocal of the
number of gene sets that contain it. The cell-type labels are shuffled and the
p-value is the fraction of shuffles with a more extreme statistic, on the side
of the observed value (above or below 1).

Three consequences:

- In `sc.compute.activity.score()` the p-values are computed from the
  expression matrix, not from the VISION, AUCell or ssGSEA scores. The test is
  the same for every scoring method, so it is run once and every method gets
  the same p-values.
- `pathway_activity()` applies the gene filters of the original pipeline
  (genes detected in every cell type, outlying ratios removed);
  `sc.compute.activity.score()` does not.
- Single cells are the unit that is shuffled. Samples or donors are not taken
  into account.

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

The expression matrix stays sparse. The permutation test computes the mean
expression of every gene per cell type once per permutation and derives all
gene sets from it, so its cost does not grow with the number of gene sets.
ssGSEA and GSVA convert the matrix to a dense one inside GSVA, which for
50,000 cells and 38,000 genes is about 15 GB.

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
al. 2009), scran (Lun et al. 2016).

## Licence

GPL-3.
