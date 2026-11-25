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
remotes::install_github("YosefLab/VISION@v3.0.2")
remotes::install_github("BioinfoIPBLN/scMetabCombnR",
                        repos = BiocManager::repositories())
```

VISION is only needed for `method = "VISION"`. Human gene symbols are
expected.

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
sc.normalize(inputrds = "seurat_object.rds", method = "deconvolution",
             rate_minimal_detection = 0.75, outDir = "normalised",
             cores = 8, write_envir = FALSE)
```

This writes `normalised/Deconvolution_umi.rds` and a box plot of the relative
expression of the reference genes per cell type
(`deconvolution_ratio_distribution.pdf`). The other methods are
`"upper_quartile"`, `"tmm"`, `"rle"` and `"sctransform"`.

### 2. Score the gene sets and test them

```r
norm <- readRDS("normalised/Deconvolution_umi.rds")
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

The results are stored in `obj@assays$METABOLISM` (`score`,
`score_collapsed_cell_type`, `pvals`) and written to `out.filepath`:

| File | Content |
| --- | --- |
| `<out.filename>_<method>.txt` | score of every gene set in every cell |
| `<out.filename>_<method>_cell_types_collapsed.txt` | mean score per cell type |
| `<out.filename>_pvals.txt` | permutation p-value per gene set and cell type |
| `<out.filename>_final_table_cell_types_pvals.txt` | mean scores and p-values together |

The tables are comma-separated.

### 3. Plot

```r
top <- names(sort(rowSums(obj@assays$METABOLISM$score), decreasing = TRUE))[1:20]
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
their names, which needs one alignment per pair of gene sets and is slow with
thousands of them.

### 5. Pathway activity per cell type

The original statistic of Xiao et al. (2019), with its gene filters:

```r
locasale_gsea_funct(matrix_UMI_norm = norm,
                    gmtFile = system.file("extdata", "KEGG_metabolism_nc.gmt",
                                          package = "scMetabCombnR"),
                    outDir = "pathway_activity", out.filename = "kegg",
                    label_cells = cell_types, num_perm = 5000, cores = 8)
```

It writes the activity and p-value tables, an interactive heat map, a violin
plot and one bar plot per gene set.

## How the p-values are computed

Both `sc.compute.activity.score()` and `locasale_gsea_funct()` use the test of
Xiao et al. (2019). The statistic of a gene set in a cell type is the weighted
mean, over its genes, of the mean expression of the gene in that cell type
divided by its average across cell types. A gene weighs the reciprocal of the
number of gene sets that contain it. The cell-type labels are shuffled and the
p-value is the fraction of shuffles with a more extreme statistic, on the side
of the observed value (above or below 1).

Three consequences:

- In `sc.compute.activity.score()` the p-values are computed from the
  expression matrix, not from the VISION, AUCell or ssGSEA scores. The test is
  the same for every scoring method, and the p-values of two methods differ
  only through the random shuffles.
- `locasale_gsea_funct()` applies the gene filters of the original pipeline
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

## Resources

The expression matrix is handled as a dense matrix. A data set of 50,000 cells
and 38,000 genes needs about 15 GB for one copy of it, and the functions hold
several. Scoring and permutations run in parallel with forked processes
(`ncores`, `ncores.permut`), so they need Linux or macOS.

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
