# scMetabCombnR 0.5.1

Documentation only. No function computes anything else than in 0.5.0.

- The help of `sc.normalize()` says where the default of
  `rate_minimal_detection` comes from: genes detected in at least 75% of the
  cells of every cell type is the rule of the code of Xiao et al. (2019),
  while the Methods of their paper speak of 25% of the cells. It also says
  that the original pipeline counted the cells after imputation with
  scImpute, and the package in the matrix it is given.

# scMetabCombnR 0.5.0

Additions and warnings. The existing functions give the same results as in
0.4.0. Seven helper functions are no longer exported.

## Input

- `sc.compute.activity.score()`, `sc.normalize()`, `pathway_activity()`,
  `pathway_heterogeneity()` and `sc.impute()` warn when the expression values
  look log-transformed: no whole numbers and nothing of 20 or above. They
  expect counts or values on the linear scale. The tables of a public data
  set that are labelled as UMI counts hold values that were log-normalised
  twice, and 0.4.0 would have scored them as they are.

## Imputation

- New `sc.impute()`: imputation as a step of its own, with ALRA or with
  scImpute (Li and Li 2018), the imputation of the pipeline of Xiao et al.
  (2019). A Seurat object or SingleCellExperiment comes back with the
  imputed matrix in an additional assay, and a matrix as a matrix. scImpute
  is an optional package from GitHub. It gets the matrix as a binary file,
  so the values are not cut to 15 digits as in the text files it is usually
  given.
- The help of `imputation = TRUE` says what ALRA does to the scores: in four
  public data sets the VISION scores after ALRA had a Spearman correlation
  of 0.18 to 0.67 with the scores of the same cells without imputation. The
  default stays `FALSE`.

## Samples as the unit

- `condition_contrast(adjust_detected = TRUE)` compares the conditions at an
  equal number of detected genes per cell. The slope of the score on the
  number of detected genes is estimated among the cells of the same sample,
  within the cell type, and the sample means are moved to a common number of
  detected genes before the test. The default is unchanged.
- Checked on three data sets. In the interferon data of the vignette the
  treated and the control cells have nearly the same number of detected
  genes (ratio 0.94 to 1.06 over the cell types) and the adjustment changes
  little: the interferon set keeps its rank in six of eight cell types with
  VISION and AUCell, and the t statistics before and after correlate 0.97
  to 0.99. Activated T cells have 26% more detected genes than resting
  ones; 12 of 16 gene sets with an expected direction are still found with
  VISION, AUCell and UCell, and the two fatty-acid oxidation sets that
  AUCell called up, against the expectation, are no longer called. In sham
  comparisons 4.7 to 5.1% of the tests are below 0.05, as without the
  adjustment.
- If the condition itself changes the number of detected genes, the
  adjustment removes that part of the difference too. The help says so and
  asks for both results in that case.

## Heterogeneity within cell types

- The help of `pathway_heterogeneity()` states that the result depends on the
  scale of the input. Among the malignant cells of the melanoma data of Xiao
  et al., oxidative phosphorylation ranks first in 5 of 8 tumours with TPM,
  in 2 of 8 with ten times the values and in 8 of 8 with a tenth of them.

## Exports

- No longer exported: `alra()`, `choose_k()`, `randomized.svd()`,
  `normalize_data()`, `estimateSizeFactorsForMatrix()`, `num_of_pathways()`
  and `locasale_gsea_funct()`, the former name of `pathway_activity()`. They
  stay in the package, which uses them. `sc.impute(method = "ALRA")` is the
  call for ALRA and `pathway_activity()` the one for the activity.

## Other

- `citation("scMetabCombnR")` gives the package and the papers of Xiao et
  al. (2019) and Wu et al. (2022).
- 108 unit tests with 545 expectations (90 and 469 in 0.4.0). They run
  92.2% of the lines of the package.

# scMetabCombnR 0.4.0

Additions. The existing functions give the same results as in 0.3.0, except
that a SingleCellExperiment now comes back as a SingleCellExperiment.

## Samples as the unit

- New `pseudobulk_contrast()`: a second comparison of two conditions with
  samples as the unit. The counts of each sample are summed within the cell
  type and every gene set is tested on the sums with the rotation test
  `fry()` of limma, after `voom()`. It does not go through a score per cell.

## Scoring

- `aucMaxRank = "auto"` sets the window of AUCell to the number of genes that
  90% of the cells have detected, if that is smaller than the default of
  AUCell (5% of the genes) and not below 50. The default is unchanged. On
  the data of the vignette the automatic window leaves 21 of 2,890 gene sets
  that follow the number of detected genes (290 with the default window).
  It also has a cost: scores depend more on the other genes of the cell. In
  data of resting and activated T cells the TCA cycle went down with the
  automatic window while its genes went up on the summed counts.

## Normalisation

- `sc.normalize(method = "library_size")`: counts divided by the total count
  of the cell, scaled to a mean of 1. It needs no reference genes.

## SingleCellExperiment

- `sc.compute.activity.score()` returns a SingleCellExperiment when it is
  given one: the scores of each method are an alternative experiment
  `METABOLISM_<method>` and the tables are in `metadata(obj)$scMetabCombnR`.
  In 0.3.0 the result was a Seurat object.
- `metabolism_scores()`, `metabolism_results()`, `metabolism_methods()`,
  `metabolism_gene_sets()`, `save_results()`, `condition_contrast()`,
  `cell_type_effects()`, `score_diagnostics()`, `top_gene_sets()`,
  `combine_methods()`, `DotPlot.metabolism()` and `BoxPlot.metabolism()` work
  on both kinds of object.

## Other

- Gene sets of another species than the data stop with a message that says
  so. Before, the message was that no gene set had 10 to 500 detected genes.
- The vignette uses `"auto"`, `sc.normalize(method = "library_size")` and
  `pseudobulk_contrast()`.

# scMetabCombnR 0.3.0

Extensions. The existing functions give the same results as in 0.2.1; what
changes is the default collection of gene sets.

## Gene sets

- The KEGG gene sets are no longer part of the package, because KEGG does
  not allow its data to be redistributed. `metabolism.type = "KEGG"` stops
  with a message that says how to get them from MSigDB. The default of
  `sc.compute.activity.score()` is now `"REACTOME"`.
- Two new collections: `"REACTOME_METABOLISM"`, the 325 human pathways below
  "Metabolism" in Reactome release 98, and `"HUMAN_GEM"`, the 138 subsystems
  of Human-GEM 2.1.1 with the genes of their reactions.
  `bundled_gene_sets()` lists the collections; `data-raw/build_gene_sets.R`
  builds the two new ones from the downloads of Reactome and Human-GEM.
- New `msigdb_gmt()`: a collection of MSigDB as a GMT file, through msigdbr.
- New `write_gmt()`, the reverse of `gmtPathways()`.
- Gene sets can be given as a named list wherever a GMT file is accepted.
  `pathway_activity()` and `semantic_analyses()` also take the keywords.

## Scoring

- New scorer UCell: `method = "UCell"` in `sc.compute.activity.score()`,
  with the window `ucellMaxRank`, and `ucell_funct()`.
- `metabolism_gene_sets()` has one more column per method that says whether
  the method scored the gene set. AUCell leaves out gene sets with less than
  20% of their genes in the matrix, and VISION those with fewer than 5 genes
  detected in at least 0.1% of the cells; until now such gene sets were
  listed as scored. A message reports how many there are.

## Heterogeneity within cell types

- New `pathway_heterogeneity()`, the second analysis of Xiao et al. (2019):
  within each cell type, a principal component analysis scores how much
  every gene varies among the cells, and a pre-ranked enrichment analysis
  finds the gene sets that hold the genes with the highest scores. The
  enrichment is run with fgsea instead of the GSEA Java program.

## Normalisation

- `sc.normalize()` warns when fewer than 50 reference genes are found. In
  the droplet data of the vignette (median of 519 detected genes per cell)
  16 genes are detected in 75% of the cells of every cell type, and the
  size factors computed on them are unstable.

## Input

- `sc.compute.activity.score()`, `sc.normalize()`, `pathway_activity()` and
  `pathway_heterogeneity()` accept a SingleCellExperiment. It is converted
  to a Seurat object: the `counts` assay, the cell metadata, and
  `colLabels()` as cell types.

## Documentation and tests

- New vignette `interferon`: the workflow on the data of Kang et al. (2018),
  where the answer is known. It was run once on the full data and its output
  is saved in the package.
- Unit tests for all of the above. Among them, the UCell score and the gene
  scores of the heterogeneity analysis are compared with plain
  implementations.
- `vision_funct()` was run on 100,300 cells and gave one score per cell.
  With that many cells VISION switches to pooling, and the `analyze()` of
  VISION 3.0.2 stops with an error in that step.

# scMetabCombnR 0.2.1

Fixes found by running the code that the unit tests did not reach.

- `save_results()` computed the mean scores per cell type from the columns
  in the order in which they were given. For a score matrix with the cells
  in another order than in the object, the scores per cell were stored
  correctly and the means per cell type were wrong. The columns are now put
  in the order of the object first. `sc.compute.activity.score()` was not
  affected: it passes the scores in the order of the object.
- With several methods, `sc.compute.activity.score()` wrote the scores to
  files with the method twice in the name (`<out.filename>_vision_vision.txt`).
  They are now `<out.filename>_<method>.txt` and
  `<out.filename>_<method>_cell_types_collapsed.txt`, as with one method.
- `imputation = TRUE` on 100 cells or genes or fewer stops with a message
  that says so. Before, the error came from ALRA ("K must be smaller than
  the min(m,n)").
- New unit tests: the ALRA imputation, the `.xlsx` and `.RData` output of
  all functions, GSVA through `sc.compute.activity.score()`, Seurat v3
  assays, the `rle` and `sctransform` normalisations, the tables per sample
  of `pathway_activity()` and the alignment output of `semantic_analyses()`.
  The tests run 92% of the lines of the package (80% before).

# scMetabCombnR 0.2.0

The statistics change in this version, so results differ from 0.1.1.

## p-values

- Permutation p-values are `(b + 1) / (m + 1)` (Phipson and Smyth 2010) and
  two-sided. They can no longer be zero. The p-value of Xiao et al. (2019),
  one-sided on the side where the observed value falls, is below 0.05 in 10
  to 11% of the tests on simulated data without any difference; the
  two-sided one in 5 to 6%. `alternative = "observed.direction"` gives the
  former.
- `sc.compute.activity.score()` tests each scoring method on its own scores:
  the statistic is the mean score of the gene set in the cell type. Before,
  the test was computed from the expression matrix and was the same for
  every method.
- The p-values are adjusted over all gene sets within each cell type
  (`padj`). `semantic_analyses()` adjusted them after keeping the gene sets
  with a p-value below 0.05; it now adjusts over all gene sets of each table
  and shows the values of every method for the gene sets it keeps.
- New `zscore` tables: the distance of the observed value from the mean under
  shuffled labels, in standard deviations. Unlike the p-value it has no floor
  at `2 / (m + 1)`.
- New `effect_size` table in `sc.compute.activity.score()`: difference
  between the mean score in the cell type and in the other cells, in pooled
  standard deviations.

## Samples as the unit

- New `condition_contrast()`: compares two conditions on the mean score per
  sample within each cell type (limma, robust variance moderation), with an
  optional blocking factor for paired designs.
- New `cell_type_effects()`: effect size of every gene set in every cell type
  and the number of samples in which the difference has the same sign. It
  gives no p-value.
- `pathway_activity()` has a `sample` argument: the activity is also computed
  within each sample, and the result says in how many samples it is on the
  same side of 1.

## Gene sets and scorers

- `sc.compute.activity.score()` scores only the gene sets with 10 to 500
  genes detected in the data (`min.genes`, `max.genes`).
  `metabolism_gene_sets()` lists all gene sets with their number of detected
  genes and whether they were scored.
- `pathway_activity()` uses the thresholds of Xiao et al. (2019): at least 5
  genes in the matrix and 3 after the filters (`min_genes`,
  `min_genes_filtered`). They were 2 and 2.
- `method` takes several methods at once. The default is `"AUCell"`.
  `"combined"` now stands for VISION and AUCell; ssGSEA and GSVA are still
  available, with a message that their scores of single cells follow the
  number of detected genes.
- `aucell_funct()` and `sc.compute.activity.score()` have an `aucMaxRank`
  argument. AUCell reports how many cells have fewer detected genes than its
  window and warns above one half.
- AUCell ranks and scores the cells in blocks of 2,000, in parallel. Before,
  only the ranking used several cores, and the scoring of about 3,000 gene
  sets took more than 40 minutes on one core for 25,000 cells. The ranks of
  all cells are no longer held in memory at once.
- The AUCell scores are reproducible with `set.seed()`, whatever the number
  of cores. AUCell ranks the genes without counts at random, and the workers
  drew those ranks from streams that changed with the number of cores.
- The blocks are handed to AUCell as dense matrices. Forked workers that read
  blocks of a sparse matrix (DelayedArray) waited forever when the R session
  had used several threads before, for example in `data.table::fread()`;
  setting the number of threads to one in the workers did not prevent it.
- `vision_funct()` runs the scoring step of VISION (`calcSignatureScores()`)
  instead of the whole `analyze()`, which also computes a latent space,
  projections and autocorrelations. The scores are identical (1,000 cells and
  79 gene sets: 0.5 s instead of 16.5 s). `analyze()` fails on small
  matrices and pools the cells above 100,000 cells; there is now one score
  per cell for any number of cells.
- `gsva_funct()` uses the Poisson kernel only if all values are whole numbers
  and the Gaussian kernel otherwise. Before, the Poisson kernel was applied
  to normalised values.
- New `score_diagnostics()`: correlation of every score with the number of
  detected genes per cell, over all cells and within cell types.
- New `combine_methods()`: the methods side by side from the Seurat object,
  without filtering.
- New `top_gene_sets()`: gene sets ranked by effect size.

## Normalisation and imputation

- `sc.normalize(method = "deconvolution")` computes the size factors within
  cell types, as Xiao et al. (2019) do (`by_cell_type = TRUE`). Before, all
  cells were one cluster.
- `"tmm"` and `"upper_quartile"` multiply the edgeR factor by the library
  size on the reference genes. Before, the counts were divided by the edgeR
  factor alone, which does not remove differences in sequencing depth.
- `imputation = TRUE` gives ALRA library-normalised log expression with cells
  in rows, as ALRA expects. Before, it received raw counts with genes in
  rows.

## Other

- `pathway_activity()` takes a Seurat object and `"KEGG"` or `"REACTOME"` as
  `gmtFile`.
- A GMT file with repeated gene-set names is refused.
- With iheatmapr installed, `pathway_activity()` of 0.1.1 left a folder
  `<out.filename>_pathway_activity_heatmap_files` next to the HTML heat map
  and an `Rplots.pdf` in the working directory (0.1.0 left the `Rplots.pdf`
  in the output folder). Neither is written any more. Without pandoc the
  function stopped with an error; the HTML file is then written together
  with that folder.
- limma is a new dependency.

# scMetabCombnR 0.1.1

The package now installs without VISION, runs without side effects and keeps
the expression matrix sparse. The statistics are those of 0.1.0. On a test
object of 1,000 cells the normalised matrix, the scores of AUCell and ssGSEA
per cell, the pathway activities and the combined table of
`semantic_analyses()` are identical to 0.1.0 (differences below 1e-15), and
the p-values agree within the error of the permutations.

## Dependencies

- VISION, iheatmapr, openxlsx, pwalign or Biostrings, rsvd, Seurat,
  sctransform, glmGamPoi and future are optional. A function that needs one
  of them says so when it is missing.
- cluster, dplyr, ggpubr, ggrepel, matrixStats, pbmcapply, peakRAM, reshape2,
  scater, simona and viridis are no longer used.

## No side effects

- No function changes the working directory, attaches packages, changes
  options or writes to the global environment.
- Files are written only when an output folder is given (`out.filepath`,
  `outDir`). Before, the default was the working directory.
- `write_envir = TRUE` saves the objects of the function to the same `.RData`
  file as before, without copying them to the global environment.
- The functions return their results: `sc.normalize()` the normalised matrix,
  `pathway_activity()` the activity and p-value tables and the genes used,
  `semantic_analyses()` the combined table and the similarity matrices.
  These are returned invisibly.
- Progress is reported with `message()`.

## Scores in the Seurat object

- The scores of each method are stored as an assay `METABOLISM_<method>`,
  and the tables per cell type in `obj@misc$scMetabCombnR`. Read them with
  the new `metabolism_scores()`, `metabolism_results()` and
  `metabolism_methods()`. `obj@assays$METABOLISM$score` no longer exists.
- Several methods can be kept in one object, also from separate calls.
- A Seurat object that fails `validObject()` is refused with a message that
  explains the usual cause (metadata whose row names are not the cell names).
- Cell names are kept as they are. Before, `-` became `.` in the tables.

## Speed and memory

- The expression matrix is no longer converted to a dense data frame.
- The permutation test computes the mean expression of every gene per cell
  type once per permutation, with one sparse matrix product, and derives the
  activity of all gene sets from it. Before, every gene set was permuted on
  its own.
- In `sc.compute.activity.score()` the test is run once and its p-values are
  attached to every scoring method. It never depended on the scores.
- The permutations are reproducible with `set.seed()`, whatever the number of
  cores.
- `sc.normalize()` keeps the matrix sparse.
- `semantic_analyses()` computes the Jaccard index with one matrix product
  (same values) and aligns the gene-set names in vectorised calls (76 gene
  sets: 11 s instead of 270 s). The alignment scores are the one numeric
  change of this version: all names are now scored with one alphabet, while
  before each pair was scored with the letters of that pair. On 76 gene sets
  the new scores correlate 0.9995 with the old ones. The combined table and
  the list of gene sets that pass are identical.
- The per-gene-set log of the permutations is gone; `verbose` is ignored.

## Fixes

- Running several scoring methods in one session, or `method = "combined"`,
  could hang: the tables were written with several threads, and the worker
  processes that AUCell forks afterwards waited forever. The tables are now
  written with one thread.
- Gene-set names with commas (most KEGG names) broke the comma-separated
  tables, and `<out.filename>_final_table_cell_types_pvals.txt` had empty
  scores for them. Such names are now quoted.
- A gene set with an activity of exactly 1 took the p-value of the previous
  cell type; it now gets 1.
- `pathway_activity()` failed when a single gene set was left after the
  filters.

## Names and files

- `locasale_gsea_funct()` is now `pathway_activity()`; the old name still
  works.
- `pathway_activity()` writes the bar plots to one PDF
  (`<out.filename>_pathway_global_activity_barplots.pdf`) instead of one file
  per gene set, and the heat map as a PDF, plus an HTML file if iheatmapr is
  installed. The heat-map files have an underscore after the prefix. The PNG
  is no longer written.
- `semantic_analyses()` no longer assumes cell-type names of a particular
  data set: the columns are ordered by cell type, then scores, p-values,
  adjusted p-values and number of methods. Cell-type names may contain any
  character. The dendrograms and heat maps go to one PDF
  (`<out.filename>_similarity_plots.pdf`); heat maps are skipped above
  `max_heatmap` gene sets. `GO_terms = TRUE` stops with a message; it never
  worked.
- `DotPlot.metabolism()` and `BoxPlot.metabolism()` have a `method` argument.
- `sc.normalize()` takes a Seurat object or the path to one, and its
  arguments have defaults. Without reference genes it stops with an error
  instead of returning nothing.
- `sc.compute.activity.score()` and `sc.normalize()` have an `assay`
  argument.

## Tests

- Unit tests on simulated data (`tests/testthat`), including a plain
  implementation of the statistic of Xiao et al. (2019) and of its
  permutation test that the package has to match.

# scMetabCombnR 0.1.0

First version as a package. The code is the script
`scMetabolism_functions_0725.R`, split into one file per topic. Everything not
listed below is unchanged from that script.

## Packaging

- The bundled gene sets are read from `inst/extdata` (`"KEGG"`, `"REACTOME"`).
  `metabolism.type = "CP"` now stops with a message: the MSigDB file is not
  bundled, pass its path instead.
- `options(warn = 1)` is no longer set. `Matrix.warnDeprecatedCoerce = 0` is
  set when the package is loaded, unless the option already has a value.
- `estimateSizeFactorsForMatrix()` (needed by `sc.normalize(method = "rle")`)
  and the ALRA helpers `choose_k()`, `randomized.svd()` and `normalize_data()`
  (needed by `imputation = TRUE`) are now part of the package. They were
  called but not defined in the script.

## From scMetabolism 0.2.2

- Counts are read with the Seurat v5 aware accessor of scMetabolism 0.2.2
  (`LayerData()`, joining split layers), with a fallback for Seurat v4. It
  replaces the `@counts` / `$counts` attempts in `sc.normalize()` and
  `sc.compute.activity.score()`.

## Fixes

`sc.compute.activity.score()`

- `out.filename = NULL` failed on an undefined object; the default is now
  `"metabolism_score"`.
- `method = "combined"` did not work (results of the forked jobs never reached
  the parent process, plus two misspelt function names). It now runs VISION,
  AUCell and ssGSEA one after the other through the same code as a single
  method, with `out.filename` suffixed by the method, and keeps
  `score_<method>`, `score_collapsed_cell_type_<method>` and `pvals_<method>`
  in the object.
- `method` is checked and matched without regard to case.
- The mean scores per cell type are read back from the exact file that was
  written, not from a file-name pattern.
- Gene sets that fail in the permutations are rerun at most three times and
  then left as `NA` with a warning. Before, a gene set that always failed kept
  the function in an endless loop. Failed gene sets are found by position
  rather than by using their names as regular expressions, and the number of
  cores of the reruns is at least one.
- With `verbose = TRUE`, characters that are not valid in file names are
  replaced in the log file names, and the closing log line no longer says
  "only one gene" for every gene set.

`locasale_gsea_funct()`

- `label_cells` given as a `.txt` path failed on an undefined object. The file
  is now read with one label per line, so labels may contain spaces.
  `label_cells = NULL` uses the column names of the matrix.
- New argument `cores`; the function used a variable of the global
  environment.
- The bar plots were written into a folder that did not exist. They are now
  `<outDir>/<out.filename>_pathway_global_activity_barplot_<gene set>.pdf`.
- `colAlls()` is called from matrixStats explicitly.

`sc.normalize()`

- `method = "sctransform"` saved its matrix as `RLE_umi.rds`; it is now
  `sctransform_umi.rds`.

`semantic_analyses()`

- The number of significant methods per cell type matched the columns by using
  the cell-type name as a regular expression. Names with `+` matched nothing,
  and a name contained in another one counted the columns of both. The columns
  are now matched exactly.
- `write_xlsx_file = TRUE` overwrote `<out.filename>_pvals_2_out_of_3.txt`
  with an Excel file; it now writes `.xlsx`.
- The dendrogram of shared genes clustered on the Jaccard similarity as if it
  were a distance; it now uses `1 - Jaccard`.
- The alignment of gene-set names uses pwalign when it is installed and
  Biostrings otherwise.
- New arguments `name_similarity` and `gene_similarity` (both `TRUE`) to skip
  either comparison.

## Speed, same results

- In the permutations of `sc.compute.activity.score()`, the GMT file and the
  gene weights were read and recomputed for every gene set; they are now
  computed once. The expression of the genes of a gene set is converted to a
  matrix once instead of being subset from a data frame in every permutation.
