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
