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
