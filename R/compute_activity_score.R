#' Per-cell pathway scores, means per cell type and permutation tests
#'
#' Scores every gene set in every cell with VISION, AUCell, ssGSEA or GSVA
#' (as scMetabolism does) or with UCell, and summarises the scores per cell
#' type: mean score, effect size against the other cells, and a permutation
#' p-value.
#'
#' Each scoring method is tested on its own scores. The statistic is the mean
#' score of the gene set in the cell type; the cell-type labels are shuffled
#' `num.permut` times and the p-value is `(b + 1) / (m + 1)`, where `m` is the
#' number of shuffles and `b` the number of shuffles with a mean at least as
#' extreme as the observed one (Phipson and Smyth 2010). By default the
#' p-value is two-sided. The p-values are adjusted over the gene sets within
#' each cell type (Benjamini-Hochberg).
#'
#' A p-value from `m` shuffles cannot be smaller than `2 / (m + 1)`, so with
#' thousands of gene sets few of them can pass the adjustment unless many
#' reach that floor. The `zscore` table does not have this limit: it is the
#' distance of the observed mean from its expectation under shuffling, in
#' standard deviations of the mean of a shuffled group, and can be used to
#' rank the gene sets.
#'
#' Single cells are the unit that is shuffled. Cells of one sample are not
#' independent, so with many cells almost every gene set gets a small
#' p-value: read these p-values as a description of the data set at hand, not
#' as evidence that would hold in other samples. The effect size (difference
#' between the mean score in the cell type and in the other cells, in pooled
#' standard deviations) says how large a difference is. To compare conditions
#' with samples as the unit, use [condition_contrast()]; to see whether a
#' cell-type difference holds in every sample, use [cell_type_effects()].
#'
#' Gene sets with fewer than `min.genes` or more than `max.genes` genes
#' detected in the data are not scored. Small gene sets give unstable scores
#' and very large ones are unspecific; 10 to 500 is the range used by the
#' authors of GSVA. Two scorers leave out further gene sets by rules of their
#' own: AUCell those with less than 20% of their genes in the matrix, and
#' VISION those with fewer than 5 genes detected in at least 0.1% of the
#' cells.
#'
#' The expression matrix is the `counts` of the assay, used as it is and kept
#' sparse. The pathway activity of Xiao et al. (2019), which is computed from
#' the expression of the genes and not from scores, is in
#' [pathway_activity()].
#'
#' The permutations are drawn from R's random number generator, so
#' `set.seed()` before the call makes the p-values reproducible, whatever the
#' number of cores.
#'
#' @param obj Seurat object whose identities (`Idents()`) are the cell types.
#'   A SingleCellExperiment is also accepted: its `counts` assay is scored
#'   and its `colLabels()` are the cell types.
#' @param method One or several of `"VISION"`, `"AUCell"`, `"UCell"`,
#'   `"ssGSEA"` and `"gsva"`, without regard to case. `"combined"` stands for
#'   `c("VISION", "AUCell")`.
#' @param imputation Impute the matrix with ALRA before scoring. The scores
#'   are then computed on imputed, library-normalised log expression. ALRA
#'   needs more than 100 cells and more than 100 genes. Imputation changes
#'   the scores by itself: in four public data sets the VISION scores after
#'   ALRA had a Spearman correlation of 0.18 to 0.67 with the scores of the
#'   same cells without imputation (median over the gene sets), with no
#'   known answer to tell which are nearer to the truth. ALRA also draws
#'   random numbers, so two runs give different scores unless `set.seed()`
#'   is called before. [sc.impute()] runs the imputation as a step of its
#'   own, with ALRA or scImpute.
#' @param ncores Number of cores for the scores.
#' @param metabolism.type Gene sets: a keyword of [bundled_gene_sets()]
#'   (`"REACTOME"`, `"REACTOME_METABOLISM"` or `"HUMAN_GEM"`), the path to a
#'   `.gmt` file, for example from [msigdb_gmt()], or a named list with one
#'   character vector of gene symbols per gene set.
#' @param only.imp Stop after the imputation and return the imputed matrix.
#' @param imp.filepath Folder where the imputed matrix is written.
#' @param out.filepath Output folder. Nothing is written if `NULL`.
#' @param out.filename Prefix of the output files; `"metabolism_score"` if
#'   `NULL`. The files with the scores are `<out.filename>_<method>.txt` and
#'   `<out.filename>_<method>_cell_types_collapsed.txt`. The tables of the
#'   test are `<out.filename>_pvals.txt` and
#'   `<out.filename>_final_table_cell_types_pvals.txt` with one method, and
#'   `<out.filename>_<method>_pvals.txt` and
#'   `<out.filename>_<method>_final_table_cell_types_pvals.txt` with several.
#' @param num.permut Number of label permutations; `0` skips the test.
#' @param ncores.permut Number of cores for the permutations; `ncores` if
#'   `NULL`.
#' @param write_xlsx_file Also write the tables as `.xlsx`.
#' @param write_envir Save the objects of the function to `.RData` files in
#'   `out.filepath`.
#' @param verbose Kept for compatibility and ignored.
#' @param assay Assay with the counts.
#' @param min.genes,max.genes Smallest and largest number of detected genes of
#'   a gene set for it to be scored.
#' @param aucMaxRank Window of AUCell: a number, `"auto"` or `NULL`, see
#'   [aucell_funct()].
#' @param ucellMaxRank Window of UCell, see [ucell_funct()].
#' @param alternative `"two.sided"`, or `"observed.direction"` for the
#'   one-sided p-value of Xiao et al. (2019), taken on the side where the
#'   observed value falls. The latter is below 0.05 in about 10% of the tests
#'   when there is no difference.
#' @return The object with one assay `METABOLISM_<method>` per scoring
#'   method (gene sets by cells) and, in `obj@misc$scMetabCombnR`, the tables
#'   of each method: `score_collapsed_cell_type`, `effect_size`, `zscore`,
#'   `pvals` and `padj`, all with gene sets in rows and cell types in columns.
#'   A SingleCellExperiment comes back as a SingleCellExperiment, with the
#'   scores as alternative experiments and the tables in its metadata.
#'   Read them
#'   with [metabolism_scores()] and [metabolism_results()];
#'   [metabolism_gene_sets()] lists the gene sets with their number of
#'   detected genes, whether they passed the size filter (`kept`) and, in one
#'   column per method, whether that method scored them. If `out.filepath` is
#'   given, the tables are also written there.
#' @references Wu Y, Yang S, Ma J, et al. (2022). Spatiotemporal immune
#'   landscape of colorectal cancer liver metastasis at single-cell level.
#'   Cancer Discov 12:134-153.
#'
#'   Phipson B, Smyth GK (2010). Permutation p-values should never be zero:
#'   calculating exact p-values when permutations are randomly drawn. Stat
#'   Appl Genet Mol Biol 9:Article 39.
#'
#'   Haenzelmann S, Castelo R, Guinney J (2013). GSVA: gene set variation
#'   analysis for microarray and RNA-seq data. BMC Bioinformatics 14:7.
#'
#'   Andreatta M, Carmona SJ (2021). UCell: robust and scalable single-cell
#'   gene signature scoring. Comput Struct Biotechnol J 19:3796-3798.
#' @export sc.compute.activity.score
sc.compute.activity.score <- function(obj, method = "AUCell", imputation = F, ncores = 5, metabolism.type = "REACTOME", only.imp = F, imp.filepath = NULL, out.filepath = NULL, out.filename = NULL, num.permut = 1000, ncores.permut = NULL, write_xlsx_file = FALSE, write_envir = FALSE, verbose = FALSE, assay = "RNA", min.genes = 10, max.genes = 500, aucMaxRank = NULL, alternative = c("two.sided", "observed.direction"), ucellMaxRank = 1500){
  alternative <- match.arg(alternative)
  if(is.null(ncores.permut)){ncores.permut <- ncores}
  if(is.null(out.filename)){out.filename <- "metabolism_score"}
  valid_methods <- c("VISION","AUCell","UCell","ssGSEA","gsva")
  if(any(tolower(method) == "combined")){
    method <- unique(c(method[tolower(method) != "combined"], "VISION", "AUCell"))
  }
  if(anyNA(match(tolower(method), tolower(valid_methods)))){
    stop("'method' must be \"combined\" or one or several of: ", paste(valid_methods, collapse = ", "), call. = FALSE)
  }
  methods_to_run <- valid_methods[sort(unique(match(tolower(method), tolower(valid_methods))))]
  if("VISION" %in% methods_to_run){
    .need("VISION", "for the VISION scores (remotes::install_github(\"YosefLab/VISION\"))")
  }
  if("UCell" %in% methods_to_run){
    .need("UCell", "for the UCell scores")
  }
  gmtFile <- .resolve_gmt(metabolism.type)
  if(.is_gene_set_list(metabolism.type)){on.exit(unlink(gmtFile), add = TRUE)}
  experiment <- if(.is_experiment(obj)) obj else NULL
  obj <- .as_seurat(obj, assay = assay, with_scores = TRUE)
  .check_seurat(obj)
  message("Gene sets: ", gmtFile)

  countexp <- .get_seurat_counts(obj, assay = assay)
  message("Expression matrix: ", nrow(countexp), " genes, ", ncol(countexp), " cells")
  .warn_if_log(countexp, "sc.compute.activity.score()")

  if(!imputation){
    countexp2 <- countexp
  } else {
    message("Imputation with ALRA...")
    countexp2 <- .impute_alra(countexp)

    if(!is.null(imp.filepath)){
      message("Writing the imputed matrix to ", file.path(imp.filepath,"obj_alra_imputation.umi"))
      .write_table(countexp2, file.path(imp.filepath,"obj_alra_imputation.umi"))
      if(write_xlsx_file){.write_xlsx(countexp2, file.path(imp.filepath,"obj_alra_imputation.xlsx"))}
    }
    if(only.imp == T){
      return(invisible(countexp2))
    }
  }

  gene_sets <- .filter_gmt(gmtFile, rownames(countexp2)[Matrix::rowSums(countexp2 != 0) > 0], min.genes, max.genes)
  on.exit(unlink(gene_sets$file), add = TRUE)
  message(sum(gene_sets$sizes$kept), " of ", nrow(gene_sets$sizes), " gene sets have between ", min.genes,
          " and ", max.genes, " detected genes and are scored.")
  if(any(c("ssGSEA", "gsva") %in% methods_to_run)){
    message("ssGSEA and GSVA scores of single cells follow the number of detected genes per cell; ",
            "check them with score_diagnostics().")
  }

  cell_labels <- as.character(SeuratObject::Idents(obj))
  filename_of <- function(name) if(length(methods_to_run) > 1) paste0(out.filename,"_",name) else out.filename
  for (single_method in methods_to_run){
    name <- tolower(single_method)
    filename <- filename_of(name)
    message("Scores with ", single_method, "...")
    signature_exp <- .timed(.score_cells(single_method, countexp2, ncores, gene_sets$file, aucMaxRank = aucMaxRank,
                                         ucellMaxRank = ucellMaxRank),
                            paste("for", single_method))
    obj <- save_results(obj,signature_exp,out.filepath,out.filename,name,ncores,write_xlsx_file,write_envir)
    sizes <- gene_sets$sizes
    previous <- obj@misc$scMetabCombnR$gene_sets
    if(!is.null(previous) && identical(previous[, colnames(sizes)], sizes)){sizes <- previous}
    sizes[[name]] <- sizes$gene_set %in% rownames(signature_exp)
    if(sum(sizes[[name]]) < sum(sizes$kept)){
      message(single_method, " left out ", sum(sizes$kept) - sum(sizes[[name]]),
              " of these gene sets by its own rules; see metabolism_gene_sets().")
    }
    obj@misc$scMetabCombnR$gene_sets <- sizes
    obj@misc$scMetabCombnR$gene_set_file <- gmtFile

    test <- .timed(.score_test(signature_exp, cell_labels, n_perm = num.permut, cores = ncores.permut),
                   paste("in the test of", single_method))
    tables <- list(effect_size = as.data.frame(test$effect, check.names = FALSE),
                   zscore = as.data.frame(test$z, check.names = FALSE))
    if(num.permut >= 1){
      pvals <- .perm_pvalue(test, alternative)
      tables$pvals <- as.data.frame(pvals, check.names = FALSE)
      tables$padj <- as.data.frame(.adjust_by_column(pvals), check.names = FALSE)
    }
    obj@misc$scMetabCombnR$results[[name]][names(tables)] <- tables
    if(is.null(out.filepath)){next}

    if(num.permut >= 1){
      .write_table(tables$pvals, file.path(out.filepath,paste0(filename,"_pvals.txt")))
      if(write_xlsx_file){.write_xlsx(tables$pvals, file.path(out.filepath,paste0(filename,"_pvals.xlsx")))}
    }
    suffix <- c(effect_size = "_effect_size", zscore = "_zscore", pvals = "_pval_permut", padj = "_padj")
    df_final <- obj@misc$scMetabCombnR$results[[name]]$score_collapsed_cell_type
    for(table_name in names(tables)){
      named <- tables[[table_name]]
      colnames(named) <- paste0(colnames(named), suffix[[table_name]])
      df_final <- cbind(df_final, named[rownames(df_final), , drop = FALSE])
    }
    df_final <- data.frame(Row.names = rownames(df_final), df_final, check.names = FALSE, stringsAsFactors = FALSE)
    df_final <- df_final[order(df_final$Row.names), sort(colnames(df_final)), drop = FALSE]
    rownames(df_final) <- NULL
    .write_table(df_final, file.path(out.filepath,paste0(filename,"_final_table_cell_types_pvals.txt")))
    if(write_xlsx_file){.write_xlsx(df_final, file.path(out.filepath,paste0(filename,"_final_table_cell_types_pvals.xlsx")))}
    if(write_envir){
      .save_environment(environment(), file.path(out.filepath,paste0(filename,"_final_globalenvir_pvals.RData")))
    }
  }
  if(!is.null(experiment)){return(.to_experiment(experiment, obj))}
  return(obj)
}
