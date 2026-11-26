#' Per-cell pathway scores and permutation p-values per cell type
#'
#' Scores every gene set in every cell with VISION, AUCell, ssGSEA or GSVA
#' (as scMetabolism does), averages the scores per cell type, and attaches a
#' permutation p-value to every gene set and cell type.
#'
#' The p-values do not come from the scores. They come from the pathway
#' activity of Xiao et al. (2019), computed on the expression matrix: the
#' weighted mean, over the genes of the set, of the mean expression of each
#' gene in the cell type relative to its average across cell types. The
#' cell-type labels are shuffled `num.permut` times and the p-value is the
#' fraction of shuffles with a more extreme activity, on the side of the
#' observed value. The same test is therefore run whichever scoring method is
#' chosen, and the results differ between methods only through the random
#' shuffles.
#'
#' The expression matrix is the `counts` of the assay, used as it is and kept
#' sparse. To follow Xiao et al. (2019), build the object from the matrix
#' given by [sc.normalize()]. The test is the one of [pathway_activity()]
#' without its gene filters, so it is run once and its p-values are attached
#' to every scoring method.
#'
#' The permutations are drawn from R's random number generator, so
#' `set.seed()` before the call makes the p-values reproducible, whatever the
#' number of cores.
#'
#' @param obj Seurat object whose identities (`Idents()`) are the cell types.
#' @param method `"VISION"`, `"AUCell"`, `"ssGSEA"`, `"gsva"`, or
#'   `"combined"` to run VISION, AUCell and ssGSEA one after the other.
#' @param imputation Impute the matrix with [alra()] before scoring.
#' @param ncores Number of cores for the scores.
#' @param metabolism.type `"KEGG"` (85 metabolic pathways), `"REACTOME"` (82
#'   metabolic pathways) or the path to a `.gmt` file.
#' @param only.imp Stop after the imputation.
#' @param imp.filepath Folder where the imputed matrix is written.
#' @param out.filepath Output folder. Nothing is written if `NULL`.
#' @param out.filename Prefix of the output files; `"metabolism_score"` if
#'   `NULL`. With `method = "combined"` the method name is appended.
#' @param num.permut Number of label permutations.
#' @param ncores.permut Number of cores for the permutations; `ncores` if
#'   `NULL`.
#' @param write_xlsx_file Also write the tables as `.xlsx`.
#' @param write_envir Save the objects of the function to `.RData` files in
#'   `out.filepath`.
#' @param verbose Kept for compatibility and ignored; the log of the
#'   permutations per gene set is no longer written.
#' @param assay Assay with the counts.
#' @return The Seurat object with one assay `METABOLISM_<method>` per scoring
#'   method (gene sets by cells) and, in `obj@misc$scMetabCombnR`, the mean
#'   score per cell type and the p-values of each method. Read them with
#'   [metabolism_scores()] and [metabolism_results()]. If `out.filepath` is
#'   given, the same tables are written there.
#' @references Wu Y, Yang S, Ma J, et al. (2022). Spatiotemporal immune
#'   landscape of colorectal cancer liver metastasis at single-cell level.
#'   Cancer Discov 12:134-153.
#'
#'   Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the tumor
#'   microenvironment at single cell resolution. Nat Commun 10:3763.
#' @export sc.compute.activity.score
sc.compute.activity.score <- function(obj, method = "combined", imputation = F, ncores = 5, metabolism.type = "KEGG", only.imp = F, imp.filepath = NULL, out.filepath = NULL, out.filename = NULL, num.permut = 1000, ncores.permut = NULL, write_xlsx_file = FALSE, write_envir = FALSE, verbose = FALSE, assay = "RNA"){
  if(is.null(ncores.permut)){ncores.permut <- ncores}
  if(is.null(out.filename)){out.filename <- "metabolism_score"}
  valid_methods <- c("combined","VISION","AUCell","ssGSEA","gsva")
  if(is.na(match(tolower(method), tolower(valid_methods)))){
    stop("'method' must be one of: ", paste(valid_methods, collapse = ", "), call. = FALSE)
  }
  method <- valid_methods[match(tolower(method), tolower(valid_methods))]
  methods_to_run <- if(method == "combined") c("VISION","AUCell","ssGSEA") else method
  if("VISION" %in% methods_to_run){
    .need("VISION", "for the VISION scores (remotes::install_github(\"YosefLab/VISION\"))")
  }
  gmtFile <- .resolve_gmt(metabolism.type)
  .check_seurat(obj)
  message("Gene sets: ", gmtFile)

  countexp <- .get_seurat_counts(obj, assay = assay)
  message("Expression matrix: ", nrow(countexp), " genes, ", ncol(countexp), " cells")

  if(!imputation){
    countexp2 <- countexp
  } else {
    .need("rsvd", "for the ALRA imputation")
    message("Imputation with ALRA...")
    result.completed <- alra(as.matrix(countexp))
    countexp2 <- result.completed[[3]]; row.names(countexp2) <- row.names(countexp)

    if(!is.null(imp.filepath)){
      message("Writing the imputed matrix to ", file.path(imp.filepath,"obj_alra_imputation.umi"))
      .write_table(countexp2, file.path(imp.filepath,"obj_alra_imputation.umi"))
      if(write_xlsx_file){.write_xlsx(countexp2, file.path(imp.filepath,"obj_alra_imputation.xlsx"))}
    }
    if(only.imp == T){
      return(invisible(countexp2))
    }
  }

  filename_of <- function(name) if(method == "combined") paste0(out.filename,"_",name) else out.filename
  for (single_method in methods_to_run){
    name <- tolower(single_method)
    message("Scores with ", single_method, "...")
    signature_exp <- .timed(.score_cells(single_method, countexp2, ncores, gmtFile), paste("for", single_method))
    obj <- save_results(obj,signature_exp,out.filepath,filename_of(name),name,ncores,write_xlsx_file,write_envir)
  }
  rm(signature_exp)

  cell_labels <- as.character(SeuratObject::Idents(obj))
  if(length(cell_labels) == 0 || num.permut < 1){return(obj)}
  message("Permutation test: ", num.permut, " permutations of the cell-type labels")
  test <- .timed(.activity_test(countexp2, cell_labels, gmtPathways(gmtFile), n_perm = num.permut,
                                cores = ncores.permut, filtered = FALSE),
                 "in the permutations")
  pvals_all <- .perm_pvalue(test)

  for (name in tolower(methods_to_run)){
    filename <- filename_of(name)
    scored <- rownames(obj@misc$scMetabCombnR$results[[name]]$score_collapsed_cell_type)
    matrix_pvalues <- as.data.frame(pvals_all[match(scored, rownames(pvals_all)), , drop = FALSE],
                                    check.names = FALSE)
    rownames(matrix_pvalues) <- scored
    obj@misc$scMetabCombnR$results[[name]]$pvals <- matrix_pvalues
    if(is.null(out.filepath)){next}

    .write_table(matrix_pvalues, file.path(out.filepath,paste0(filename,"_pvals.txt")))
    if(write_xlsx_file){.write_xlsx(matrix_pvalues, file.path(out.filepath,paste0(filename,"_pvals.xlsx")))}

    pvals_named <- matrix_pvalues
    colnames(pvals_named) <- paste0(colnames(pvals_named),"_pval_permut")
    df_final <- merge(obj@misc$scMetabCombnR$results[[name]]$score_collapsed_cell_type,
                      pvals_named,
                      by = 'row.names', all = TRUE)
    df_final <- df_final[,sort(colnames(df_final))]
    .write_table(df_final, file.path(out.filepath,paste0(filename,"_final_table_cell_types_pvals.txt")))
    if(write_xlsx_file){.write_xlsx(df_final, file.path(out.filepath,paste0(filename,"_final_table_cell_types_pvals.xlsx")))}
    if(write_envir){
      .save_environment(environment(), file.path(out.filepath,paste0(filename,"_final_globalenvir_pvals.RData")))
    }
  }
  return(obj)
}
