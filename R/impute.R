#' Impute the expression matrix with ALRA or scImpute
#'
#' Fills in values for genes that were probably expressed in a cell and not
#' detected. The imputation is a step of its own here, so that the imputed
#' matrix can be looked at, saved and passed on to [sc.normalize()],
#' [pathway_activity()] or [sc.compute.activity.score()].
#'
#' `"ALRA"` (Linderman et al. 2022) is the imputation that scMetabolism offers
#' and the one behind `imputation = TRUE` of [sc.compute.activity.score()].
#' The counts are scaled to 10,000 per cell and log-transformed, approximated
#' by a matrix of low rank, and the values below a threshold of each gene are
#' set back to zero. The result is on that log scale. ALRA draws random
#' numbers, so two runs differ unless `set.seed()` is called before. It needs
#' more than 100 cells and more than 100 genes.
#'
#' `"scImpute"` (Li and Li 2018) is the imputation of the pipeline of Xiao et
#' al. (2019), who ran it on TPM before the normalisation, on the malignant
#' cells with the tumour as group and on the other cells with the cell type
#' as group. For every gene and group it estimates which values are dropouts
#' and replaces only those, from the other cells of the group. The result is
#' on the scale of the input, counts or TPM, rounded to two decimals. scImpute
#' reads and writes files, which are kept in a temporary folder and removed
#' afterwards. It is slow: the 4,054 cells and 23,684 genes of the melanoma
#' data of Xiao et al. took 17 minutes on 12 cores, in two runs. The package
#' is on GitHub only (`remotes::install_github("Vivianstats/scImpute")`).
#'
#' Imputation changes the scores and the activities that are computed
#' afterwards, and none of the data sets on which this package was checked
#' has a known answer that says whether they get better. In the head and
#' neck data of Xiao et al. the numbers of up-regulated gene sets per cell
#' type matched those of the paper only with scImpute before the
#' normalisation; in their melanoma data the normalisation alone came as
#' close.
#'
#' @param obj Seurat object, SingleCellExperiment, or a matrix (dense or
#'   sparse) with genes in rows and cells in columns.
#' @param method `"ALRA"` or `"scImpute"`.
#' @param labels For scImpute: the group of every cell, as the name of a
#'   metadata column of `obj` or a vector with one value per cell. If `NULL`,
#'   the cell types of the object (`Idents()` or `colLabels()`). A matrix
#'   needs the vector.
#' @param type For scImpute: `"count"` or `"TPM"`.
#' @param gene_length For scImpute with `type = "TPM"`: the length of every
#'   gene, in the order of the rows or named by gene.
#' @param drop_thre For scImpute: values with a dropout probability above this
#'   threshold are imputed.
#' @param cores Number of cores for scImpute.
#' @param assay Assay with the counts.
#' @param name Name of the assay in which the imputed matrix is stored.
#' @return For a Seurat object or SingleCellExperiment, the object with the
#'   imputed matrix as an additional assay called `name`; the assay with the
#'   counts is left as it is. Give that name as `assay` to the next function.
#'   For a matrix, the imputed matrix (dense, genes in rows).
#' @references Linderman GC, Zhao J, Roulis M, Bielecki P, Flavell RA, Nadler
#'   B, Kluger Y (2022). Zero-preserving imputation of single-cell RNA-seq
#'   data. Nat Commun 13:192.
#'
#'   Li WV, Li JJ (2018). An accurate and robust imputation method scImpute
#'   for single-cell RNA-seq data. Nat Commun 9:997.
#'
#'   Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the tumor
#'   microenvironment at single cell resolution. Nat Commun 10:3763.
#' @export sc.impute
sc.impute <- function(obj, method = c("ALRA", "scImpute"), labels = NULL, type = c("count", "TPM"),
                      gene_length = NULL, drop_thre = 0.5, cores = 1, assay = "RNA", name = "imputed"){
  method <- match.arg(method)
  type <- match.arg(type)
  is_object <- .is_object(obj)
  if(is_object){
    if(.is_experiment(obj)){
      counts <- .experiment_counts(obj, assay)
      source_assay <- attr(counts, "source_assay")
      attr(counts, "source_assay") <- NULL
    } else {
      counts <- .get_seurat_counts(obj, assay = assay)
      source_assay <- assay
    }
    if(!is.character(name) || length(name) != 1 || !nzchar(name) || identical(name, source_assay)){
      stop("'name' has to be a name other than that of the assay with the counts ('", source_assay, "').",
           call. = FALSE)
    }
  } else {
    counts <- if(is.data.frame(obj)) as.matrix(obj) else obj
  }
  if(is.null(rownames(counts)) || is.null(colnames(counts))){
    stop("The expression matrix needs gene names as row names and cell names as column names.", call. = FALSE)
  }
  .warn_if_log(counts, "sc.impute()")

  if(method == "ALRA"){
    message("Imputation with ALRA...")
    imputed <- .impute_alra(counts)
  } else {
    if(is.null(labels) && is_object){labels <- .cell_labels(obj)}
    labels <- as.character(.cell_variable(obj, labels, "labels"))
    if(type == "TPM"){gene_length <- .gene_lengths(gene_length, rownames(counts))}
    message("Imputation with scImpute: ", ncol(counts), " cells in ", length(unique(labels)), " groups...")
    imputed <- .impute_scimpute(counts, labels, type, if(type == "TPM") gene_length else NULL, drop_thre, cores)
  }
  if(!is_object){return(imputed)}
  .store_imputed(obj, imputed, name)
}

.impute_alra <- function(counts){
  if(any(Matrix::colSums(counts) == 0)){
    stop("ALRA cannot impute cells without counts; remove them first.", call. = FALSE)
  }
  if(min(dim(counts)) <= 100){
    stop("ALRA needs more than 100 cells and more than 100 genes.", call. = FALSE)
  }
  .need("rsvd", "for the ALRA imputation")
  completed <- alra(normalize_data(t(as.matrix(counts))))
  imputed <- t(completed[[3]])
  dimnames(imputed) <- dimnames(counts)
  imputed
}

.gene_lengths <- function(gene_length, genes){
  problem <- "'gene_length' needs one positive number per gene, in the order of the rows or named by gene."
  if(is.null(gene_length) || !is.numeric(gene_length)){stop(problem, call. = FALSE)}
  if(!is.null(names(gene_length))){gene_length <- gene_length[genes]}
  if(length(gene_length) != length(genes) || anyNA(gene_length) || any(gene_length <= 0)){
    stop(problem, call. = FALSE)
  }
  unname(gene_length)
}

.impute_scimpute <- function(counts, labels, type, gene_length, drop_thre, cores){
  .need("scImpute", "for the scImpute imputation (remotes::install_github(\"Vivianstats/scImpute\"))")
  folder <- tempfile("scimpute_")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  input <- as.matrix(counts)
  dimnames(input) <- list(paste0("g", seq_len(nrow(input))), paste0("c", seq_len(ncol(input))))
  saveRDS(input, file.path(folder, "input.rds"))
  out_dir <- file.path(folder, "out", "")
  scImpute::scimpute(count_path = file.path(folder, "input.rds"), infile = "rds", outfile = "rds", type = type,
                     out_dir = out_dir, labeled = TRUE, drop_thre = drop_thre, labels = labels,
                     genelen = gene_length, ncores = .safe_cores(cores))
  imputed <- as.matrix(readRDS(file.path(out_dir, "scimpute_count.rds")))
  if(!identical(dim(imputed), dim(input))){
    stop("scImpute returned ", nrow(imputed), " genes and ", ncol(imputed), " cells for ", nrow(input), " and ",
         ncol(input), ".", call. = FALSE)
  }
  dimnames(imputed) <- dimnames(counts)
  imputed
}

.store_imputed <- function(obj, imputed, name){
  if(.is_experiment(obj)){
    .need("SummarizedExperiment", "to store the imputed matrix in a SingleCellExperiment")
    SummarizedExperiment::assay(obj, name, withDimnames = FALSE) <- imputed
    return(obj)
  }
  obj[[name]] <- SeuratObject::CreateAssayObject(counts = .as_sparse(imputed),
                                                 key = paste0(tolower(gsub("[^[:alnum:]]", "", name)), "_"))
  obj
}
