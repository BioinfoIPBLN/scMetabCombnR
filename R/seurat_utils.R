.get_seurat_counts <- function(obj, assay = "RNA") {
  assay_obj <- obj[[assay]]

  if (is.null(assay_obj)) {
    stop(sprintf("Assay '%s' was not found in the Seurat object.", assay), call. = FALSE)
  }

  # Seurat v5 stores expression matrices in layers.  A merged or integrated
  # object can have several counts layers (for example, counts.sample1 and
  # counts.sample2), which GetAssayData() cannot read as a single matrix.
  if (inherits(assay_obj, "Assay5")) {
    layers <- getExportedValue("SeuratObject", "Layers")(
      assay_obj,
      search = "^counts($|\\.)"
    )

    if (length(layers) == 0L) {
      stop(sprintf("Assay '%s' does not contain a counts layer.", assay), call. = FALSE)
    }

    if (length(layers) > 1L) {
      assay_obj <- getExportedValue("SeuratObject", "JoinLayers")(
        assay_obj,
        layers = "counts",
        new = "counts"
      )
      layer <- "counts"
    } else {
      layer <- layers[[1L]]
    }

    return(getExportedValue("SeuratObject", "LayerData")(
      assay_obj,
      layer = layer
    ))
  }

  # A Seurat v5 installation can still contain a v3-style Assay, but recent
  # SeuratObject releases have made the old slot argument defunct.
  seurat_object_namespace <- asNamespace("SeuratObject")
  if (exists("LayerData", envir = seurat_object_namespace, inherits = FALSE)) {
    return(getExportedValue("SeuratObject", "LayerData")(
      assay_obj,
      layer = "counts"
    ))
  }

  # SeuratObject v4 does not provide LayerData(), so use its slot API.
  Seurat::GetAssayData(obj, assay = assay, slot = "counts")
}

.is_gene_set_list <- function(x){
  is.list(x) && !is.data.frame(x)
}

.as_seurat <- function(obj, assay = "RNA"){
  if(!inherits(obj, "SummarizedExperiment")){return(obj)}
  .need("SummarizedExperiment", "to read a SingleCellExperiment")
  available <- SummarizedExperiment::assayNames(obj)
  if(length(available) == 0){stop("The SingleCellExperiment has no assays.", call. = FALSE)}
  source_assay <- if(assay %in% available) assay else if("counts" %in% available) "counts" else available[1]
  counts <- SummarizedExperiment::assay(obj, source_assay)
  if(!inherits(counts, "dgCMatrix")){counts <- .as_sparse(as.matrix(counts))}
  if(is.null(rownames(counts)) || is.null(colnames(counts))){
    stop("The SingleCellExperiment needs gene names as row names and cell names as column names.", call. = FALSE)
  }
  metadata <- as.data.frame(SummarizedExperiment::colData(obj))
  rownames(metadata) <- colnames(counts)
  labels <- metadata[["label"]]
  message("SingleCellExperiment: assay '", source_assay, "', ", ncol(counts), " cells",
          if(is.null(labels)) "; no colLabels(), so all cells are one cell type" else "; colLabels() as cell types")
  if(ncol(metadata) == 0){
    seurat <- SeuratObject::CreateSeuratObject(counts = counts, assay = assay)
  } else {
    seurat <- SeuratObject::CreateSeuratObject(counts = counts, assay = assay, meta.data = metadata)
  }
  SeuratObject::Idents(seurat) <- if(is.null(labels)) rep("all_cells", ncol(counts)) else as.character(labels)
  seurat
}

.get_assay_data <- function(assay_obj){
  seurat_object_namespace <- asNamespace("SeuratObject")
  if(exists("LayerData", envir = seurat_object_namespace, inherits = FALSE)){
    return(getExportedValue("SeuratObject", "LayerData")(assay_obj, layer = "data"))
  }
  SeuratObject::GetAssayData(assay_obj, slot = "data")
}

.score_assay_name <- function(name){
  paste0("METABOLISM_", name)
}

.align_scores <- function(obj, scores){
  scores <- as.matrix(scores)
  if(identical(colnames(scores), colnames(obj))){return(scores)}
  if(ncol(scores) != ncol(obj)){
    stop("The score matrix has ", ncol(scores), " cells and the Seurat object ", ncol(obj), ".", call. = FALSE)
  }
  if(setequal(colnames(scores), colnames(obj))){
    return(scores[, colnames(obj), drop = FALSE])
  }
  message("The cell names of the scores differ from those of the Seurat object; the cells are matched by position.")
  colnames(scores) <- colnames(obj)
  scores
}

.store_scores <- function(obj, scores, name){
  scores <- .align_scores(obj, scores)
  features <- make.unique(gsub("[_|]", "-", rownames(scores)))
  assay_name <- .score_assay_name(name)
  stored <- scores
  rownames(stored) <- features
  withCallingHandlers(
    obj[[assay_name]] <- SeuratObject::CreateAssayObject(
      data = stored,
      key = paste0(tolower(gsub("[^[:alnum:]]", "", assay_name)), "_")
    ),
    warning = function(w){
      if(grepl("counts isn't present|No layers found", conditionMessage(w))){invokeRestart("muffleWarning")}
    }
  )
  info <- obj@misc$scMetabCombnR
  if(is.null(info)){info <- list(results = list())}
  info$results[[name]] <- list(assay = assay_name, features = setNames(rownames(scores), features))
  info$last <- name
  obj@misc$scMetabCombnR <- info
  obj
}

.pick_method <- function(obj, method = NULL){
  info <- obj@misc$scMetabCombnR
  if(is.null(info) || length(info$results) == 0){
    stop("This object has no scores of scMetabCombnR; run sc.compute.activity.score() first.", call. = FALSE)
  }
  if(is.null(method)){return(info$last)}
  hit <- match(tolower(method), tolower(names(info$results)))
  if(is.na(hit)){
    stop("No scores for method '", method, "'. Available: ", paste(names(info$results), collapse = ", "), call. = FALSE)
  }
  names(info$results)[hit]
}

#' Scores and tables stored in the Seurat object
#'
#' [sc.compute.activity.score()] stores the scores of each method as an assay
#' named `METABOLISM_<method>` and the tables per cell type in
#' `obj@misc$scMetabCombnR`. Seurat does not allow underscores in feature
#' names, so the gene sets are renamed inside the assay; these functions give
#' the scores and tables back with the names of the GMT file.
#'
#' @param obj Seurat object returned by [sc.compute.activity.score()].
#' @param method Scoring method, without regard to case. If `NULL`, the last
#'   method that was run.
#' @return `metabolism_scores()` gives a matrix with gene sets in rows and
#'   cells in columns. `metabolism_results()` gives a list of tables with gene
#'   sets in rows and cell types in columns: `score_collapsed_cell_type` (mean
#'   score), `effect_size` (difference to the other cells in pooled standard
#'   deviations), `zscore` (distance from the mean expected under shuffled
#'   labels), `pvals` (permutation p-values) and `padj` (adjusted within each
#'   cell type). `metabolism_methods()` gives the names of the stored
#'   methods. `metabolism_gene_sets()` gives a data frame with every gene set
#'   of the GMT file, its number of genes, the number detected in the data,
#'   whether it passed the size filter (`kept`) and, in one column per
#'   method, whether that method scored it.
#' @export
metabolism_scores <- function(obj, method = NULL){
  method <- .pick_method(obj, method)
  entry <- obj@misc$scMetabCombnR$results[[method]]
  scores <- as.matrix(.get_assay_data(obj[[entry$assay]]))
  rownames(scores) <- unname(entry$features[rownames(scores)])
  scores
}

#' @rdname metabolism_scores
#' @export
metabolism_results <- function(obj, method = NULL){
  method <- .pick_method(obj, method)
  entry <- obj@misc$scMetabCombnR$results[[method]]
  entry[setdiff(names(entry), c("assay", "features"))]
}

#' @rdname metabolism_scores
#' @export
metabolism_methods <- function(obj){
  names(obj@misc$scMetabCombnR$results)
}

.check_seurat <- function(obj){
  problem <- tryCatch({methods::validObject(obj); NULL}, error = function(e) conditionMessage(e))
  if(!is.null(problem)){
    stop("The Seurat object is not valid, so the scores cannot be stored in it:\n", problem,
         "\nA common cause is metadata whose row names are not the cell names; ",
         "that is fixed with rownames(obj@meta.data) <- colnames(obj).", call. = FALSE)
  }
  invisible(obj)
}

#' @rdname metabolism_scores
#' @export
metabolism_gene_sets <- function(obj){
  .pick_method(obj)
  obj@misc$scMetabCombnR$gene_sets
}

.cell_variable <- function(obj, value, what, allow_null = FALSE){
  if(is.null(value)){
    if(allow_null){return(NULL)}
    stop("'", what, "' is missing.", call. = FALSE)
  }
  n_cells <- ncol(obj)
  if(inherits(obj, "Seurat") && is.character(value) && length(value) == 1 && n_cells != 1){
    if(!value %in% colnames(obj@meta.data)){
      stop("'", value, "' (", what, ") is not a column of the metadata of the object.", call. = FALSE)
    }
    value <- obj@meta.data[[value]]
  }
  if(length(value) != n_cells){
    stop("'", what, "' needs one value per cell or the name of a metadata column.", call. = FALSE)
  }
  if(anyNA(value)){stop("'", what, "' has missing values.", call. = FALSE)}
  value
}
