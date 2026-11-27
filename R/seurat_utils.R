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

.is_experiment <- function(obj){
  inherits(obj, "SummarizedExperiment")
}

.is_object <- function(obj){
  inherits(obj, "Seurat") || .is_experiment(obj)
}

.get_info <- function(obj){
  if(.is_experiment(obj)) obj@metadata$scMetabCombnR else obj@misc$scMetabCombnR
}

.set_info <- function(obj, info){
  if(.is_experiment(obj)){
    obj@metadata$scMetabCombnR <- info
  } else {
    obj@misc$scMetabCombnR <- info
  }
  obj
}

.cell_metadata <- function(obj){
  if(.is_experiment(obj)){
    .need("SummarizedExperiment", "to read a SingleCellExperiment")
    metadata <- as.data.frame(SummarizedExperiment::colData(obj))
    rownames(metadata) <- colnames(obj)
    return(metadata)
  }
  obj@meta.data
}

.cell_labels <- function(obj){
  if(.is_experiment(obj)){
    labels <- .cell_metadata(obj)[["label"]]
    return(if(is.null(labels)) rep("all_cells", ncol(obj)) else as.character(labels))
  }
  as.character(SeuratObject::Idents(obj))
}

.experiment_counts <- function(obj, assay = "RNA"){
  .need("SummarizedExperiment", "to read a SingleCellExperiment")
  available <- SummarizedExperiment::assayNames(obj)
  if(length(available) == 0){stop("The SingleCellExperiment has no assays.", call. = FALSE)}
  source_assay <- if(assay %in% available) assay else if("counts" %in% available) "counts" else available[1]
  counts <- SummarizedExperiment::assay(obj, source_assay)
  if(!inherits(counts, "dgCMatrix")){counts <- .as_sparse(as.matrix(counts))}
  if(is.null(rownames(counts)) || is.null(colnames(counts))){
    stop("The SingleCellExperiment needs gene names as row names and cell names as column names.", call. = FALSE)
  }
  attr(counts, "source_assay") <- source_assay
  counts
}

.object_counts <- function(obj, assay = "RNA"){
  if(.is_experiment(obj)){
    counts <- .experiment_counts(obj, assay)
    attr(counts, "source_assay") <- NULL
    return(counts)
  }
  .get_seurat_counts(obj, assay = assay)
}

.as_seurat <- function(obj, assay = "RNA", with_scores = FALSE){
  if(!.is_experiment(obj)){return(obj)}
  counts <- .experiment_counts(obj, assay)
  source_assay <- attr(counts, "source_assay")
  attr(counts, "source_assay") <- NULL
  metadata <- .cell_metadata(obj)
  labels <- metadata[["label"]]
  message("SingleCellExperiment: assay '", source_assay, "', ", ncol(counts), " cells",
          if(is.null(labels)) "; no colLabels(), so all cells are one cell type" else "; colLabels() as cell types")
  if(ncol(metadata) == 0){
    seurat <- SeuratObject::CreateSeuratObject(counts = counts, assay = assay)
  } else {
    seurat <- SeuratObject::CreateSeuratObject(counts = counts, assay = assay, meta.data = metadata)
  }
  SeuratObject::Idents(seurat) <- .cell_labels(obj)
  info <- if(with_scores) .get_info(obj) else NULL
  for(name in names(info$results)){
    seurat <- .store_scores(seurat, .stored_scores(obj, info$results[[name]]), name)
    tables <- info$results[[name]][setdiff(names(info$results[[name]]), c("assay", "features"))]
    seurat@misc$scMetabCombnR$results[[name]][names(tables)] <- tables
  }
  for(element in intersect(c("gene_sets", "gene_set_file", "last"), names(info))){
    seurat@misc$scMetabCombnR[[element]] <- info[[element]]
  }
  seurat
}

.to_experiment <- function(experiment, seurat){
  .need("SingleCellExperiment", "to store the scores in a SingleCellExperiment")
  if(!inherits(experiment, "SingleCellExperiment")){
    experiment <- methods::as(experiment, "SingleCellExperiment")
  }
  info <- seurat@misc$scMetabCombnR
  for(name in names(info$results)){
    scores <- metabolism_scores(seurat, name)
    SingleCellExperiment::altExp(experiment, info$results[[name]]$assay) <-
      SummarizedExperiment::SummarizedExperiment(assays = list(scores = scores))
    info$results[[name]]$features <- stats::setNames(rownames(scores), rownames(scores))
  }
  .set_info(experiment, info)
}

.stored_scores <- function(obj, entry){
  if(.is_experiment(obj)){
    .need("SingleCellExperiment", "to read the scores of a SingleCellExperiment")
    scores <- as.matrix(SummarizedExperiment::assay(SingleCellExperiment::altExp(obj, entry$assay), "scores"))
    colnames(scores) <- colnames(obj)
  } else {
    scores <- as.matrix(.get_assay_data(obj[[entry$assay]]))
  }
  rownames(scores) <- unname(entry$features[rownames(scores)])
  scores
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
    stop("The score matrix has ", ncol(scores), " cells and the object ", ncol(obj), ".", call. = FALSE)
  }
  if(setequal(colnames(scores), colnames(obj))){
    return(scores[, colnames(obj), drop = FALSE])
  }
  message("The cell names of the scores differ from those of the object; the cells are matched by position.")
  colnames(scores) <- colnames(obj)
  scores
}

.store_scores <- function(obj, scores, name){
  scores <- .align_scores(obj, scores)
  assay_name <- .score_assay_name(name)
  if(.is_experiment(obj)){
    .need("SingleCellExperiment", "to store the scores in a SingleCellExperiment")
    if(!inherits(obj, "SingleCellExperiment")){obj <- methods::as(obj, "SingleCellExperiment")}
    features <- rownames(scores)
    SingleCellExperiment::altExp(obj, assay_name) <-
      SummarizedExperiment::SummarizedExperiment(assays = list(scores = scores))
  } else {
    features <- make.unique(gsub("[_|]", "-", rownames(scores)))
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
  }
  info <- .get_info(obj)
  if(is.null(info)){info <- list(results = list())}
  info$results[[name]] <- list(assay = assay_name, features = setNames(rownames(scores), features))
  info$last <- name
  .set_info(obj, info)
}

.pick_method <- function(obj, method = NULL){
  info <- .get_info(obj)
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

#' Scores and tables stored in the object
#'
#' [sc.compute.activity.score()] stores the scores of each method as an assay
#' named `METABOLISM_<method>` and the tables per cell type in
#' `obj@misc$scMetabCombnR`. Seurat does not allow underscores in feature
#' names, so the gene sets are renamed inside the assay; these functions give
#' the scores and tables back with the names of the GMT file. In a
#' SingleCellExperiment the scores of each method are an alternative
#' experiment of that name and the tables are in
#' `metadata(obj)$scMetabCombnR`; the functions work on both kinds of object.
#'
#' @param obj Seurat object or SingleCellExperiment returned by
#'   [sc.compute.activity.score()].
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
  .stored_scores(obj, .get_info(obj)$results[[method]])
}

#' @rdname metabolism_scores
#' @export
metabolism_results <- function(obj, method = NULL){
  method <- .pick_method(obj, method)
  entry <- .get_info(obj)$results[[method]]
  entry[setdiff(names(entry), c("assay", "features"))]
}

#' @rdname metabolism_scores
#' @export
metabolism_methods <- function(obj){
  names(.get_info(obj)$results)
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
  .get_info(obj)$gene_sets
}

.cell_variable <- function(obj, value, what, allow_null = FALSE){
  if(is.null(value)){
    if(allow_null){return(NULL)}
    stop("'", what, "' is missing.", call. = FALSE)
  }
  n_cells <- ncol(obj)
  if(.is_object(obj) && is.character(value) && length(value) == 1 && n_cells != 1){
    metadata <- .cell_metadata(obj)
    if(!value %in% colnames(metadata)){
      stop("'", value, "' (", what, ") is not a column of the metadata of the object.", call. = FALSE)
    }
    value <- metadata[[value]]
  }
  if(length(value) != n_cells){
    stop("'", what, "' needs one value per cell or the name of a metadata column.", call. = FALSE)
  }
  if(anyNA(value)){stop("'", what, "' has missing values.", call. = FALSE)}
  value
}
