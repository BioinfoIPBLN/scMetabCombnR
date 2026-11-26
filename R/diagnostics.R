#' Do the scores follow the number of detected genes?
#'
#' Correlates the score of every gene set with the number of genes detected in
#' each cell (Spearman), over all cells and within each cell type. A score
#' that follows the number of detected genes measures how deeply a cell was
#' sequenced or how much RNA it holds, and differences between groups of
#' cells then reflect that and not the gene set. Noureen et al. (2022) show
#' it for ssGSEA and GSVA scores of single cells.
#'
#' @param obj Seurat object returned by [sc.compute.activity.score()].
#' @param method Scoring method; the last one that was run if `NULL`.
#' @param cell_type Name of a metadata column or a vector with one value per
#'   cell; the identities of the object if `NULL`.
#' @param assay Assay with the counts from which the detected genes are
#'   counted.
#' @param min_cells Smallest number of cells of a cell type for its
#'   correlation to be computed.
#' @return A data frame with one row per gene set: `cor_detected` (all
#'   cells), `cor_detected_within` (median of the correlations within cell
#'   types) and `n_detected` (genes of the set detected in the data). The
#'   attribute `"detected_genes"` holds the number of detected genes of every
#'   cell.
#' @references Noureen N, Ye Z, Chen Y, Wang X, Zheng S (2022).
#'   Signature-scoring methods developed for bulk samples are not adequate for
#'   cancer single-cell RNA sequencing data. eLife 11:e71994.
#' @export
score_diagnostics <- function(obj, method = NULL, cell_type = NULL, assay = "RNA", min_cells = 20){
  input <- .scores_and_labels(obj, method, cell_type)
  scores <- input$scores
  detected <- Matrix::colSums(.get_seurat_counts(obj, assay = assay) > 0)
  correlate <- function(cells){
    ranked <- t(apply(scores[, cells, drop = FALSE], 1, rank))
    suppressWarnings(as.vector(stats::cor(t(ranked), rank(detected[cells]))))
  }
  overall <- correlate(seq_len(ncol(scores)))
  sizes <- table(input$cell_type)
  within <- vapply(names(sizes)[sizes >= min_cells], function(type) correlate(which(input$cell_type == type)),
                   numeric(nrow(scores)))
  within_median <- if(length(within) > 0){
    apply(matrix(within, nrow = nrow(scores)), 1, function(x) if(all(is.na(x))) NA_real_ else median(x, na.rm = TRUE))
  } else {
    rep(NA_real_, nrow(scores))
  }
  out <- data.frame(gene_set = rownames(scores), cor_detected = overall, cor_detected_within = within_median,
                    stringsAsFactors = FALSE)
  sets <- obj@misc$scMetabCombnR$gene_sets
  out$n_detected <- if(is.null(sets)) NA_real_ else sets$n_detected[match(out$gene_set, sets$gene_set)]
  attr(out, "detected_genes") <- detected
  out
}

#' Gene sets with the largest differences between cell types
#'
#' Ranks the gene sets by their effect size (see
#' [sc.compute.activity.score()]). Scores of different gene sets are not on a
#' common scale, so the size of a score, or its sum over cells, does not say
#' which gene sets matter; the difference between groups of cells in standard
#' deviations does.
#'
#' @param obj Seurat object returned by [sc.compute.activity.score()].
#' @param n Number of gene sets.
#' @param cell_type Rank by the effect size in this cell type. If `NULL`, by
#'   the largest absolute effect size over all cell types.
#' @param method Scoring method; the last one that was run if `NULL`.
#' @return A character vector with the names of the gene sets, largest effect
#'   first.
#' @export
top_gene_sets <- function(obj, n = 20, cell_type = NULL, method = NULL){
  effect <- as.matrix(metabolism_results(obj, method)$effect_size)
  if(is.null(cell_type)){
    value <- apply(abs(effect), 1, function(x) if(all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
  } else {
    if(!cell_type %in% colnames(effect)){
      stop("'", cell_type, "' is not a cell type of the results.", call. = FALSE)
    }
    value <- abs(effect[, cell_type])
  }
  value <- sort(value, decreasing = TRUE, na.last = NA)
  names(value)[seq_len(min(n, length(value)))]
}
