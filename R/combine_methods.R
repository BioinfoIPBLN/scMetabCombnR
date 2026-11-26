#' Put the scoring methods side by side
#'
#' One row per gene set and cell type, with the mean score, effect size,
#' p-value and adjusted p-value of every scoring method stored in the object,
#' and three summaries: the number of methods, the number of methods with an
#' adjusted p-value below `alpha`, and whether all methods agree on the
#' direction of the difference to the other cells.
#'
#' Nothing is filtered. Agreement between methods is not a test: the methods
#' score the same counts, and no study has shown that a gene set found by two
#' of three methods is more often right than one found by a single method.
#' `same_direction` and the effect sizes show how far the result depends on
#' the choice of method.
#'
#' @param obj Seurat object with the scores of at least one method, see
#'   [sc.compute.activity.score()].
#' @param methods Methods to include; all those stored if `NULL`.
#' @param alpha Threshold on the adjusted p-value.
#' @return A data frame with the columns `gene_set`, `cell_type`,
#'   `mean_<method>`, `effect_size_<method>`, `zscore_<method>`,
#'   `pval_<method>` and `padj_<method>` for every method, `n_methods`, `n_significant`,
#'   `same_direction` and `median_effect_size`.
#' @export
combine_methods <- function(obj, methods = NULL, alpha = 0.05){
  available <- metabolism_methods(obj)
  if(is.null(methods)){methods <- available}
  methods <- vapply(methods, function(m) .pick_method(obj, m), character(1), USE.NAMES = FALSE)
  tables <- lapply(methods, function(m) metabolism_results(obj, m))
  names(tables) <- methods
  gene_sets <- unique(unlist(lapply(tables, function(x) rownames(x$score_collapsed_cell_type))))
  cell_types <- unique(unlist(lapply(tables, function(x) colnames(x$score_collapsed_cell_type))))
  out <- data.frame(gene_set = rep(gene_sets, length(cell_types)),
                    cell_type = rep(cell_types, each = length(gene_sets)), stringsAsFactors = FALSE)
  pick <- function(table){
    if(is.null(table)){return(rep(NA_real_, nrow(out)))}
    table <- as.matrix(table)
    full <- matrix(NA_real_, length(gene_sets), length(cell_types), dimnames = list(gene_sets, cell_types))
    full[rownames(table), colnames(table)] <- table
    as.vector(full)
  }
  parts <- c(mean = "score_collapsed_cell_type", effect_size = "effect_size", zscore = "zscore", pval = "pvals", padj = "padj")
  for(m in methods){
    for(part in names(parts)){
      out[[paste0(part, "_", m)]] <- pick(tables[[m]][[parts[[part]]]])
    }
  }
  effects <- as.matrix(out[, paste0("effect_size_", methods), drop = FALSE])
  adjusted <- as.matrix(out[, paste0("padj_", methods), drop = FALSE])
  out$n_methods <- rowSums(!is.na(effects))
  out$n_significant <- rowSums(adjusted < alpha, na.rm = TRUE)
  out$same_direction <- out$n_methods > 0 &
    (rowSums(effects > 0, na.rm = TRUE) == out$n_methods | rowSums(effects < 0, na.rm = TRUE) == out$n_methods)
  out$median_effect_size <- apply(effects, 1, function(x) if(all(is.na(x))) NA_real_ else median(x, na.rm = TRUE))
  out
}
