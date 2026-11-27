#' Compare two conditions on the summed counts of each sample
#'
#' A second test with samples as the unit, next to [condition_contrast()].
#' Within each cell type the counts of the cells of a sample are summed, and
#' every gene set is tested on those sums with the rotation test `fry()` of
#' limma: are the genes of the set, taken together, higher or lower in one
#' condition? The test works on the genes themselves, so it does not go
#' through a score per cell.
#'
#' For each cell type, the samples with at least `min_cells` cells are used.
#' The sums are filtered with `edgeR::filterByExpr()`, normalised with TMM
#' factors and transformed with `limma::voom()`. Gene sets with fewer than
#' `min.genes` or more than `max.genes` genes left after the filter are not
#' tested. `fry()` gives two p-values: a directional one, small when the
#' genes of the set move the same way, and a mixed one, small when genes of
#' the set change in either direction. Both are adjusted over the gene sets
#' within each cell type (Benjamini-Hochberg).
#'
#' In comparisons without any difference (the control samples of the data of
#' the vignette, split four against four in every possible way) the
#' directional p-value was below 0.05 in 5.6% of the tests and the mixed one
#' in 9.0%, so the mixed p-value is best read as a screen.
#'
#' @param obj Seurat object or SingleCellExperiment with raw counts, or a
#'   count matrix (dense or sparse) with genes in rows and cells in columns.
#' @param gmtFile Gene sets: the path to a GMT file, a keyword of
#'   [bundled_gene_sets()] or a named list with one character vector of gene
#'   symbols per gene set.
#' @param condition Condition of every cell: a vector, or the name of a
#'   metadata column of the object. It needs exactly two levels.
#' @param sample Sample of every cell, given like `condition`. Every sample
#'   belongs to one condition.
#' @param cell_type Cell type of every cell, given like `condition`. If
#'   `NULL`, the identities of the Seurat object or the `colLabels()` of the
#'   SingleCellExperiment. Needed with a count matrix.
#' @param block Optional blocking factor of a paired design, for example the
#'   donor, given like `condition`.
#' @param reference Level of `condition` that the other one is compared with;
#'   the first level if `NULL`.
#' @param min_cells Smallest number of cells of a cell type in a sample for
#'   the sample to be used for that cell type.
#' @param min.genes,max.genes Smallest and largest number of genes of a gene
#'   set, after the expression filter, for it to be tested.
#' @param assay Assay with the counts, if `obj` is a Seurat object.
#' @return A data frame with one row per cell type and gene set, ordered by
#'   p-value within the cell type: `n_genes` (genes of the set that were
#'   tested), `direction` (`"up"` or `"down"`: the genes of the set are higher
#'   or lower in the other condition than in the reference), `mean_logFC`
#'   (mean log2 fold change of the genes of the set), `p_value` and `padj`
#'   (directional test), `p_value_mixed` and `padj_mixed`, and the number of
#'   samples per condition. The attribute `"skipped"` lists the cell types
#'   that could not be tested, with the reason.
#' @references Wu D, Lim E, Vaillant F, Asselin-Labat ML, Visvader JE, Smyth
#'   GK (2010). ROAST: rotation gene set tests for complex microarray
#'   experiments. Bioinformatics 26:2176-2182.
#'
#'   Law CW, Chen Y, Shi W, Smyth GK (2014). voom: precision weights unlock
#'   linear model analysis tools for RNA-seq read counts. Genome Biol 15:R29.
#' @export
pseudobulk_contrast <- function(obj, gmtFile, condition, sample, cell_type = NULL, block = NULL, reference = NULL,
                                min_cells = 20, min.genes = 10, max.genes = 500, assay = "RNA"){
  gene_set_input <- gmtFile
  gmtFile <- .resolve_gmt(gmtFile)
  if(.is_gene_set_list(gene_set_input)){on.exit(unlink(gmtFile), add = TRUE)}
  gene_sets <- gmtPathways(gmtFile)
  if(anyDuplicated(names(gene_sets))){stop("The gene sets need unique names.", call. = FALSE)}

  if(.is_object(obj)){
    counts <- .object_counts(obj, assay = assay)
    cell_type <- if(is.null(cell_type)) .cell_labels(obj) else as.character(.cell_variable(obj, cell_type, "cell_type"))
  } else {
    if(is.data.frame(obj)){obj <- as.matrix(obj)}
    counts <- obj
    if(is.null(cell_type) || length(cell_type) != ncol(counts)){
      stop("With a count matrix, 'cell_type' needs one value per cell.", call. = FALSE)
    }
    cell_type <- as.character(cell_type)
  }
  counts <- .as_sparse(counts)
  if(is.null(rownames(counts))){stop("The count matrix needs gene names as row names.", call. = FALSE)}
  if(anyNA(counts@x) || any(counts@x < 0) || any(counts@x != round(counts@x))){
    stop("pseudobulk_contrast() needs raw counts: whole numbers that are not negative.", call. = FALSE)
  }
  design_input <- .contrast_input(obj, condition, sample, block, reference)
  condition <- design_input$condition
  sample <- design_input$sample
  block <- design_input$block
  levels_condition <- levels(condition)

  combination <- paste(sample, cell_type, sep = "\r")
  keys <- unique(combination)
  codes <- match(combination, keys)
  first <- match(keys, combination)
  info <- data.frame(sample = sample[first], cell_type = cell_type[first], n_cells = tabulate(codes, length(keys)),
                     condition = condition[first], stringsAsFactors = FALSE)
  if(!is.null(block)){info$block <- block[first]}
  sums <- .group_sums(counts, codes, length(keys))
  rownames(sums) <- rownames(counts)

  tables <- list()
  skipped <- character()
  for(type in unique(cell_type)){
    use <- which(info$cell_type == type & info$n_cells >= min_cells)
    n_per_condition <- table(factor(info$condition[use], levels = levels_condition))
    if(any(n_per_condition < 2)){
      skipped[type] <- paste0("fewer than 2 samples with ", min_cells, " cells in a condition (",
                              paste(levels_condition, n_per_condition, collapse = ", "), ")")
      next
    }
    design_data <- data.frame(condition = factor(info$condition[use], levels = levels_condition))
    if(is.null(block)){
      design <- stats::model.matrix(~ condition, design_data)
    } else {
      design_data$block <- factor(info$block[use])
      design <- stats::model.matrix(~ block + condition, design_data)
    }
    if(nrow(design) - qr(design)$rank < 1 || qr(design)$rank < ncol(design)){
      skipped[type] <- "no residual degrees of freedom or a design that cannot be estimated"
      next
    }
    summed <- edgeR::DGEList(counts = sums[, use, drop = FALSE])
    expressed <- edgeR::filterByExpr(summed, design = design)
    if(sum(expressed) < 2){
      skipped[type] <- "fewer than 2 genes pass the expression filter"
      next
    }
    summed <- edgeR::calcNormFactors(summed[expressed, , keep.lib.sizes = FALSE])
    transformed <- limma::voom(summed, design)
    index <- limma::ids2indices(gene_sets, rownames(transformed), remove.empty = TRUE)
    index <- index[lengths(index) >= min.genes & lengths(index) <= max.genes]
    if(length(index) == 0){
      skipped[type] <- paste0("no gene set has between ", min.genes, " and ", max.genes, " genes after the expression filter")
      next
    }
    coefficient <- ncol(design)
    tested <- limma::fry(transformed, index = index, design = design, contrast = coefficient, sort = "none")
    log_fold_change <- limma::lmFit(transformed, design)$coefficients[, coefficient]
    is_reference <- design_data$condition == levels_condition[1]
    table <- data.frame(cell_type = type, gene_set = rownames(tested), n_genes = as.integer(tested$NGenes),
                        direction = tolower(as.character(tested$Direction)),
                        mean_logFC = vapply(index[rownames(tested)], function(i) mean(log_fold_change[i]), numeric(1)),
                        p_value = tested$PValue, padj = stats::p.adjust(tested$PValue, method = "BH"),
                        p_value_mixed = tested$PValue.Mixed,
                        padj_mixed = stats::p.adjust(tested$PValue.Mixed, method = "BH"),
                        n_reference = sum(is_reference), n_other = sum(!is_reference),
                        stringsAsFactors = FALSE, row.names = NULL)
    table <- table[order(table$p_value), , drop = FALSE]
    colnames(table) <- sub("_reference$", paste0("_", levels_condition[1]), colnames(table))
    colnames(table) <- sub("_other$", paste0("_", levels_condition[2]), colnames(table))
    tables[[type]] <- table
  }
  if(length(skipped) > 0){
    message(length(skipped), " cell types were not tested: ", paste(names(skipped), collapse = ", "))
  }
  out <- if(length(tables) > 0) do.call(rbind, unname(tables)) else data.frame()
  rownames(out) <- NULL
  attr(out, "skipped") <- skipped
  attr(out, "comparison") <- paste(levels_condition[2], "minus", levels_condition[1])
  out
}
