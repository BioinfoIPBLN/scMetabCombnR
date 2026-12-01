.scores_and_labels <- function(obj, method, cell_type){
  if(.is_object(obj)){
    scores <- metabolism_scores(obj, method)
    if(is.null(cell_type)){
      cell_type <- .cell_labels(obj)
    } else {
      cell_type <- as.character(.cell_variable(obj, cell_type, "cell_type"))
    }
  } else {
    scores <- as.matrix(obj)
    if(is.null(cell_type) || length(cell_type) != ncol(scores)){
      stop("With a score matrix, 'cell_type' needs one value per cell.", call. = FALSE)
    }
    cell_type <- as.character(cell_type)
  }
  list(scores = scores, cell_type = cell_type)
}

.contrast_input <- function(obj, condition, sample, block, reference){
  condition <- .cell_variable(obj, condition, "condition")
  sample <- as.character(.cell_variable(obj, sample, "sample"))
  block <- .cell_variable(obj, block, "block", allow_null = TRUE)

  condition <- droplevels(as.factor(condition))
  if(nlevels(condition) != 2){
    stop("'condition' needs exactly two levels; it has: ", paste(levels(condition), collapse = ", "), call. = FALSE)
  }
  if(!is.null(reference)){
    if(!reference %in% levels(condition)){stop("'reference' is not a level of 'condition'.", call. = FALSE)}
    condition <- stats::relevel(condition, ref = as.character(reference))
  }
  per_sample <- tapply(as.character(condition), sample, function(x) length(unique(x)))
  if(any(per_sample > 1)){
    stop("Every sample has to belong to one condition; these do not: ",
         paste(utils::head(names(per_sample)[per_sample > 1], 5), collapse = ", "),
         ". For a paired design, give the donor as 'block' and a 'sample' unique to each donor and condition.",
         call. = FALSE)
  }
  if(!is.null(block)){
    block <- as.character(block)
    per_sample <- tapply(block, sample, function(x) length(unique(x)))
    if(any(per_sample > 1)){stop("Every sample has to belong to one block.", call. = FALSE)}
  }
  list(condition = condition, sample = sample, block = block)
}

.sample_means <- function(scores, sample, cell_type){
  combination <- paste(sample, cell_type, sep = "\r")
  keys <- unique(combination)
  codes <- match(combination, keys)
  sums <- t(rowsum(t(scores), codes, reorder = TRUE))
  size <- tabulate(codes, length(keys))
  first <- match(keys, combination)
  list(means = sums / rep(size, each = nrow(scores)), sums = sums, codes = codes,
       info = data.frame(sample = sample[first], cell_type = cell_type[first], n_cells = size,
                         stringsAsFactors = FALSE))
}

.detected_genes <- function(obj, detected, assay){
  if(is.null(detected)){
    if(!.is_object(obj)){
      stop("With a score matrix, 'detected' needs the number of detected genes of every cell.", call. = FALSE)
    }
    return(as.numeric(Matrix::colSums(.object_counts(obj, assay = assay) > 0)))
  }
  detected <- .cell_variable(obj, detected, "detected")
  if(!is.numeric(detected)){stop("'detected' has to be numeric.", call. = FALSE)}
  as.numeric(detected)
}

.detected_adjustment <- function(scores, detected, codes, use){
  cells <- which(codes %in% use)
  group <- match(codes[cells], use)
  values <- detected[cells]
  group_mean <- as.vector(tapply(values, factor(group, levels = seq_along(use)), mean))
  centred <- values - group_mean[group]
  spread <- sum(centred^2)
  slope <- if(spread > 0) as.vector(scores[, cells, drop = FALSE] %*% centred) / spread else rep(0, nrow(scores))
  list(slope = slope, sample_mean = group_mean, overall_mean = mean(values))
}

#' Compare two conditions with samples as the unit
#'
#' For every cell type, the scores of the cells of each sample are averaged
#' and the per-sample means are compared between the two conditions with a
#' moderated t-test (limma), one gene set at a time. The p-values are adjusted
#' over the gene sets within each cell type (Benjamini-Hochberg). The
#' variances are moderated with the robust option of limma, so that a gene
#' set that varies between samples much more than the others keeps its own
#' variance and is not called different on the strength of the others.
#'
#' This is the analysis to use when the conditions are a property of the
#' sample (treated against untreated donors, two phases, two genotypes).
#' Tests that take single cells as the unit count the cells of one sample as
#' if they were independent and give many false positives (Squair et al.
#' 2021; Zimmerman et al. 2021); averaging per sample avoids it. With three
#' samples per condition the test can only detect large and consistent
#' differences.
#'
#' Every sample has to belong to one condition. For a paired design, in which
#' each donor contributes a sample to both conditions, give the donor as
#' `block` and a `sample` that identifies the donor and condition together.
#'
#' With `adjust_detected = TRUE` the conditions are compared at an equal
#' number of detected genes. The scores of several methods rise with the
#' number of genes detected in the cell (see [score_diagnostics()]), so the
#' condition whose cells have more detected genes gets higher scores for
#' most gene sets. Within each cell type, the slope of the score on the
#' number of detected genes is estimated among the cells of the same sample
#' (a linear model with one intercept per sample), and the mean score of
#' every sample is moved to the value it would have at the mean number of
#' detected genes of the cell type. The slope comes from differences among
#' the cells of one sample, so the conditions have no part in it. Finak et
#' al. (2015) adjust the tests of single genes for the share of detected
#' genes of the cell in the same sense: what remains is the difference
#' expected if that share were the same in both conditions. If the condition
#' itself changes the number of detected genes, for example because
#' activated cells hold more RNA, the adjustment takes that part of the
#' difference away as well; give both results in that case.
#'
#' @param obj Seurat object returned by [sc.compute.activity.score()], or a
#'   score matrix with gene sets in rows and cells in columns.
#' @param condition,sample,block,cell_type Name of a metadata column of
#'   `obj`, or a vector with one value per cell. `cell_type` defaults to the
#'   identities of the object and `block` to no blocking.
#' @param method Scoring method whose scores are compared; the last one that
#'   was run if `NULL`.
#' @param reference Level of `condition` that the other one is compared with;
#'   the first level if `NULL`.
#' @param min_cells Smallest number of cells of a cell type in a sample for
#'   the sample to be used for that cell type.
#' @param adjust_detected Compare the conditions at an equal number of
#'   detected genes per cell, see Details.
#' @param detected Number of detected genes of every cell, as a vector or as
#'   the name of a metadata column. If `NULL`, the genes with a count above
#'   zero are counted in `assay`. A score matrix needs the vector.
#' @param assay Assay with the counts in which the detected genes are
#'   counted.
#' @return A data frame with one row per cell type and gene set: the mean of
#'   the per-sample means in each condition, their `difference` (other
#'   condition minus reference), the moderated `t`, `p_value`, `padj` and the
#'   number of samples per condition. The attribute `"skipped"` lists the
#'   cell types that could not be tested, with the reason. With
#'   `adjust_detected`, the means and the test are those of the adjusted
#'   scores, and the table also has `slope_detected` (change of the score per
#'   detected gene) and `detected_<condition>` (mean number of detected genes
#'   of the samples of each condition).
#' @references Squair JW, Gautier M, Kathe C, et al. (2021). Confronting false
#'   discoveries in single-cell differential expression. Nat Commun 12:5692.
#'
#'   Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to
#'   pseudoreplication bias in single-cell studies. Nat Commun 12:738.
#'
#'   Ritchie ME, Phipson B, Wu D, et al. (2015). limma powers differential
#'   expression analyses for RNA-sequencing and microarray studies. Nucleic
#'   Acids Res 43:e47.
#'
#'   Finak G, McDavid A, Yajima M, et al. (2015). MAST: a flexible
#'   statistical framework for assessing transcriptional changes and
#'   characterizing heterogeneity in single-cell RNA sequencing data. Genome
#'   Biol 16:278.
#' @export
condition_contrast <- function(obj, condition, sample, cell_type = NULL, method = NULL, block = NULL, reference = NULL, min_cells = 20, adjust_detected = FALSE, detected = NULL, assay = "RNA"){
  input <- .scores_and_labels(obj, method, cell_type)
  if(adjust_detected){detected <- .detected_genes(obj, detected, assay)}
  design_input <- .contrast_input(obj, condition, sample, block, reference)
  condition <- design_input$condition
  sample <- design_input$sample
  block <- design_input$block

  aggregated <- .sample_means(input$scores, sample, input$cell_type)
  info <- aggregated$info
  info$condition <- condition[match(info$sample, sample)]
  if(!is.null(block)){info$block <- block[match(info$sample, sample)]}
  levels_condition <- levels(condition)

  tables <- list()
  skipped <- character()
  for(type in unique(input$cell_type)){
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
    values <- aggregated$means[, use, drop = FALSE]
    if(adjust_detected){
      adjustment <- .detected_adjustment(input$scores, detected, aggregated$codes, use)
      values <- values - outer(adjustment$slope, adjustment$sample_mean - adjustment$overall_mean)
    }
    testable <- apply(values, 1, function(x) all(is.finite(x)) && stats::var(x) > 0)
    fit <- limma::eBayes(limma::lmFit(values[testable, , drop = FALSE], design), robust = TRUE)
    coefficient <- ncol(design)
    is_reference <- design_data$condition == levels_condition[1]
    table <- data.frame(cell_type = type, gene_set = rownames(values),
                        mean_reference = rowMeans(values[, is_reference, drop = FALSE]),
                        mean_other = rowMeans(values[, !is_reference, drop = FALSE]),
                        difference = NA_real_, t = NA_real_, p_value = NA_real_, padj = NA_real_,
                        n_reference = sum(is_reference), n_other = sum(!is_reference),
                        stringsAsFactors = FALSE, row.names = NULL)
    table$difference[testable] <- fit$coefficients[, coefficient]
    table$t[testable] <- fit$t[, coefficient]
    table$p_value[testable] <- fit$p.value[, coefficient]
    table$padj <- stats::p.adjust(table$p_value, method = "BH")
    colnames(table) <- sub("_reference$", paste0("_", levels_condition[1]), colnames(table))
    colnames(table) <- sub("_other$", paste0("_", levels_condition[2]), colnames(table))
    if(adjust_detected){
      table$slope_detected <- adjustment$slope
      table[[paste0("detected_", levels_condition[1])]] <- mean(adjustment$sample_mean[is_reference])
      table[[paste0("detected_", levels_condition[2])]] <- mean(adjustment$sample_mean[!is_reference])
    }
    tables[[type]] <- table
  }
  if(length(skipped) > 0){
    message(length(skipped), " cell types were not tested: ", paste(names(skipped), collapse = ", "))
  }
  out <- if(length(tables) > 0) do.call(rbind, unname(tables)) else data.frame()
  attr(out, "skipped") <- skipped
  attr(out, "comparison") <- paste(levels_condition[2], "minus", levels_condition[1])
  if(adjust_detected){attr(out, "adjusted") <- "detected genes"}
  out
}

#' Size and consistency of the differences between cell types
#'
#' For every gene set and cell type: the mean score in the cell type, the
#' mean score in the other cells, and their difference in pooled standard
#' deviations (`effect_size`). With `sample`, the difference is also computed
#' within each sample, and the table says in how many samples it has the same
#' sign as in all cells together.
#'
#' No p-value is given. Cell types are defined from the same expression data
#' that the scores come from, so a test of one cell type against the others
#' is not a test of an independent hypothesis, and the methods that take
#' samples as the unit do not cover this comparison (Lee and Han 2024). A
#' difference that is large and has the same sign in every sample is the
#' evidence that can be reported.
#'
#' @param obj Seurat object returned by [sc.compute.activity.score()], or a
#'   score matrix with gene sets in rows and cells in columns.
#' @param sample Name of a metadata column of `obj`, or a vector with one
#'   value per cell. If `NULL`, only the columns computed on all cells are
#'   given.
#' @param cell_type Name of a metadata column of `obj`, or a vector with one
#'   value per cell; the identities of the object if `NULL`.
#' @param method Scoring method; the last one that was run if `NULL`.
#' @param min_cells Smallest number of cells of the cell type, and of other
#'   cells, in a sample for the sample to be used.
#' @return A data frame with one row per cell type and gene set: `mean`,
#'   `mean_other`, `effect_size` and, with `sample`, `n_samples` (samples with
#'   enough cells), `n_same_direction` and `mean_difference_samples` (mean of
#'   the differences within samples).
#' @references Lee H, Han B (2024). Pseudobulk with proper offsets has the
#'   same statistical properties as generalized linear mixed models in
#'   single-cell case-control studies. Bioinformatics 40:btae498.
#' @export
cell_type_effects <- function(obj, sample = NULL, cell_type = NULL, method = NULL, min_cells = 20){
  input <- .scores_and_labels(obj, method, cell_type)
  scores <- input$scores
  summary <- .score_test(scores, input$cell_type, n_perm = 0)
  types <- colnames(summary$activity)
  n_cells <- ncol(scores)
  type_size <- tabulate(match(input$cell_type, types), length(types))
  other_mean <- (rowSums(scores) - summary$activity * rep(type_size, each = nrow(scores))) /
    rep(n_cells - type_size, each = nrow(scores))
  out <- data.frame(cell_type = rep(types, each = nrow(scores)), gene_set = rep(rownames(scores), length(types)),
                    mean = as.vector(summary$activity), mean_other = as.vector(other_mean),
                    effect_size = as.vector(summary$effect), stringsAsFactors = FALSE)
  if(is.null(sample)){return(out)}

  sample <- as.character(.cell_variable(obj, sample, "sample"))
  aggregated <- .sample_means(scores, sample, input$cell_type)
  info <- aggregated$info
  sample_total <- t(rowsum(t(scores), sample, reorder = TRUE))
  sample_size <- table(sample)[colnames(sample_total)]
  n_samples <- n_same <- sum_difference <- matrix(0, nrow(scores), length(types), dimnames = list(rownames(scores), types))
  overall <- summary$activity - other_mean
  for(k in seq_len(nrow(info))){
    type <- info$cell_type[k]
    others <- sample_size[[info$sample[k]]] - info$n_cells[k]
    if(info$n_cells[k] < min_cells || others < min_cells){next}
    difference <- aggregated$means[, k] - (sample_total[, info$sample[k]] - aggregated$sums[, k]) / others
    n_samples[, type] <- n_samples[, type] + 1
    n_same[, type] <- n_same[, type] + (sign(difference) == sign(overall[, type]))
    sum_difference[, type] <- sum_difference[, type] + difference
  }
  out$n_samples <- as.vector(n_samples)
  out$n_same_direction <- as.vector(n_same)
  out$mean_difference_samples <- as.vector(sum_difference / n_samples)
  out$mean_difference_samples[out$n_samples == 0] <- NA_real_
  out
}
