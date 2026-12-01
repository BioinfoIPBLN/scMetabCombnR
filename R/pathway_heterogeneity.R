#' Gene sets behind the differences among the cells of a cell type
#'
#' Heterogeneity analysis of Xiao et al. (2019). Within each cell type, a
#' principal component analysis finds the genes that vary most among its
#' cells, and a gene-set enrichment analysis tells to which gene sets those
#' genes belong.
#'
#' The steps are those of the original pipeline. The expression is
#' `log2(x + 1)` of the genes that belong to any gene set. For each cell type,
#' the genes without expression in it are left out and the principal
#' components are computed from the centred, unscaled values. The first
#' components that together explain more than `variance` of the variance are
#' kept, and the score of a gene is the sum of the absolute values of its
#' loadings on them. The genes, ranked by that score, are then tested for
#' each gene set: is the gene set concentrated at the top of the ranking?
#'
#' Xiao et al. ran this last step with the GSEA Java program (pre-ranked,
#' weighted, gene sets of 15 to 500 genes). Here it is run with fgsea, which
#' computes the same weighted enrichment score; its p-values come from the
#' adaptive multilevel procedure of fgsea and not from 1,000 permutations of
#' the gene sets. Only enrichment at the top of the ranking is tested, as in
#' the original, which reads the report of the positive scores.
#'
#' Genes with the same score, mostly genes detected in very few cells of the
#' cell type, keep the order they have in the matrix; fgsea's warning about
#' such ties is not shown.
#'
#' A high score of a gene means that it differs among the cells of the cell
#' type; the analysis does not say why. Differences in sequencing depth, cell
#' cycle or mixed subpopulations all end up in the leading components, so
#' the matrix should be normalised (see [sc.normalize()]) and the cell types
#' reasonably pure. Xiao et al. developed the analysis on Smart-seq2 data.
#'
#' The result depends on the scale of the values that are given, because
#' `log2(x + 1)` is close to proportional for values well below 1 and
#' compresses large ones, so the scale decides which genes carry the
#' variance. In the melanoma data of Xiao et al., oxidative phosphorylation
#' ranked first among the malignant cells of 5 of 8 tumours with the TPM of
#' the original script, and of 2 of 8 with the same values times 10; in their
#' head and neck data, of 7 of 10 and 2 of 10 tumours. Use the scale on which
#' the result is to be compared with others (Xiao et al. used TPM), or fix
#' it with `library_size`.
#'
#' The enrichment uses R's random number generator, so `set.seed()` before
#' the call makes the result reproducible, whatever the number of cores.
#'
#' The time goes into one eigen-decomposition per cell type, of a square
#' matrix with as many rows as there are genes in the gene sets or cells in
#' the cell type, whichever is smaller. For 17 cell types of a data set of
#' 50,000 cells on 8 cores this took one minute with the 2,200 genes of
#' `"REACTOME_METABOLISM"` and close to an hour with the 12,000 genes of all
#' canonical pathways of MSigDB.
#'
#' @param matrix_UMI_norm Normalised expression matrix (dense or sparse) with
#'   genes in rows and cells in columns, such as the output of
#'   [sc.normalize()], or a Seurat object or SingleCellExperiment, whose
#'   counts are then used.
#' @param gmtFile Gene sets: the path to a GMT file, a keyword of
#'   [bundled_gene_sets()] or a named list with one character vector of gene
#'   symbols per gene set.
#' @param label_cells Character vector with the cell type of every column of
#'   `matrix_UMI_norm`, or the path to a `.txt` file with one label per line.
#'   If `NULL`, the identities of the Seurat object or the column names of
#'   the matrix are used.
#' @param outDir Output folder. Nothing is written if `NULL`.
#' @param out.filename Prefix of the output files.
#' @param variance Share of the variance that the kept principal components
#'   have to explain together. Xiao et al. (2019) use 0.8.
#' @param min_genes,max_genes Smallest and largest number of genes of a gene
#'   set among the ranked genes for it to be tested.
#' @param min_cells Smallest number of cells of a cell type for it to be
#'   analysed.
#' @param library_size If a number, the values of each cell are first scaled
#'   to that total, for example `1e4`. If `NULL`, the matrix is used as it
#'   is.
#' @param cores Number of cores; the cell types are analysed in parallel.
#' @param plots Write the plots to `outDir`.
#' @param top Number of gene sets in the plot.
#' @param assay Assay with the counts, if `matrix_UMI_norm` is a Seurat
#'   object.
#' @return Invisibly, a list with `enrichment` (one row per cell type and
#'   gene set: `cell_type`, `gene_set`, `size`, `ES`, `NES`, `pvalue` and
#'   `padj`, adjusted over the gene sets within the cell type), `components`
#'   (per cell type, the number of cells, of genes and of principal
#'   components kept), `variance` (the share of the variance of every
#'   component, per cell type), `gene_scores` (genes by cell types), `skipped`
#'   (cell types with fewer than `min_cells` cells) and `plot` (a ggplot of
#'   the `top` gene sets, or `NULL` if no gene set has a p-value of 0.01 or
#'   less in any cell type). If `outDir` is given, the three tables and the
#'   plots are written there.
#' @references Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the
#'   tumor microenvironment at single cell resolution. Nat Commun 10:3763.
#'
#'   Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A
#'   (2021). Fast gene set enrichment analysis. bioRxiv
#'   \doi{10.1101/060012}.
#' @export
pathway_heterogeneity <- function(matrix_UMI_norm, gmtFile, label_cells = NULL, outDir = NULL,
                                  out.filename = "output_heterogeneity", variance = 0.8, min_genes = 15,
                                  max_genes = 500, min_cells = 50, library_size = NULL, cores = 1, plots = TRUE,
                                  top = 10, assay = "RNA"){
    .need("fgsea", "for the gene-set enrichment of the heterogeneity analysis")
    if(!is.numeric(variance) || length(variance) != 1 || variance <= 0 || variance > 1){
      stop("'variance' must be a number above 0 and at most 1.", call. = FALSE)
    }
    gene_set_input <- gmtFile
    gmtFile <- .resolve_gmt(gmtFile)
    if(.is_gene_set_list(gene_set_input)){on.exit(unlink(gmtFile), add = TRUE)}
    input <- .matrix_and_labels(matrix_UMI_norm, label_cells, assay)
    labels <- input$labels
    X <- input$matrix
    if(is.data.frame(X)){X <- as.matrix(X)}
    .warn_if_log(X, "pathway_heterogeneity()")
    if(anyNA(labels)){stop("The cell labels contain missing values.", call. = FALSE)}
    if(length(labels) != ncol(X)){
      stop("There are ", length(labels), " cell labels for ", ncol(X), " cells.", call. = FALSE)
    }
    if(is.null(rownames(X))){stop("The expression matrix needs gene names as row names.", call. = FALSE)}
    gene_sets <- gmtPathways(gmtFile)
    if(anyDuplicated(names(gene_sets))){stop("The gene sets need unique names.", call. = FALSE)}
    genes <- intersect(unique(unlist(gene_sets, use.names = FALSE)), rownames(X))
    if(length(genes) < 3){stop("Fewer than 3 genes of the gene sets are in the matrix.", call. = FALSE)}

    totals <- if(is.null(library_size)) NULL else Matrix::colSums(X)
    X <- .as_sparse(X[genes, , drop = FALSE])
    if(anyNA(X@x) || any(X@x < 0)){
      stop("Missing or negative values in the expression matrix are not supported.", call. = FALSE)
    }
    if(!is.null(totals)){
      if(any(totals <= 0)){stop("Cells without counts cannot be scaled to 'library_size'.", call. = FALSE)}
      X <- X %*% Matrix::Diagonal(x = library_size / totals)
      dimnames(X) <- list(genes, colnames(input$matrix))
    }
    X@x <- log2(X@x + 1)

    sizes <- table(labels)
    groups <- unique(labels)
    skipped <- groups[sizes[groups] < min_cells]
    groups <- setdiff(groups, skipped)
    if(length(skipped) > 0){
      message("Cell types with fewer than ", min_cells, " cells are not analysed: ", paste(skipped, collapse = ", "))
    }
    if(length(groups) == 0){stop("No cell type has at least ", min_cells, " cells.", call. = FALSE)}

    seeds <- sample.int(.Machine$integer.max, length(groups))
    one_group <- function(k){
      pca <- .pca_gene_scores(X[, labels == groups[k], drop = FALSE], variance)
      ranking <- sort(pca$score, decreasing = TRUE)
      tested <- .with_seed(seeds[k], withCallingHandlers(
        fgsea::fgsea(pathways = gene_sets, stats = ranking, minSize = min_genes, maxSize = max_genes,
                     scoreType = "pos", BPPARAM = BiocParallel::SerialParam()),
        warning = function(w){
          if(grepl("ties in the preranked stats", conditionMessage(w))){invokeRestart("muffleWarning")}
        }))
      tested <- as.data.frame(tested)
      table <- data.frame(cell_type = rep(groups[k], nrow(tested)), gene_set = as.character(tested$pathway),
                          size = as.integer(tested$size), ES = tested$ES, NES = tested$NES, pvalue = tested$pval,
                          padj = tested$padj, stringsAsFactors = FALSE)
      table <- table[order(table$pvalue, -table$NES), , drop = FALSE]
      list(table = table, score = pca$score, variance = pca$variance,
           components = data.frame(cell_type = groups[k], n_cells = sum(labels == groups[k]),
                                   n_genes = length(pca$score), n_components = pca$n_pcs, stringsAsFactors = FALSE))
    }
    cores <- min(.safe_cores(cores), length(groups))
    parts <- if(cores > 1L){
      parallel::mclapply(seq_along(groups), one_group, mc.cores = cores)
    } else {
      lapply(seq_along(groups), one_group)
    }
    failed <- !vapply(parts, is.list, logical(1))
    if(any(failed)){
      stop("The analysis failed for ", sum(failed), " of ", length(parts), " cell types: ",
           paste(utils::head(unique(unlist(lapply(parts[failed], as.character))), 1), collapse = ""), call. = FALSE)
    }

    enrichment <- do.call(rbind, lapply(parts, `[[`, "table"))
    rownames(enrichment) <- NULL
    gene_scores <- matrix(NA_real_, length(genes), length(groups), dimnames = list(genes, groups))
    for(k in seq_along(groups)){gene_scores[names(parts[[k]]$score), k] <- parts[[k]]$score}
    result <- list(enrichment = enrichment,
                   components = do.call(rbind, lapply(parts, `[[`, "components")),
                   variance = stats::setNames(lapply(parts, `[[`, "variance"), groups),
                   gene_scores = gene_scores[rowSums(!is.na(gene_scores)) > 0, , drop = FALSE],
                   skipped = skipped,
                   plot = .heterogeneity_plot(enrichment, groups, top))
    if(nrow(enrichment) == 0){
      message("No gene set has between ", min_genes, " and ", max_genes, " of the ranked genes.")
    }

    if(!is.null(outDir)){
      dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
      prefix <- file.path(outDir, out.filename)
      write.table(result$enrichment, file = paste0(prefix,"_heterogeneity_enrichment.tsv"),
                  row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t")
      write.table(result$components, file = paste0(prefix,"_heterogeneity_components.tsv"),
                  row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t")
      write.table(result$gene_scores, file = paste0(prefix,"_heterogeneity_gene_scores.tsv"),
                  row.names = TRUE, col.names = NA, quote = FALSE, sep = "\t")
      if(plots){
        if(!is.null(result$plot)){
          ggsave(paste0(prefix,"_heterogeneity_enrichment.pdf"), result$plot,
                 width = 4 + 0.3 * length(groups), height = 2 + 0.25 * top, limitsize = FALSE)
        }
        ggsave(paste0(prefix,"_heterogeneity_variance.pdf"), .variance_plot(result$variance, result$components),
               width = 7, height = 2 + 1.6 * ceiling(length(groups) / 4), limitsize = FALSE)
      }
    }
    invisible(result)
}

.matrix_and_labels <- function(x, label_cells = NULL, assay = "RNA", sample = NULL){
  x <- .as_seurat(x, assay = assay)
  if(inherits(x, "Seurat")){
    seurat_object <- x
    x <- .get_seurat_counts(seurat_object, assay = assay)
    if(is.null(label_cells)){label_cells <- as.character(SeuratObject::Idents(seurat_object))}
    if(is.character(sample) && length(sample) == 1){sample <- .cell_variable(seurat_object, sample, "sample")}
  }
  if(is.null(label_cells)){
    label_cells <- colnames(x)
  } else if(length(label_cells) == 1 && endsWith(label_cells,".txt")){
    label_cells <- readLines(label_cells)
  }
  list(matrix = x, labels = as.character(label_cells), sample = sample)
}

.pca_gene_scores <- function(X, variance = 0.8){
  X <- X[Matrix::rowSums(X) > 0, , drop = FALSE]
  n <- ncol(X)
  means <- Matrix::rowMeans(X)
  if(nrow(X) <= n){
    covariance <- (as.matrix(Matrix::tcrossprod(X)) - n * tcrossprod(means)) / (n - 1)
    decomposition <- eigen(covariance, symmetric = TRUE)
    values <- pmax(decomposition$values, 0)
  } else {
    centred <- as.matrix(X) - means
    decomposition <- eigen(crossprod(centred) / (n - 1), symmetric = TRUE)
    values <- pmax(decomposition$values, 0)
  }
  if(nrow(X) < 3 || !any(values > 0)){
    stop("fewer than 3 genes with expression, or no variance among the cells", call. = FALSE)
  }
  share <- values / sum(values)
  kept <- which(cumsum(share) > variance)[1]
  if(is.na(kept)){kept <- sum(values > 0)}
  if(nrow(X) <= n){
    loadings <- decomposition$vectors[, seq_len(kept), drop = FALSE]
  } else {
    loadings <- centred %*% decomposition$vectors[, seq_len(kept), drop = FALSE]
    loadings <- loadings / rep(sqrt(values[seq_len(kept)] * (n - 1)), each = nrow(loadings))
  }
  list(score = stats::setNames(rowSums(abs(loadings)), rownames(X)), n_pcs = kept, variance = share[values > 0])
}

.heterogeneity_plot <- function(enrichment, groups, top = 10){
  enrichment <- enrichment[!is.na(enrichment$pvalue), , drop = FALSE]
  if(nrow(enrichment) == 0){return(NULL)}
  smallest <- tapply(enrichment$pvalue, enrichment$gene_set, min)
  selected <- names(smallest)[smallest <= 0.01]
  if(length(selected) == 0){return(NULL)}
  shown <- enrichment[enrichment$gene_set %in% selected, , drop = FALSE]
  shown$strength <- -log10(shown$pvalue)
  total <- sort(tapply(shown$strength, shown$gene_set, sum), decreasing = TRUE)
  ordered <- utils::head(names(total), top)
  shown <- shown[shown$gene_set %in% ordered, , drop = FALSE]
  shown$gene_set <- factor(shown$gene_set, levels = rev(ordered))
  shown$cell_type <- factor(shown$cell_type, levels = groups)
  ggplot(shown, aes(x = .data$cell_type, y = .data$gene_set, size = .data$strength, colour = .data$NES)) +
    geom_point(shape = 19) +
    labs(x = NULL, y = NULL, size = "-log10 p-value", colour = "NES") +
    scale_size(range = c(0.5, 4)) +
    scale_colour_gradient(low = "grey85", high = "red") +
    scale_x_discrete(drop = FALSE) +
    theme_classic() +
    theme(legend.position = "bottom", legend.box = "horizontal",
          axis.text.x = element_text(colour = "black", size = 7, angle = 90, hjust = 1, vjust = 0.5),
          axis.text.y = element_text(colour = "black", size = 7))
}

.variance_plot <- function(variance, components){
  shares <- do.call(rbind, lapply(names(variance), function(group){
    kept <- components$n_components[components$cell_type == group]
    shown <- utils::head(variance[[group]], max(50, 2 * kept))
    data.frame(cell_type = group, component = seq_along(shown), share = 100 * shown,
               kept = seq_along(shown) <= kept, stringsAsFactors = FALSE)
  }))
  shares$cell_type <- factor(shares$cell_type, levels = names(variance))
  ggplot(shares, aes(x = .data$component, y = .data$share, colour = .data$kept)) +
    geom_point(size = 0.5) +
    scale_colour_manual(values = c(`TRUE` = "#ff4000", `FALSE` = "grey60"), guide = "none") +
    facet_wrap(~ cell_type, scales = "free", ncol = 4) +
    labs(x = "Principal component", y = "Explained variance (%)") +
    theme_bw() +
    theme(panel.grid = element_blank(), strip.background = element_rect(fill = "white"),
          strip.text = element_text(size = 6), axis.text = element_text(colour = "black", size = 6))
}
