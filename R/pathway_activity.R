#' Pathway activity per cell type with a permutation test
#'
#' Pathway activity of Xiao et al. (2019). For each gene set and cell type the
#' activity is the weighted mean, over the genes of the set, of the mean
#' expression of the gene in that cell type relative to its average across
#' cell types. The weight of a gene is the reciprocal of the number of gene
#' sets that contain it. An activity above 1 means that the genes of the set
#' are expressed more in that cell type than on average.
#'
#' The gene filters are those of the original pipeline. A gene set needs at
#' least `min_genes` genes in the matrix. Genes are left out if their mean
#' expression is not above 0.001 in every cell type, or if their ratio in any
#' cell type is below a third of the first quartile or above three times the
#' third quartile of the ratios of the set in that cell type. Zeros of the
#' remaining genes are replaced by the smallest positive value of the gene.
#' At least `min_genes_filtered` genes have to remain.
#'
#' Significance comes from shuffling the cell-type labels `num_perm` times.
#' The p-value is `(b + 1) / (m + 1)`, with `m` shuffles of which `b` give an
#' activity at least as extreme as the observed one (Phipson and Smyth 2010),
#' two-sided by default, and it is adjusted over the gene sets within each
#' cell type (Benjamini-Hochberg). The gene filters are chosen once with the
#' observed labels and kept in the shuffles. Single cells are the unit that
#' is shuffled, so the p-values describe the data set at hand; `sample` adds
#' a check of whether each result holds in the individual samples.
#'
#' The permutations are drawn from R's random number generator, so
#' `set.seed()` before the call makes the p-values reproducible, whatever the
#' number of cores. The matrix is kept sparse; the activity under each
#' permutation is computed for all gene sets at once from the mean expression
#' of every gene per cell type.
#'
#' `locasale_gsea_funct()` is the former name of the function and calls it.
#'
#' @param matrix_UMI_norm Normalised expression matrix (dense or sparse) with
#'   genes in rows and cells in columns, such as the output of
#'   [sc.normalize()], or a Seurat object, whose counts are then used.
#' @param gmtFile Path to a GMT file with the gene sets, or `"KEGG"` or
#'   `"REACTOME"` for the bundled ones.
#' @param outDir Output folder. Nothing is written if `NULL`.
#' @param out.filename Prefix of the output files.
#' @param label_cells Character vector with the cell type of every column of
#'   `matrix_UMI_norm`, or the path to a `.txt` file with one label per line.
#'   If `NULL`, the identities of the Seurat object or the column names of
#'   the matrix are used.
#' @param cell_lines Ignored; the cell types are taken from `label_cells`.
#' @param num_perm Number of label permutations; `0` skips the test.
#' @param write_excel Also write the final table as `.xlsx`.
#' @param write_envir Save the objects of the function to
#'   `scRNA_pathway_activity.RData` in `outDir`.
#' @param cores Number of cores.
#' @param plots Write the plots to `outDir`: a heat map (PDF, and HTML if
#'   iheatmapr is installed), a violin plot and one PDF with a bar plot per
#'   gene set.
#' @param min_genes Smallest number of genes of a gene set in the matrix.
#'   Xiao et al. (2019) use 5.
#' @param min_genes_filtered Smallest number of genes left after the filters.
#'   Xiao et al. (2019) use 3.
#' @param alternative `"two.sided"`, or `"observed.direction"` for the
#'   one-sided p-value of Xiao et al. (2019), taken on the side where the
#'   observed activity falls (above or below 1). The latter is below 0.05 in
#'   about 10% of the tests when there is no difference.
#' @param sample Sample of every cell: a vector, or the name of a metadata
#'   column if `matrix_UMI_norm` is a Seurat object. If given, the activity is
#'   also computed within each sample.
#' @param min_cells Smallest number of cells of a cell type in a sample for
#'   the cell type to be used in that sample.
#' @param assay Assay with the counts, if `matrix_UMI_norm` is a Seurat
#'   object.
#' @param ... Arguments passed on to `pathway_activity()`.
#' @return Invisibly, a list with `activity`, `pvalue`, `padj` and `zscore`
#'   (gene sets by cell types, without the gene sets that were left out) and
#'   `genes_used` (the genes of each gene set that entered its activity). The
#'   `zscore` is the distance of the observed activity from the mean of the
#'   shuffled activities, in their standard deviations; unlike the p-value it
#'   has no floor at `2 / (num_perm + 1)`.
#'   With `sample`, also `by_sample`: `activity` (one matrix per sample),
#'   `n_samples` (samples in which the gene set and cell type could be
#'   computed) and `n_same_direction` (samples in which the activity is on the
#'   same side of 1 as in all cells together). If `outDir` is given, the
#'   tables and plots are written there.
#' @references Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the
#'   tumor microenvironment at single cell resolution. Nat Commun 10:3763.
#'
#'   Phipson B, Smyth GK (2010). Permutation p-values should never be zero:
#'   calculating exact p-values when permutations are randomly drawn. Stat
#'   Appl Genet Mol Biol 9:Article 39.
#' @export
pathway_activity <- function(matrix_UMI_norm,gmtFile,outDir = NULL,out.filename="output_locasale",label_cells = NULL,cell_lines = NULL,num_perm = 1000, write_excel = F, write_envir = F, cores = 1, plots = TRUE, min_genes = 5, min_genes_filtered = 3, alternative = c("two.sided", "observed.direction"), sample = NULL, min_cells = 20, assay = "RNA"){
    alternative <- match.arg(alternative)
    gmtFile <- .resolve_gmt(gmtFile)
    if(inherits(matrix_UMI_norm, "Seurat")){
      seurat_object <- matrix_UMI_norm
      matrix_UMI_norm <- .get_seurat_counts(seurat_object, assay = assay)
      if(is.null(label_cells)){label_cells <- as.character(SeuratObject::Idents(seurat_object))}
      if(is.character(sample) && length(sample) == 1){sample <- .cell_variable(seurat_object, sample, "sample")}
      rm(seurat_object)
    }
    if(is.null(label_cells)){
      label_cells <- colnames(matrix_UMI_norm)
    } else if(length(label_cells) == 1 && endsWith(label_cells,".txt")){
      label_cells <- readLines(label_cells)
    }
    label_cells <- as.character(label_cells)
    gene_sets <- gmtPathways(gmtFile)

    test <- .activity_test(matrix_UMI_norm, label_cells, gene_sets, n_perm = num_perm,
                           cores = cores, filtered = TRUE, min_genes = min_genes,
                           min_genes_filtered = min_genes_filtered)
    distribution_empirical_activity_pathways <- test$activity
    kept <- rowSums(!is.na(distribution_empirical_activity_pathways)) > 0
    omitted <- names(kept)[!kept]
    if(length(omitted) > 0){
      message(length(omitted), " of ", length(kept), " gene sets were left out: fewer than ", min_genes,
              " genes in the matrix or fewer than ", min_genes_filtered, " after the filters.")
    }
    distribution_empirical_activity_pathways <- distribution_empirical_activity_pathways[kept, , drop = FALSE]
    result <- list(activity = distribution_empirical_activity_pathways)
    if(num_perm >= 1){
      matrix_pvalues <- .perm_pvalue(test, alternative)[kept, , drop = FALSE]
      result$pvalue <- matrix_pvalues
      result$padj <- .adjust_by_column(matrix_pvalues)
    }
    if(num_perm >= 2){result$zscore <- test$z[kept, , drop = FALSE]}
    result$genes_used <- test$genes_used[kept]

    if(!is.null(sample)){
      sample <- as.character(sample)
      if(length(sample) != ncol(matrix_UMI_norm)){
        stop("'sample' needs one value per cell.", call. = FALSE)
      }
      per_sample <- lapply(split(seq_along(sample), sample), function(cells){
        counts <- table(label_cells[cells])
        use <- cells[label_cells[cells] %in% names(counts)[counts >= min_cells]]
        if(length(unique(label_cells[use])) < 2){return(NULL)}
        .activity_test(matrix_UMI_norm[, use, drop = FALSE], label_cells[use], gene_sets, n_perm = 0,
                       filtered = TRUE, min_genes = min_genes, min_genes_filtered = min_genes_filtered)$activity
      })
      per_sample <- per_sample[!vapply(per_sample, is.null, logical(1))]
      n_samples <- n_same <- result$activity * 0
      n_samples[is.na(n_samples)] <- 0
      n_same[is.na(n_same)] <- 0
      for(activity in per_sample){
        rows <- intersect(rownames(result$activity), rownames(activity))
        cols <- intersect(colnames(result$activity), colnames(activity))
        value <- activity[rows, cols, drop = FALSE]
        n_samples[rows, cols] <- n_samples[rows, cols] + !is.na(value)
        same <- !is.na(value) & sign(value - 1) == sign(result$activity[rows, cols, drop = FALSE] - 1)
        n_same[rows, cols] <- n_same[rows, cols] + (same & !is.na(same))
      }
      result$by_sample <- list(activity = per_sample, n_samples = n_samples, n_same_direction = n_same)
    }
    if(is.null(outDir)){return(invisible(result))}

    if (!dir.exists(outDir)) {dir.create(outDir, recursive = TRUE)}
    prefix <- file.path(outDir, out.filename)

    write.table(distribution_empirical_activity_pathways,
                file = paste0(prefix,"_pathway_activity_empirical_dist.tsv"),
                row.names = T, col.names = NA, quote = F, sep = "\t")
    if(num_perm >= 1){
      write.table(matrix_pvalues, file = paste0(prefix,"_pathway_activity_pvalue.tsv"),
                  row.names = T, col.names = NA, quote = F, sep = "\t")
      write.table(result$padj, file = paste0(prefix,"_pathway_activity_padj.tsv"),
                  row.names = T, col.names = NA, quote = F, sep = "\t")
      if(!is.null(result$zscore)){
        write.table(result$zscore, file = paste0(prefix,"_pathway_activity_zscore.tsv"),
                    row.names = T, col.names = NA, quote = F, sep = "\t")
      }
    }
    if(!is.null(sample)){
      write.table(n_samples, file = paste0(prefix,"_pathway_activity_n_samples.tsv"),
                  row.names = T, col.names = NA, quote = F, sep = "\t")
      write.table(n_same, file = paste0(prefix,"_pathway_activity_n_same_direction.tsv"),
                  row.names = T, col.names = NA, quote = F, sep = "\t")
    }

    if (write_excel && num_perm >= 1){
      pvalues_named <- matrix_pvalues
      colnames(pvalues_named) <- paste0(colnames(pvalues_named),"_pval_permut")
      padj_named <- result$padj
      colnames(padj_named) <- paste0(colnames(padj_named),"_padj")
      final_table <- cbind(pvalues_named,padj_named,distribution_empirical_activity_pathways)
      final_table <- final_table[,sort(colnames(final_table)), drop = FALSE]
      .write_xlsx(final_table, paste0(prefix,"_final_table.xlsx"))
    }
    if (write_envir){
      .save_environment(environment(), file.path(outDir,"scRNA_pathway_activity.RData"))
    }
    if(plots && nrow(distribution_empirical_activity_pathways) > 0){
      .activity_plots(distribution_empirical_activity_pathways, prefix)
    }
    invisible(result)
}

#' @rdname pathway_activity
#' @export
locasale_gsea_funct <- function(...){
    pathway_activity(...)
}

.jco_palette <- function(n){
  jco <- c("#0073C2", "#EFC000", "#868686", "#CD534C", "#7AA6DC",
           "#003C67", "#8F7700", "#3B3B3B", "#A73030", "#4A6990")
  if(n <= length(jco)) jco[seq_len(n)] else colorRampPalette(jco)(n)
}

.save_iheatmap <- function(heatmap, html){
  previous <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  null_device <- grDevices::dev.cur()
  on.exit({
    grDevices::dev.off(null_device)
    if(previous > 1L){grDevices::dev.set(previous)}
  }, add = TRUE)
  single_file <- tryCatch({iheatmapr::save_iheatmap(heatmap, html); TRUE}, error = function(e) FALSE)
  if(single_file){
    unlink(paste0(tools::file_path_sans_ext(html), "_files"), recursive = TRUE)
  } else {
    iheatmapr::save_iheatmap(heatmap, html, selfcontained = FALSE)
  }
  invisible(html)
}

.activity_plots <- function(activity, prefix, max_labelled_rows = 80){
    mat_data <- activity
    mat_data[is.na(mat_data)] <- 1
    my_palette <- colorRampPalette(rev(RColorBrewer::brewer.pal(10,"RdBu")))(255)

    pheatmap::pheatmap(mat_data, color = my_palette, cluster_rows = nrow(mat_data) > 1, cluster_cols = FALSE,
                       scale = "none", show_rownames = nrow(mat_data) <= max_labelled_rows, fontsize = 10,
                       filename = paste0(prefix,"_pathway_activity_heatmap.pdf"),
                       width = 4 + 0.35 * ncol(mat_data) + if(nrow(mat_data) <= max_labelled_rows) 5 else 0,
                       height = 3 + min(nrow(mat_data), max_labelled_rows) * 0.16)
    if(requireNamespace("iheatmapr", quietly = TRUE)){
      heatmap <- iheatmapr::iheatmap(mat_data, name = "custom_FC_metabolic_activity",
                                     colors = my_palette, cluster_rows = if(nrow(mat_data) > 1) "hc" else "none",
                                     scale = "none", col_labels = TRUE, row_labels = TRUE,
                                     layout = list(font = list(size = 10)))
      .save_iheatmap(heatmap, paste0(prefix,"_pathway_activity_heatmap.html"))
    }

    flattened <- data.frame(rowname = rep(rownames(activity), ncol(activity)),
                            variable = factor(rep(colnames(activity), each = nrow(activity)), levels = colnames(activity)),
                            value = as.vector(activity), stringsAsFactors = FALSE)
    flattened <- flattened[!is.na(flattened$value), , drop = FALSE]
    violin_colors <- colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(nlevels(flattened$variable))

    plot_violin <- ggplot(flattened, aes(x = .data$variable, y = .data$value, fill = .data$variable)) +
      geom_violin(trim = F, linewidth = 0.2, show.legend = F, width = 1.0) +
      labs(y = NULL, x = NULL) +
      geom_hline(yintercept = 1, color = "black", linetype = "dashed", linewidth = .2) +
      stat_summary(fun = median, geom = "point", size = 1, color = "blue") +
      scale_fill_manual(values = violin_colors, drop = FALSE) +
      theme_classic() +
      theme(legend.position = "none",
            axis.text.x = element_text(colour = "black", size = 6, angle = 45, hjust = 1, vjust = 1),
            axis.text.y = element_text(colour = "black", size = 6),
            axis.line = element_line(linewidth = 0.2, color = "black"),
            axis.ticks = element_line(colour = "black", linewidth = 0.2),
            panel.border = element_blank(), panel.background = element_blank(),
            axis.ticks.length = unit(.5, "mm"))
    ggsave(paste0(prefix,"_pathway_global_activity_violinplot.pdf"), plot_violin, width = 7, height = 7)

    bar_colors <- .jco_palette(nlevels(flattened$variable))
    pdf(paste0(prefix,"_pathway_global_activity_barplots.pdf"), width = 7, height = 7)
    on.exit(dev.off(), add = TRUE)
    for (set in unique(flattened$rowname)){
      p <- ggplot(flattened[flattened$rowname == set, , drop = FALSE],
                  aes(x = .data$variable, y = .data$value, fill = .data$variable)) +
        geom_col(colour = "white") +
        scale_fill_manual(values = bar_colors, drop = FALSE) +
        coord_cartesian(ylim = c(0,2.5)) +
        labs(y = NULL, x = NULL, caption = set, fill = NULL) +
        theme_classic() +
        theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
              axis.text.y = element_text(colour = "black"))
      print(p)
    }
    invisible(NULL)
}
