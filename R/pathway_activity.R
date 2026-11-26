#' Pathway activity per cell type with a permutation test
#'
#' Pathway activity of Xiao et al. (2019). For each gene set and cell type the
#' activity is the weighted mean, over the genes of the set, of the mean
#' expression of the gene in that cell type relative to its average across
#' cell types. The weight of a gene is the reciprocal of the number of gene
#' sets that contain it. Genes not detected in every cell type and genes with
#' outlying ratios are left out. Significance comes from shuffling the
#' cell-type labels `num_perm` times.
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
#'   [sc.normalize()].
#' @param gmtFile Path to a GMT file with the gene sets.
#' @param outDir Output folder. Nothing is written if `NULL`.
#' @param out.filename Prefix of the output files.
#' @param label_cells Character vector with the cell type of every column of
#'   `matrix_UMI_norm`, or the path to a `.txt` file with one label per line.
#'   If `NULL`, the column names of the matrix are used.
#' @param cell_lines Ignored; the cell types are taken from `label_cells`.
#' @param num_perm Number of label permutations.
#' @param write_excel Also write the final table as `.xlsx`.
#' @param write_envir Save the objects of the function to
#'   `scRNA_pathway_activity.RData` in `outDir`.
#' @param cores Number of cores.
#' @param plots Write the plots to `outDir`: a heat map (PDF, and HTML if
#'   iheatmapr is installed), a violin plot and one PDF with a bar plot per
#'   gene set.
#' @param ... Arguments passed on to `pathway_activity()`.
#' @return Invisibly, a list with `activity` and `pvalue` (gene sets by cell
#'   types, without the gene sets that were left out) and `genes_used` (the
#'   genes of each gene set that entered its activity). If `outDir` is given,
#'   the tables and plots are written there.
#' @references Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the
#'   tumor microenvironment at single cell resolution. Nat Commun 10:3763.
#' @export
pathway_activity <- function(matrix_UMI_norm,gmtFile,outDir = NULL,out.filename="output_locasale",label_cells = NULL,cell_lines = NULL,num_perm = 1000, write_excel = F, write_envir = F, cores = 1, plots = TRUE){
    if(is.null(label_cells)){
      label_cells <- colnames(matrix_UMI_norm)
    } else if(length(label_cells) == 1 && endsWith(label_cells,".txt")){
      label_cells <- readLines(label_cells)
    }

    test <- .activity_test(matrix_UMI_norm, label_cells, gmtPathways(gmtFile), n_perm = num_perm,
                           cores = cores, filtered = TRUE)
    distribution_empirical_activity_pathways <- test$activity
    matrix_pvalues <- .perm_pvalue(test)

    kept <- rowSums(!is.na(distribution_empirical_activity_pathways)) > 0 | rowSums(!is.na(matrix_pvalues)) > 0
    omitted <- names(kept)[!kept]
    if(length(omitted) > 0){
      message(length(omitted), " gene sets were left out because fewer than 2 of their genes passed the filters.")
    }
    distribution_empirical_activity_pathways <- distribution_empirical_activity_pathways[kept, , drop = FALSE]
    matrix_pvalues <- matrix_pvalues[kept, , drop = FALSE]
    result <- list(activity = distribution_empirical_activity_pathways, pvalue = matrix_pvalues,
                   genes_used = test$genes_used[kept])
    if(is.null(outDir)){return(invisible(result))}

    if (!dir.exists(outDir)) {dir.create(outDir, recursive = TRUE)}
    prefix <- file.path(outDir, out.filename)

    write.table(distribution_empirical_activity_pathways,
                file = paste0(prefix,"_pathway_activity_empirical_dist.tsv"),
                row.names = T, col.names = NA, quote = F, sep = "\t")
    write.table(matrix_pvalues, file = paste0(prefix,"_pathway_activity_pvalue.tsv"),
                row.names = T, col.names = NA, quote = F, sep = "\t")

    if (write_excel){
      pvalues_named <- matrix_pvalues
      colnames(pvalues_named) <- paste0(colnames(pvalues_named),"_pval_permut")
      final_table <- cbind(pvalues_named,distribution_empirical_activity_pathways)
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
      iheatmapr::save_iheatmap(heatmap, paste0(prefix,"_pathway_activity_heatmap.html"))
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
