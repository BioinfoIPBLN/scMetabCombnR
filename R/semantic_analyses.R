#' Combine the tables of the methods and compare the gene sets
#'
#' Reads the `*_final_table_cell_types_pvals.txt` tables written by
#' [sc.compute.activity.score()] for several scoring methods, adjusts the
#' p-values over all gene sets within each cell type (Benjamini-Hochberg) and
#' counts, per cell type, the methods with an adjusted p-value below 0.05.
#' The gene sets with an adjusted p-value below 0.05 in some cell type in at
#' least `overlap_number` methods are kept in the table, with the values of
#' every method, and are then compared with each other in two ways: pairwise
#' alignment of their names and Jaccard index of their genes.
#'
#' The number of methods is a flag of agreement, not a test; see
#' [combine_methods()], which gives the same comparison from the Seurat
#' object without filtering.
#'
#' @param input Character vector with the paths of the tables. The method is
#'   read from the file name, which must contain `vision`, `aucell`, `ssgsea`
#'   or `gsva`.
#' @param overlap_number Number of methods in which a gene set has to be
#'   significant.
#' @param nCores Number of cores.
#' @param gmtFile Gene sets used for the scores: the path to the GMT file, a
#'   keyword of [bundled_gene_sets()] or a named list.
#' @param out.filepath Output folder. Nothing is written if `NULL`.
#' @param out.filename Prefix of the output files.
#' @param GO_terms Not implemented.
#' @param write_xlsx_file Also write the tables as `.xlsx`.
#' @param write_envir Save the objects of the function to `.RData` files in
#'   `out.filepath`.
#' @param name_similarity Run the pairwise alignment of gene-set names (needs
#'   the pwalign or Biostrings package).
#' @param gene_similarity Run the Jaccard comparison of the genes.
#' @param max_heatmap Largest number of gene sets for which the heat maps are
#'   drawn. The numbers are printed in the cells up to 30 gene sets.
#' @return Invisibly, a list with the combined table (`table`), the gene sets
#'   that pass (`pathways`) and the similarity matrices that were computed
#'   (`name_similarity`, `gene_similarity`). If `out.filepath` is given, the
#'   combined table `<out.filename>_pvals_2_out_of_3.txt`, the list of gene
#'   sets, the similarity and distance matrices and one PDF with the
#'   dendrograms and heat maps (`<out.filename>_similarity_plots.pdf`) are
#'   written there.
#' @export
semantic_analyses <- function(input, overlap_number = 2, nCores = 5, gmtFile = NULL, out.filepath = NULL, out.filename = NULL, GO_terms = F, write_xlsx_file = FALSE, write_envir = FALSE, name_similarity = TRUE, gene_similarity = TRUE, max_heatmap = 500){
    if(GO_terms){stop("'GO_terms = TRUE' is not implemented.", call. = FALSE)}
    if(is.null(out.filename)){out.filename <- "semantic_similarity_out"}
    write_files <- !is.null(out.filepath)
    prefix <- if(write_files) file.path(out.filepath, out.filename)
    if(write_files){dir.create(out.filepath, recursive = TRUE, showWarnings = FALSE)}

    known_methods <- c("aucell", "ssgsea", "vision", "gsva")
    method_of <- vapply(input, function(x){
      hit <- known_methods[vapply(known_methods, grepl, logical(1), x = tolower(basename(x)), fixed = TRUE)]
      if(length(hit) != 1){
        stop("The method of '", x, "' cannot be read from its file name; it must contain one of: ",
             paste(known_methods, collapse = ", "), call. = FALSE)
      }
      hit
    }, character(1))
    if(anyDuplicated(method_of)){stop("Two input tables belong to the same method.", call. = FALSE)}

    tables <- lapply(input, function(x){
      a <- .read_table(x)
      pval_cols <- grep("_pval_permut$", colnames(a), value = TRUE)
      cell_types <- sub("_pval_permut$", "", pval_cols)
      list(names = a[["Row.names"]], scores = a[, cell_types, drop = FALSE], pvals = a[, pval_cols, drop = FALSE],
           cell_types = cell_types)
    })
    names(tables) <- method_of
    cell_types <- sort(unique(unlist(lapply(tables, `[[`, "cell_types"))))
    methods <- sort(method_of)

    tables <- lapply(tables, function(a){
      a$padj <- as.data.frame(lapply(a$pvals, p.adjust, method = "BH"), check.names = FALSE)
      colnames(a$padj) <- a$cell_types
      a
    })
    significant <- lapply(tables, function(a) a$names[apply(a$padj, 1, function(x) any(x < 0.05, na.rm = TRUE))])
    counts <- table(unlist(significant))
    kept <- sort(names(counts)[counts >= overlap_number])

    final_df <- data.frame(NAMES = kept, stringsAsFactors = FALSE, check.names = FALSE)
    for (cell_type in cell_types){
      block <- list(); adjusted <- list()
      for (m in methods){
        a <- tables[[m]]
        rows <- match(kept, a$names)
        if(cell_type %in% a$cell_types){
          block[[paste0(cell_type,"_",m)]] <- a$scores[rows, cell_type]
          block[[paste0(cell_type,"_pval_permut_",m)]] <- a$pvals[rows, paste0(cell_type,"_pval_permut")]
          adjusted[[paste0(cell_type,"_pval_adj_permut_",m)]] <- a$padj[rows, cell_type]
        } else {
          block[[paste0(cell_type,"_",m)]] <- rep(NA_real_, length(kept))
          block[[paste0(cell_type,"_pval_permut_",m)]] <- rep(NA_real_, length(kept))
          adjusted[[paste0(cell_type,"_pval_adj_permut_",m)]] <- rep(NA_real_, length(kept))
        }
      }
      score_cols <- paste0(cell_type,"_",methods)
      block <- c(block[score_cols], block[setdiff(names(block), score_cols)], adjusted)
      block[[paste0(cell_type,"_num_significant_methods")]] <- rowSums(do.call(cbind, adjusted) < 0.05, na.rm = TRUE)
      final_df <- cbind(final_df, as.data.frame(block, check.names = FALSE, stringsAsFactors = FALSE))
    }
    passing <- rowSums(final_df[, paste0(cell_types,"_num_significant_methods"), drop = FALSE] >= overlap_number) > 0
    pathways <- final_df$NAMES[passing]
    final_df[,paste0("any_cell_type_and_",overlap_number,"_methods")] <- passing
    result <- list(table = final_df, pathways = pathways)

    if(write_files){
      .write_table(final_df, paste0(prefix,"_pvals_2_out_of_3.txt"), row.names = FALSE)
      if(write_xlsx_file){.write_xlsx(final_df, paste0(prefix,"_pvals_2_out_of_3.xlsx"))}
      write.table(pathways,file=paste0(prefix,"_pvals_2_out_of_3_pathways.txt"),quote=F,col.names=F,row.names=F,sep="\n")
      message("Wrote ", paste0(prefix,"_pvals_2_out_of_3.txt"), "; ", length(pathways),
              " gene sets are significant in a cell type in at least ", overlap_number, " methods.")
      pdf(paste0(prefix,"_similarity_plots.pdf"), width = 10, height = 10)
      on.exit(dev.off(), add = TRUE)
    }
    plot_similarity <- function(similarity, distance, title){
      n <- nrow(similarity)
      if(!write_files || n < 3){return(invisible(NULL))}
      hc <- hclust(as.dist(distance), method = "average")
      plot(hc, labels = if(n <= 100) rownames(similarity) else FALSE, main = title, xlab = "", sub = "", cex = 0.6)
      if(n > 3){rect.hclust(hc, k = 3, border = "red")}
      if(n <= max_heatmap){
        pheatmap::pheatmap(similarity, main = title, display_numbers = n <= 30, cluster_rows = TRUE,
                           cluster_cols = TRUE, show_rownames = n <= 100, show_colnames = n <= 100,
                           fontsize_row = 5, fontsize_col = 5)
      } else {
        message("Heat map of ", n, " gene sets not drawn (more than max_heatmap = ", max_heatmap, ").")
      }
    }

    if(name_similarity && length(pathways) > 0){
      alignment_package <- if(requireNamespace("pwalign", quietly = TRUE)) "pwalign" else "Biostrings"
      .need(alignment_package, "(pwalign, or Biostrings before 2.72) for the alignment of gene-set names")
      pairwise_alignment <- getExportedValue(alignment_package, "pairwiseAlignment")
      message("Aligning the names of ", length(pathways), " gene sets...")
      scores <- .timed(parallel::mclapply(seq_along(pathways), function(j){
        pairwise_alignment(pathways, pathways[j], substitutionMatrix = NULL, scoreOnly = TRUE)
      }, mc.cores = .safe_cores(nCores)), "in the alignment of names")
      similarity_matrix <- t(do.call(cbind, scores))
      dimnames(similarity_matrix) <- list(pathways, pathways)
      distance_matrix <- max(similarity_matrix) - similarity_matrix
      result$name_similarity <- similarity_matrix

      if(write_files){
        .write_table(similarity_matrix, paste0(prefix,"_similarity_matrix_pairwiseAlignment.txt"))
        .write_table(distance_matrix, paste0(prefix,"_distance_matrix_pairwiseAlignment.txt"))
        if(write_xlsx_file){
          .write_xlsx(similarity_matrix, paste0(prefix,"_similarity_matrix_pairwiseAlignment.xlsx"))
          .write_xlsx(distance_matrix, paste0(prefix,"_distance_matrix_pairwiseAlignment.xlsx"))
        }
        plot_similarity(similarity_matrix, distance_matrix, "Gene-set names (pairwise alignment)")
        if(write_envir){.save_environment(environment(), paste0(prefix,"_distance_pairwiseAlignment.RData"))}
      }
    }

    if(gene_similarity && length(pathways) > 0){
      if(is.null(gmtFile)){stop("'gmtFile' is needed for the comparison by shared genes.", call. = FALSE)}
      pathway_list <- if(.is_gene_set_list(gmtFile)) gmtFile else gmtPathways(.resolve_gmt(gmtFile))
      missing <- setdiff(pathways, names(pathway_list))
      if(length(missing) > 0){
        stop(length(missing), " gene sets of the tables are not in 'gmtFile', for example: ", missing[1], call. = FALSE)
      }
      pathways_to_compare <- lapply(pathway_list[pathways], unique)
      genes <- unique(unlist(pathways_to_compare, use.names = FALSE))
      membership <- Matrix::sparseMatrix(i = rep(seq_along(pathways_to_compare), lengths(pathways_to_compare)),
                                         j = match(unlist(pathways_to_compare, use.names = FALSE), genes),
                                         x = 1, dims = c(length(pathways_to_compare), length(genes)))
      shared <- as.matrix(Matrix::tcrossprod(membership))
      sizes <- lengths(pathways_to_compare)
      similarity_matrix <- shared / (outer(sizes, sizes, "+") - shared)
      dimnames(similarity_matrix) <- list(pathways, pathways)
      result$gene_similarity <- similarity_matrix

      if(write_files){
        .write_table(similarity_matrix, paste0(prefix,"_similarity_matrix_shared_genes.txt"))
        if(write_xlsx_file){.write_xlsx(similarity_matrix, paste0(prefix,"_similarity_matrix_shared_genes.xlsx"))}
        plot_similarity(similarity_matrix, 1 - similarity_matrix, "Shared genes (Jaccard index)")
        if(write_envir){.save_environment(environment(), paste0(prefix,"_distance_shared_genes.RData"))}
      }
    }
    invisible(result)
}
