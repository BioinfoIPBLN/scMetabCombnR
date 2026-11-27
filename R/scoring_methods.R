#' Per-cell gene-set scores
#'
#' Thin wrappers around VISION, AUCell and GSVA (ssGSEA and GSVA), as used by
#' scMetabolism, and around UCell. Sparse matrices are passed on as they are
#' to VISION, UCell and ssGSEA; `gsva_funct()` converts the matrix to a dense
#' one.
#'
#' `vision_funct()` scales the counts of each cell to the median library size
#' and runs the scoring step of VISION (`calcSignatureScores()`). scMetabolism
#' runs the whole `analyze()`, which also computes a latent space, projections
#' and autocorrelations; the scores do not depend on them and are the same.
#' The cells are not pooled, so there is one score per cell for any number of
#' cells. VISION uses the genes detected in at least 0.1% of the cells and
#' leaves out the gene sets with fewer than 5 of them.
#'
#' AUCell scores a gene set by the share of its genes among the `aucMaxRank`
#' highest-ranked genes of the cell. Genes that are not detected in a cell are
#' ranked at random, so the window should not be larger than the number of
#' genes detected in most cells; `aucell_funct()` reports how many cells fall
#' short and warns if it is more than half. `aucMaxRank = "auto"` sets the
#' window from the data in that way. A narrower window makes the scores
#' follow the number of detected genes less, and makes them depend more on
#' the other genes of the cell: when many genes go up in one condition, the
#' genes of a set can fall out of the window without having changed. In data
#' of resting and activated T cells the score of the TCA cycle went down with
#' the automatic window, while the genes of the set went up on the summed
#' counts ([pseudobulk_contrast()]). The cells are ranked and scored
#' in blocks of 2,000, each with a seed taken from R's random number
#' generator, so `set.seed()` before the call makes the AUCell scores
#' reproducible, whatever the number of cores, and the ranks of all cells are
#' never held in memory at once. AUCell leaves out the gene sets with less
#' than 20% of their genes in the matrix. Each block is converted to a dense matrix
#' (about 0.6 GB for 38,000 genes) before it is ranked: forked processes that
#' read blocks of a sparse matrix through DelayedArray can wait forever when
#' the R session has used several threads before, for example in
#' `data.table::fread()`.
#'
#' UCell scores a gene set from the ranks of its genes among the `maxRank`
#' highest-ranked genes of the cell, with ties given their mean rank, so its
#' scores have no random part. `ucell_funct()` keeps the defaults of UCell:
#' genes of a gene set that are not in the matrix count as not expressed.
#' UCell reads a gene that ends in `-` as a gene expected to be low; gene
#' symbols do not end that way.
#'
#' The Poisson kernel of GSVA is meant for integer counts. `gsva_funct()` uses
#' it only if all values are whole numbers and the Gaussian kernel otherwise.
#'
#' The ssGSEA and GSVA scores of single cells follow the number of genes
#' detected in the cell (Noureen et al. 2022); check them with
#' [score_diagnostics()].
#'
#' @param countexp2 Expression matrix (dense or sparse) or data frame with
#'   genes in rows and cells in columns.
#' @param ncores Number of cores.
#' @param gmtFile Path to a GMT file with the gene sets.
#' @param aucMaxRank Number of highest-ranked genes of each cell that AUCell
#'   looks at. If `NULL`, the default of AUCell: 5% of the genes of the matrix.
#'   `"auto"` takes the number of genes that 90% of the cells have detected,
#'   if that is smaller than the default, and never fewer than 50.
#' @param kcdf Kernel of GSVA, `"Poisson"` or `"Gaussian"`. If `NULL`, chosen
#'   from the data as described above.
#' @param maxRank Number of highest-ranked genes of each cell that UCell
#'   looks at. It has to be at least the size of the largest gene set.
#' @return A matrix with gene sets in rows and cells in columns.
#' @references Noureen N, Ye Z, Chen Y, Wang X, Zheng S (2022).
#'   Signature-scoring methods developed for bulk samples are not adequate for
#'   cancer single-cell RNA sequencing data. eLife 11:e71994.
#'
#'   Andreatta M, Carmona SJ (2021). UCell: robust and scalable single-cell
#'   gene signature scoring. Comput Struct Biotechnol J 19:3796-3798.
#' @name scoring_methods
NULL

.auto_window <- function(detected, n_genes, share = 0.1){
  by_cells <- as.integer(floor(stats::quantile(detected, share, names = FALSE)))
  min(as.integer(ceiling(0.05 * n_genes)), max(50L, by_cells))
}

.score_input <- function(x){
  if(is.data.frame(x)){x <- as.matrix(x)}
  x
}

#' @rdname scoring_methods
#' @export
vision_funct <- function(countexp2,ncores,gmtFile){
    .need("VISION", "for the VISION scores (remotes::install_github(\"YosefLab/VISION\"))")
    countexp2 <- .score_input(countexp2)

    n.umi <- Matrix::colSums(countexp2)
    scaled_counts <- Matrix::t(Matrix::t(countexp2) / n.umi) * median(n.umi)
    vis <- VISION::Vision(scaled_counts, signatures = gmtFile, pool = FALSE)
    old <- options(mc.cores = ncores)
    on.exit(options(old), add = TRUE)
    vis <- VISION::calcSignatureScores(vis, sig_gene_importance = FALSE)

    as.matrix(t(vis@SigScores))
}

#' @rdname scoring_methods
#' @export
aucell_funct <- function(countexp2,ncores,gmtFile,aucMaxRank = NULL){
    countexp2 <- .score_input(countexp2)
    detected <- Matrix::colSums(countexp2 > 0)
    if(identical(aucMaxRank, "auto")){
      aucMaxRank <- .auto_window(detected, nrow(countexp2))
    } else if(is.null(aucMaxRank)){
      aucMaxRank <- ceiling(0.05 * nrow(countexp2))
    } else if(!is.numeric(aucMaxRank) || length(aucMaxRank) != 1 || is.na(aucMaxRank) || aucMaxRank < 1){
      stop("'aucMaxRank' must be a number, \"auto\" or NULL.", call. = FALSE)
    }
    short <- mean(detected < aucMaxRank)
    message(sprintf("AUCell looks at the %d highest-ranked genes of each cell; %.0f%% of the cells have fewer detected genes (median %d).",
                    as.integer(aucMaxRank), 100 * short, as.integer(median(detected))))
    if(short > 0.5){
      warning("More than half of the cells have fewer detected genes than 'aucMaxRank' (", aucMaxRank,
              "), so part of each AUCell score comes from genes ranked at random. Consider a smaller 'aucMaxRank'.",
              call. = FALSE)
    }

    geneSets <- GSEABase::getGmt(gmtFile)
    chunks <- split(seq_len(ncol(countexp2)), ceiling(seq_len(ncol(countexp2)) / 2000))
    seeds <- sample.int(.Machine$integer.max, length(chunks))
    score_chunk <- function(k){
      .with_seed(seeds[k], {
        rankings <- AUCell::AUCell_buildRankings(as.matrix(countexp2[, chunks[[k]], drop = FALSE]),
                                                 plotStats = FALSE, verbose = FALSE)
        as.matrix(AUCell::getAUC(AUCell::AUCell_calcAUC(geneSets, rankings, aucMaxRank = aucMaxRank,
                                                        verbose = FALSE)))
      })
    }
    cores <- min(.safe_cores(ncores), length(chunks))
    parts <- if(cores > 1L){
      parallel::mclapply(seq_along(chunks), score_chunk, mc.cores = cores)
    } else {
      lapply(seq_along(chunks), score_chunk)
    }
    failed <- !vapply(parts, is.matrix, logical(1))
    if(any(failed)){
      stop("AUCell failed in ", sum(failed), " of ", length(parts), " parallel jobs: ",
           paste(utils::head(unique(unlist(lapply(parts[failed], as.character))), 1), collapse = ""), call. = FALSE)
    }
    do.call(cbind, parts)
}

#' @rdname scoring_methods
#' @export
ucell_funct <- function(countexp2,ncores,gmtFile,maxRank = 1500){
    .need("UCell", "for the UCell scores")
    countexp2 <- .score_input(countexp2)
    gene_sets <- gmtPathways(gmtFile)
    largest <- max(lengths(gene_sets))
    if(largest > maxRank){
      stop("UCell needs 'maxRank' (", maxRank, ") to be at least the size of the largest gene set (", largest, ").",
           call. = FALSE)
    }
    scores <- UCell::ScoreSignatures_UCell(countexp2, features = gene_sets, maxRank = maxRank,
                                           ncores = .safe_cores(ncores), name = "")
    scores <- t(as.matrix(scores))
    colnames(scores) <- colnames(countexp2)
    scores
}

#' @rdname scoring_methods
#' @export
ssgsea_funct <- function(countexp2,ncores,gmtFile){
    countexp2 <- .score_input(countexp2)

    geneSets <- GSEABase::getGmt(gmtFile)
    ssgsea_param <- GSVA::ssgseaParam(
      exprData = countexp2,
      geneSets = geneSets
    )
    gsva_es <- GSVA::gsva(
      param = ssgsea_param,
      BPPARAM = BiocParallel::MulticoreParam(workers = ncores)
    )

    as.matrix(gsva_es)
}

#' @rdname scoring_methods
#' @export
gsva_funct <- function(countexp2,ncores,gmtFile,kcdf = NULL){
    countexp2 <- as.matrix(countexp2)
    if(is.null(kcdf)){
      kcdf <- if(all(countexp2 == round(countexp2))) "Poisson" else "Gaussian"
    }
    message("GSVA kernel: ", kcdf)

    geneSets <- GSEABase::getGmt(gmtFile)
    gsva_param <- GSVA::gsvaParam(
      exprData = countexp2,
      geneSets = geneSets,
      kcdf = kcdf
    )
    gsva_es <- GSVA::gsva(
      param = gsva_param,
      BPPARAM = BiocParallel::MulticoreParam(workers = ncores)
    )

    as.matrix(gsva_es)
}

.score_cells <- function(method, x, ncores, gmtFile, aucMaxRank = NULL, ucellMaxRank = 1500){
  switch(method,
         VISION = vision_funct(x, ncores, gmtFile),
         AUCell = aucell_funct(x, ncores, gmtFile, aucMaxRank = aucMaxRank),
         UCell = ucell_funct(x, ncores, gmtFile, maxRank = ucellMaxRank),
         ssGSEA = ssgsea_funct(x, ncores, gmtFile),
         gsva = gsva_funct(x, ncores, gmtFile),
         stop("Unknown scoring method: ", method, call. = FALSE))
}
