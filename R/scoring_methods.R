#' Per-cell gene-set scores
#'
#' Thin wrappers around VISION, AUCell and GSVA (ssGSEA and GSVA), as used by
#' scMetabolism. Sparse matrices are passed on as they are to VISION, AUCell
#' and ssGSEA. GSVA with the Poisson kernel gives different scores for sparse
#' and dense input, so `gsva_funct()` converts the matrix to a dense one.
#'
#' @param countexp2 Expression matrix (dense or sparse) or data frame with
#'   genes in rows and cells in columns.
#' @param ncores Number of cores.
#' @param gmtFile Path to a GMT file with the gene sets.
#' @return A matrix with gene sets in rows and cells in columns.
#' @name scoring_methods
NULL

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
    vis <- VISION::Vision(scaled_counts, signatures = gmtFile)
    old <- options(mc.cores = ncores)
    on.exit(options(old), add = TRUE)
    vis <- VISION::analyze(vis)

    as.matrix(t(vis@SigScores))
}

#' @rdname scoring_methods
#' @export
aucell_funct <- function(countexp2,ncores,gmtFile){
    countexp2 <- .score_input(countexp2)

    cells_rankings <- AUCell::AUCell_buildRankings(countexp2,
                                                   BPPARAM = BiocParallel::MulticoreParam(workers = ncores),
                                                   plotStats = F)
    geneSets <- GSEABase::getGmt(gmtFile)
    cells_AUC <- AUCell::AUCell_calcAUC(geneSets, cells_rankings)

    as.matrix(AUCell::getAUC(cells_AUC))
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
gsva_funct <- function(countexp2,ncores,gmtFile){
    countexp2 <- as.matrix(countexp2)

    geneSets <- GSEABase::getGmt(gmtFile)
    gsva_param <- GSVA::gsvaParam(
      exprData = countexp2,
      geneSets = geneSets,
      kcdf = "Poisson"
    )
    gsva_es <- GSVA::gsva(
      param = gsva_param,
      BPPARAM = BiocParallel::MulticoreParam(workers = ncores)
    )

    as.matrix(gsva_es)
}

.score_cells <- function(method, x, ncores, gmtFile){
  switch(method,
         VISION = vision_funct(x, ncores, gmtFile),
         AUCell = aucell_funct(x, ncores, gmtFile),
         ssGSEA = ssgsea_funct(x, ncores, gmtFile),
         gsva = gsva_funct(x, ncores, gmtFile),
         stop("Unknown scoring method: ", method, call. = FALSE))
}
