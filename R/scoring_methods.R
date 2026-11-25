#' Per-cell gene-set scores
#'
#' Thin wrappers around VISION, AUCell and GSVA (ssGSEA and GSVA), as used by
#' scMetabolism.
#'
#' @param countexp2 Expression matrix or data frame with genes in rows and
#'   cells in columns.
#' @param ncores Number of cores.
#' @param gmtFile Path to a GMT file with the gene sets.
#' @return A data frame with gene sets in rows and cells in columns.
#' @name scoring_methods
NULL

#' @rdname scoring_methods
#' @export
vision_funct <- function(countexp2,ncores,gmtFile){
    suppressMessages(library(VISION,quiet = T,warn.conflicts = F))
    suppressMessages(library(BiocParallel,quiet = T,warn.conflicts = F))
    
    n.umi <- colSums(countexp2)
    scaled_counts <- t(t(countexp2) / n.umi) * median(n.umi)
    vis <- Vision(scaled_counts, signatures = gmtFile)
    options(mc.cores = ncores)
    vis <- analyze(vis)
    signature_exp <- data.frame(t(vis@SigScores))

    return(signature_exp)
}

#' @rdname scoring_methods
#' @export
aucell_funct <- function(countexp2,ncores,gmtFile){
    suppressMessages(library(AUCell,quiet = T,warn.conflicts = F))
    suppressMessages(library(GSEABase,quiet = T,warn.conflicts = F))
    suppressMessages(library(BiocParallel,quiet = T,warn.conflicts = F))
    
    cells_rankings <- AUCell_buildRankings(as.matrix(countexp2),
                                           BPPARAM = MulticoreParam(workers = ncores),
                                           plotStats = F)
    geneSets <- getGmt(gmtFile)
    cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings)
    signature_exp <- data.frame(getAUC(cells_AUC))
    
    return(signature_exp)
}

#' @rdname scoring_methods
#' @export
ssgsea_funct <- function(countexp2,ncores,gmtFile){
    suppressMessages(library(GSVA,quiet = T,warn.conflicts = F))
    suppressMessages(library(GSEABase,quiet = T,warn.conflicts = F))
    suppressMessages(library(BiocParallel,quiet = T,warn.conflicts = F))
    
    geneSets <- getGmt(gmtFile)
    ssgsea_param <- ssgseaParam(
      exprData = as.matrix(countexp2),
      geneSets = geneSets
    )
    gsva_es <- gsva(
      param = ssgsea_param,
      BPPARAM = MulticoreParam(workers = ncores)
    )
    signature_exp <- data.frame(gsva_es)

    return(signature_exp)
}

#' @rdname scoring_methods
#' @export
gsva_funct <- function(countexp2,ncores,gmtFile){
    suppressMessages(library(GSVA,quiet = T,warn.conflicts = F))
    suppressMessages(library(GSEABase,quiet = T,warn.conflicts = F))
    suppressMessages(library(BiocParallel,quiet = T,warn.conflicts = F))

    geneSets <- getGmt(gmtFile)
    gsva_param <- gsvaParam(
      exprData = as.matrix(countexp2),
      geneSets = geneSets,
      kcdf = "Poisson"
    )
    gsva_es <- gsva(
      param = gsva_param,
      BPPARAM = MulticoreParam(workers = ncores)
    )
    signature_exp <- data.frame(gsva_es)

    return(signature_exp)
}
