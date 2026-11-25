#' Read gene sets from a GMT file
#'
#' @param gmt.file Path to a GMT file.
#' @return A named list with one character vector of gene symbols per gene
#'   set.
#' @export
gmtPathways <- function(gmt.file){
    pathwayLines <- strsplit(readLines(gmt.file), "\t")
    pathways <- lapply(pathwayLines, tail, -2)
    names(pathways) <- sapply(pathwayLines, head, 1)
    pathways
}

#' Count how many gene sets contain each gene
#'
#' Gives the gene weights of the pathway activity of Xiao et al. (2019): the
#' weight of a gene is the reciprocal of the number of gene sets it belongs to.
#'
#' @param gmtFile Path to a GMT file.
#' @param overlapgenes Character vector with the genes to consider, usually the
#'   genes of the expression matrix that appear in any gene set.
#' @return A data frame with one row per gene and a column `num` with the
#'   number of gene sets that contain it.
#' @export
num_of_pathways <- function (gmtFile, overlapgenes){
    pathways <- gmtPathways(gmtFile)
    pathway_names <- names(pathways)
    filter_pathways <- list()
    for (p in pathway_names){
        genes <- pathways[[p]]
        common_genes <- intersect(genes, overlapgenes)
        if(length(common_genes >=  5)){
            filter_pathways[[p]] <- common_genes
        }
    }
    all_genes <- unique(as.vector(unlist(filter_pathways)))
    gene_times <- data.frame(num = rep(0, length(all_genes)), 
        row.names = all_genes)
    for (p in pathway_names){
        for (g in filter_pathways[[p]]){
            gene_times[g, "num"] = gene_times[g, "num"] + 1
        }
    }
    gene_times
}

.resolve_gmt <- function(metabolism.type){
  if(metabolism.type == "KEGG"){
    gmtFile <- system.file("extdata", "KEGG_metabolism_nc.gmt", package = "scMetabCombnR")
  } else if(metabolism.type == "REACTOME"){
    gmtFile <- system.file("extdata", "REACTOME_metabolism.gmt", package = "scMetabCombnR")
  } else if(metabolism.type == "CP"){
    stop("The MSigDB C2 canonical pathways collection is not bundled with scMetabCombnR. ",
         "Download c2.cp.<version>.Hs.symbols.gmt from https://www.gsea-msigdb.org/gsea/msigdb ",
         "and pass its path as 'metabolism.type'.", call. = FALSE)
  } else if(endsWith(metabolism.type,".gmt")){
    gmtFile <- metabolism.type
  } else {
    stop("'metabolism.type' must be \"KEGG\", \"REACTOME\" or the path to a .gmt file.", call. = FALSE)
  }
  if(!file.exists(gmtFile)){
    stop("GMT file not found: ", gmtFile, call. = FALSE)
  }
  gmtFile
}
