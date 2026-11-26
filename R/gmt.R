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
    pathways <- pathways[match(names(pathways), names(pathways))]
    counts <- .sets_per_gene(.genes_per_set(pathways, overlapgenes))
    data.frame(num = as.numeric(counts), row.names = names(counts))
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

.filter_gmt <- function(gmtFile, detected_genes, min.genes, max.genes){
  lines <- readLines(gmtFile)
  fields <- strsplit(lines, "\t")
  names_sets <- vapply(fields, `[`, character(1), 1)
  if(anyDuplicated(names_sets)){
    stop("The GMT file has repeated gene-set names, for example: ",
         names_sets[duplicated(names_sets)][1], call. = FALSE)
  }
  genes <- lapply(fields, function(f) unique(f[-(1:2)]))
  sizes <- data.frame(gene_set = names_sets, n_genes = lengths(genes),
                      n_detected = vapply(genes, function(g) sum(g %in% detected_genes), numeric(1)),
                      stringsAsFactors = FALSE)
  sizes$kept <- sizes$n_detected >= min.genes & sizes$n_detected <= max.genes
  if(!any(sizes$kept)){
    stop("No gene set has between ", min.genes, " and ", max.genes, " detected genes.", call. = FALSE)
  }
  filtered <- tempfile(fileext = ".gmt")
  writeLines(lines[sizes$kept], filtered)
  list(file = filtered, sizes = sizes)
}
