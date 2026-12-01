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

#' Write gene sets to a GMT file
#'
#' The counterpart of [gmtPathways()]. Every function of the package that
#' takes gene sets also accepts a named list directly; `write_gmt()` is for
#' keeping the file.
#'
#' @param gene_sets Named list with one character vector of gene symbols per
#'   gene set.
#' @param file Path of the GMT file; a temporary file by default.
#' @param description Text of the second column of the file: one value for
#'   all gene sets, or one per gene set.
#' @return The path of the file.
#' @examples
#' sets <- list(GLYCOLYSIS_SHORT = c("HK2", "PFKP", "PKM", "LDHA"),
#'              TCA_SHORT = c("CS", "IDH2", "OGDH", "SDHA", "MDH2"))
#' file <- write_gmt(sets)
#' gmtPathways(file)
#' @export
write_gmt <- function(gene_sets, file = tempfile(fileext = ".gmt"), description = "na"){
  if(!is.list(gene_sets) || is.data.frame(gene_sets) || is.null(names(gene_sets)) || length(gene_sets) == 0){
    stop("'gene_sets' must be a named list with one character vector of genes per gene set.", call. = FALSE)
  }
  set_names <- names(gene_sets)
  if(anyNA(set_names) || any(!nzchar(set_names)) || anyDuplicated(set_names)){
    stop("The gene sets need unique names.", call. = FALSE)
  }
  if(any(grepl("[\t\n]", set_names))){
    stop("The names of the gene sets must not contain tabs or line breaks.", call. = FALSE)
  }
  if(!length(description) %in% c(1L, length(gene_sets))){
    stop("'description' needs one value, or one per gene set.", call. = FALSE)
  }
  description <- rep_len(as.character(description), length(gene_sets))
  lines <- vapply(seq_along(gene_sets), function(i){
    genes <- unique(as.character(gene_sets[[i]]))
    genes <- genes[!is.na(genes) & nzchar(genes)]
    paste(c(set_names[i], description[i], genes), collapse = "\t")
  }, character(1))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file)
  file
}

#' Gene sets of MSigDB as a GMT file
#'
#' Writes a collection of the Molecular Signatures Database to a GMT file
#' with gene symbols, through the msigdbr package. The gene sets of MSigDB
#' have their own licence terms (<https://www.gsea-msigdb.org>); they are not
#' part of this package.
#'
#' @param collection Collection of MSigDB, for example `"H"` (hallmark) or
#'   `"C2"` (curated gene sets).
#' @param subcollection One or several subcollections, for example
#'   `"CP:REACTOME"`. A name without a colon also selects the subcollections
#'   below it: `"CP"` stands for all canonical pathways (BioCarta, KEGG, PID,
#'   Reactome, WikiPathways). `NULL` takes the whole collection.
#' @param species Species, as understood by `msigdbr::msigdbr()`. For another
#'   species than human, msigdbr gives the orthologues of the human gene
#'   sets.
#' @param file Path of the GMT file; a temporary file by default.
#' @param ... Further arguments of `msigdbr::msigdbr()`, for example
#'   `db_species = "MM"` for the mouse collections of MSigDB.
#' @return The path of the file, to be passed as `metabolism.type` or
#'   `gmtFile`.
#' @examples
#' \dontrun{
#' reactome <- msigdb_gmt("C2", "CP:REACTOME")
#' obj <- sc.compute.activity.score(obj, metabolism.type = reactome)
#' mouse_reactome <- msigdb_gmt("C2", "CP:REACTOME", species = "Mus musculus")
#' mouse_hallmark <- msigdb_gmt("MH", species = "Mus musculus", db_species = "MM")
#' }
#' @export
msigdb_gmt <- function(collection = "C2", subcollection = NULL, species = "Homo sapiens",
                       file = tempfile(fileext = ".gmt"), ...){
  .need("msigdbr", "to get gene sets from MSigDB")
  msigdbr <- getExportedValue("msigdbr", "msigdbr")
  table <- if("collection" %in% names(formals(msigdbr))){
    msigdbr(species = species, collection = collection, ...)
  } else {
    msigdbr(species = species, category = collection, ...)
  }
  table <- as.data.frame(table, stringsAsFactors = FALSE)
  if(nrow(table) == 0){
    stop("msigdbr returned no gene sets for collection '", collection, "'.", call. = FALSE)
  }
  if(!is.null(subcollection)){
    column <- intersect(c("gs_subcollection", "gs_subcat"), colnames(table))[1]
    available <- unique(as.character(table[[column]]))
    matches <- lapply(subcollection, function(s) available[available == s | startsWith(available, paste0(s, ":"))])
    if(any(lengths(matches) == 0)){
      stop("Not a subcollection of ", collection, ": ", paste(subcollection[lengths(matches) == 0], collapse = ", "),
           ". Available: ", paste(sort(available[nzchar(available)]), collapse = ", "), call. = FALSE)
    }
    table <- table[table[[column]] %in% unlist(matches), , drop = FALSE]
  }
  write_gmt(split(table$gene_symbol, table$gs_name), file, description = paste("MSigDB", collection))
}

.bundled_sets <- function(){
  data.frame(
    keyword = c("REACTOME", "REACTOME_METABOLISM", "HUMAN_GEM"),
    file = c("REACTOME_metabolism.gmt", "Reactome_v98_metabolism.gmt", "Human-GEM_v2.1.1_subsystems.gmt"),
    content = c("82 metabolic pathways of Reactome, as distributed with scMetabolism",
                "All human pathways below 'Metabolism' in Reactome release 98",
                "Subsystems of Human-GEM 2.1.1, each with the genes of its reactions"),
    licence = c("CC0", "CC0", "CC BY 4.0"),
    stringsAsFactors = FALSE)
}

#' Gene sets that come with the package
#'
#' The keywords can be given as `metabolism.type` of
#' [sc.compute.activity.score()] or as `gmtFile` of the other functions.
#' `data-raw/build_gene_sets.R` in the source of the package builds the
#' Reactome release and the Human-GEM file from the downloads of the two
#' projects.
#'
#' @return A data frame with one row per collection: `keyword`, `n_gene_sets`,
#'   `content`, `licence` and `path`.
#' @references Milacic M, Beavers D, Conley P, et al. (2024). The Reactome
#'   Pathway Knowledgebase 2024. Nucleic Acids Res 52:D672-D678.
#'
#'   Robinson JL, Kocabas P, Wang H, et al. (2020). An atlas of human
#'   metabolism. Sci Signal 13:eaaz1482.
#' @examples
#' bundled_gene_sets()[, 1:4]
#' @export
bundled_gene_sets <- function(){
  sets <- .bundled_sets()
  sets$path <- system.file("extdata", sets$file, package = "scMetabCombnR")
  sets$n_gene_sets <- vapply(sets$path, function(f) length(readLines(f)), integer(1), USE.NAMES = FALSE)
  sets[, c("keyword", "n_gene_sets", "content", "licence", "path")]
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
#' @keywords internal
num_of_pathways <- function (gmtFile, overlapgenes){
    pathways <- gmtPathways(gmtFile)
    pathways <- pathways[match(names(pathways), names(pathways))]
    counts <- .sets_per_gene(.genes_per_set(pathways, overlapgenes))
    data.frame(num = as.numeric(counts), row.names = names(counts))
}

.resolve_gmt <- function(metabolism.type){
  if(is.list(metabolism.type) && !is.data.frame(metabolism.type)){
    return(write_gmt(metabolism.type))
  }
  bundled <- .bundled_sets()
  choices <- paste0("one of ", paste0("\"", bundled$keyword, "\"", collapse = ", "),
                    ", the path to a .gmt file or a named list of gene sets")
  if(!is.character(metabolism.type) || length(metabolism.type) != 1 || is.na(metabolism.type)){
    stop("The gene sets must be ", choices, ".", call. = FALSE)
  }
  if(metabolism.type %in% bundled$keyword){
    gmtFile <- system.file("extdata", bundled$file[match(metabolism.type, bundled$keyword)], package = "scMetabCombnR")
  } else if(metabolism.type == "KEGG"){
    stop("The KEGG gene sets are no longer distributed with scMetabCombnR, because KEGG does not allow its data to be ",
         "redistributed. msigdb_gmt(\"C2\", \"CP:KEGG_LEGACY\") and msigdb_gmt(\"C2\", \"CP:KEGG_MEDICUS\") write the KEGG ",
         "gene sets of MSigDB to a .gmt file; a .gmt file of your own can be passed as well.", call. = FALSE)
  } else if(metabolism.type == "CP"){
    stop("The canonical pathways of MSigDB are not distributed with scMetabCombnR. ",
         "msigdb_gmt(\"C2\", \"CP\") writes them to a .gmt file, or download c2.cp.<version>.Hs.symbols.gmt ",
         "from https://www.gsea-msigdb.org/gsea/msigdb and pass its path.", call. = FALSE)
  } else if(endsWith(metabolism.type,".gmt")){
    gmtFile <- metabolism.type
  } else {
    stop("The gene sets must be ", choices, ".", call. = FALSE)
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
    if(sum(sizes$n_detected) == 0){
      stop("None of the genes of the gene sets are in the data. ",
           "Check that both use gene symbols of the same species.", call. = FALSE)
    }
    stop("No gene set has between ", min.genes, " and ", max.genes, " detected genes.", call. = FALSE)
  }
  filtered <- tempfile(fileext = ".gmt")
  writeLines(lines[sizes$kept], filtered)
  list(file = filtered, sizes = sizes)
}
