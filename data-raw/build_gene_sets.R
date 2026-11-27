# Builds the gene-set files of inst/extdata that come from Reactome and
# Human-GEM. Run from the package folder:
#   Rscript data-raw/build_gene_sets.R [folder with the downloaded files]
# Without the folder the files are downloaded to a temporary one.

reactome_url <- "https://reactome.org/download/current/"
reactome_files <- c("ReactomePathways.gmt.zip", "ReactomePathwaysRelation.txt")
reactome_version_url <- "https://reactome.org/ContentService/data/database/version"
human_gem_tag <- "v2.1.1"
human_gem_url <- paste0("https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/", human_gem_tag, "/model/")
human_gem_files <- c("Human-GEM.yml", "genes.tsv")

args <- commandArgs(trailingOnly = TRUE)
folder <- if(length(args) > 0) args[1] else tempfile("gene_sets_")
reactome_dir <- file.path(folder, "reactome")
human_gem_dir <- file.path(folder, "humangem")
dir.create(reactome_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(human_gem_dir, recursive = TRUE, showWarnings = FALSE)
fetch <- function(url, file){
  if(!file.exists(file)){utils::download.file(url, file, mode = "wb", quiet = TRUE)}
  invisible(file)
}
for(f in reactome_files){fetch(paste0(reactome_url, f), file.path(reactome_dir, f))}
fetch(reactome_version_url, file.path(reactome_dir, "version.txt"))
for(f in human_gem_files){fetch(paste0(human_gem_url, f), file.path(human_gem_dir, f))}

write_sets <- function(sets, description, file){
  lines <- vapply(names(sets), function(n) paste(c(n, description[[n]], sets[[n]]), collapse = "\t"), "")
  writeLines(lines, file)
  message(basename(file), ": ", length(sets), " gene sets, ", length(unique(unlist(sets))), " genes")
}

# Reactome: every human pathway below "Metabolism" (R-HSA-1430728)
reactome_version <- trimws(readLines(file.path(reactome_dir, "version.txt"), warn = FALSE)[1])
utils::unzip(file.path(reactome_dir, "ReactomePathways.gmt.zip"), exdir = reactome_dir)
fields <- strsplit(readLines(file.path(reactome_dir, "ReactomePathways.gmt")), "\t")
pathway_id <- vapply(fields, `[`, "", 2)
pathway_name <- vapply(fields, `[`, "", 1)
pathway_genes <- lapply(fields, function(f) unique(f[-(1:2)]))
relation <- utils::read.delim(file.path(reactome_dir, "ReactomePathwaysRelation.txt"), header = FALSE,
                              col.names = c("parent", "child"), stringsAsFactors = FALSE)
below <- "R-HSA-1430728"
repeat{
  more <- setdiff(relation$child[relation$parent %in% below], below)
  if(length(more) == 0){break}
  below <- c(below, more)
}
keep <- pathway_id %in% below & lengths(pathway_genes) > 0
stopifnot(!anyDuplicated(pathway_name[keep]))
reactome_sets <- stats::setNames(pathway_genes[keep], pathway_name[keep])
reactome_sets <- reactome_sets[order(names(reactome_sets))]
write_sets(reactome_sets, stats::setNames(pathway_id[keep], pathway_name[keep]),
           file.path("inst", "extdata", paste0("Reactome_v", reactome_version, "_metabolism.gmt")))

# Human-GEM: one gene set per subsystem, the genes of the rules of its reactions
lines <- readLines(file.path(human_gem_dir, "Human-GEM.yml"))
lines <- lines[seq(grep("^- reactions:", lines), grep("^- genes:", lines) - 1)]
reaction <- cumsum(grepl("^  - !!omap", lines))
rule_line <- grepl("^    - gene_reaction_rule:", lines)
rule <- stats::setNames(sub("^    - gene_reaction_rule: *", "", lines[rule_line]), reaction[rule_line])
subsystem_start <- which(grepl("^    - subsystem:", lines))
subsystems <- do.call(rbind, lapply(subsystem_start, function(i){
  j <- i + 1
  found <- character()
  while(grepl("^      - ", lines[j])){
    found <- c(found, sub("^      - *", "", lines[j]))
    j <- j + 1
  }
  if(length(found) == 0){return(NULL)}
  data.frame(reaction = reaction[i], subsystem = gsub("^[\"']|[\"']$", "", found), stringsAsFactors = FALSE)
}))
genes <- utils::read.delim(file.path(human_gem_dir, "genes.tsv"), stringsAsFactors = FALSE, quote = "")
symbol <- stats::setNames(genes$geneSymbols, genes$genes)
rule_genes <- lapply(rule, function(r) unique(regmatches(r, gregexpr("ENSG[0-9]+", r))[[1]]))
human_gem_sets <- lapply(split(subsystems$reaction, subsystems$subsystem), function(reactions){
  ids <- unique(unlist(rule_genes[as.character(reactions)], use.names = FALSE))
  found <- unname(symbol[ids])
  sort(unique(found[!is.na(found) & nzchar(found)]))
})
human_gem_sets <- human_gem_sets[lengths(human_gem_sets) > 0]
write_sets(human_gem_sets, stats::setNames(rep(paste("Human-GEM", human_gem_tag), length(human_gem_sets)), names(human_gem_sets)),
           file.path("inst", "extdata", paste0("Human-GEM_", human_gem_tag, "_subsystems.gmt")))
