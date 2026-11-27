#' Store and write the scores of one method
#'
#' Adds the score matrix to the Seurat object as the assay
#' `METABOLISM_<name>` and the mean score per cell type to
#' `obj@misc$scMetabCombnR` (see [metabolism_scores()]). Both tables are
#' written to disk only if `out.filepath` is given.
#'
#' @param obj Seurat object whose identities are the cell types, or
#'   SingleCellExperiment whose `colLabels()` are.
#' @param signature_exp Matrix or data frame with gene sets in rows and cells
#'   in columns. The columns are put in the order of the cells of `obj` by
#'   their names; if the names differ, they are matched by position, with a
#'   message.
#' @param out.filepath Output folder. Nothing is written if `NULL`.
#' @param out.filename Prefix of the output files; `name` if `NULL`.
#' @param name Label of the scoring method, appended to the file names.
#' @param ncores Not used. The tables are written with one thread.
#' @param write_xlsx_file Also write the tables as `.xlsx`.
#' @param write_envir Save the objects of the function to
#'   `<out.filename>_<name>_globalenvir.RData`.
#' @return The object with the scores added.
#' @export
save_results <- function(obj, signature_exp, out.filepath = NULL, out.filename = NULL, name = "output", ncores = 1, write_xlsx_file = F, write_envir = F){
  signature_exp <- .align_scores(obj, signature_exp)
  obj <- .store_scores(obj, signature_exp, name)
  write_files <- !is.null(out.filepath)
  if(is.null(out.filename)){out.filename <- name}

  if(write_files){
    message("Writing the scores to ", file.path(out.filepath, paste0(out.filename, "_", name, ".txt")))
    .write_table(signature_exp, file.path(out.filepath,paste0(out.filename,"_",name,".txt")))
    if(write_xlsx_file){.write_xlsx(signature_exp, file.path(out.filepath,paste0(out.filename,"_",name,".xlsx")))}
  }

  labels <- .cell_labels(obj)
  if(length(labels) > 0){
    grp <- .group_codes(labels)
    signature_exp_collapsed <- as.matrix(signature_exp %*% .indicator(grp$codes, length(grp$groups))) /
      rep(grp$size, each = nrow(signature_exp))
    dimnames(signature_exp_collapsed) <- list(rownames(signature_exp), grp$groups)
    signature_exp_collapsed <- as.data.frame(signature_exp_collapsed, check.names = FALSE)
    info <- .get_info(obj)
    info$results[[name]]$score_collapsed_cell_type <- signature_exp_collapsed
    obj <- .set_info(obj, info)
    if(write_files){
      collapsed_file <- file.path(out.filepath,paste0(tools::file_path_sans_ext(out.filename),"_",name,"_cell_types_collapsed"))
      message("Writing the mean scores per cell type to ", collapsed_file, ".txt")
      .write_table(signature_exp_collapsed, paste0(collapsed_file, ".txt"))
      if(write_xlsx_file){.write_xlsx(signature_exp_collapsed, paste0(collapsed_file, ".xlsx"))}
    }
  }

  if(write_envir && write_files){
    .save_environment(environment(), file.path(out.filepath,paste0(out.filename,"_",name,"_globalenvir.RData")))
  }

  return(obj)
}
