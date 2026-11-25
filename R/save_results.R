#' Store and write the scores of one method
#'
#' Adds the score matrix to `obj@assays$METABOLISM$score`, writes it to disk,
#' and does the same for the mean score per cell type
#' (`score_collapsed_cell_type`).
#'
#' @param obj Seurat object whose identities are the cell types.
#' @param signature_exp Data frame with gene sets in rows and cells in
#'   columns.
#' @param out.filepath Output folder; the working directory if `NULL`.
#' @param out.filename Prefix of the output files; `name` if `NULL`.
#' @param name Label of the scoring method, appended to the file names.
#' @param ncores Number of threads used to write the tables.
#' @param write_xlsx_file Also write the tables as `.xlsx`.
#' @param write_envir Copy the objects of the function to the global
#'   environment and save the workspace.
#' @return The Seurat object with the scores added.
#' @export
save_results <- function(obj, signature_exp, out.filepath = NULL, out.filename = NULL, name = "output", ncores, write_xlsx_file = F, write_envir = F){
  ## Save the metabolic score on the Seurat object
  obj@assays$METABOLISM$score <- signature_exp
  cat("\n\nMatrix with metabolic scores has been added to the Seurat object!\n\n")

  ## Save the output if output path or filename have been provided:
  suppressMessages(library(Seurat,quiet = T,warn.conflicts = F))
  suppressMessages(library(data.table,quiet = T,warn.conflicts = F))
  if(is.null(out.filepath)){
        cat("You did not provide folder to save the results, check out the parameter 'out.filepath'")
        out.filepath <- getwd(); cat(paste0("Setting it to...",out.filepath)) 
  }
  if(is.null(out.filename)){
        cat("You did not provide file name to save the results, check out the parameter 'out.filename'")
        out.filename <- name; cat(paste0("Setting it to...",out.filename)) 
  }

  cat(paste0("Matrix with metabolic scores is being written in ",out.filepath,"/",out.filename,".txt\n"))
  dir.create(out.filepath,recursive = T,showWarnings = F)
  fwrite(x = signature_exp, file = file.path(out.filepath,paste0(out.filename,"_",name,".txt")),nThread = ncores,row.names = T,quote = F, dateTimeAs = "write.csv")
  if(write_xlsx_file){
    openxlsx::write.xlsx(as.data.frame(signature_exp), file.path(out.filepath,paste0(out.filename,"_",name,".xlsx")),rowNames = TRUE)
    }
   
  ## Collapsing per cell type
  if(length(Idents(obj)) > 0){
        cat(paste0("Detected cell types information in Idents(obj)... ",length(Idents(obj))," cells"))
        signature_exp_collapsed0 <- signature_exp
        colnames(signature_exp_collapsed0) <- as.character(Idents(obj))
        signature_exp_collapsed <- as.data.frame(sapply(unique(colnames(signature_exp_collapsed0)),function(x){rowMeans(signature_exp_collapsed0[,colnames(signature_exp_collapsed0) %in% x])}))
        obj@assays$METABOLISM$score_collapsed_cell_type <- signature_exp_collapsed
        cat("\n\nMatrix with metabolic scores collapsed per cell type has been added to the Seurat object!\n\n")
        cat(paste0("\nMatrix with metabolic scores collapsed at cell type level is being written in ",out.filepath,"\n"))
        fwrite(x = signature_exp_collapsed, file = file.path(out.filepath,paste0(tools::file_path_sans_ext(out.filename),"_",name,"_cell_types_collapsed.txt")),nThread = ncores,row.names = T,quote = F, dateTimeAs = "write.csv")
        if(write_xlsx_file){openxlsx::write.xlsx(as.data.frame(signature_exp_collapsed), file.path(out.filepath,paste0(tools::file_path_sans_ext(out.filename),"_",name,"_cell_types_collapsed.xlsx")),rowNames = TRUE)}
  }

  ## Saving envir:
  if(write_envir){
        cat("Also saving the R environment...")
        conflicts <- intersect(ls(envir = environment()), ls(envir = .GlobalEnv))
        if(length(conflicts) > 0){warning("The following objects will be overwritten in the global environment: ", paste(conflicts, collapse = ", "))}
        list2env(as.list(environment()), envir = .GlobalEnv); save.image(file.path(out.filepath,paste0(out.filename,"_",name,"_globalenvir.RData")))
  }
  
  return(obj)
}
