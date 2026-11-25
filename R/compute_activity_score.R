#' Per-cell pathway scores and permutation p-values per cell type
#'
#' Scores every gene set in every cell with VISION, AUCell, ssGSEA or GSVA
#' (as scMetabolism does), averages the scores per cell type, and attaches a
#' permutation p-value to every gene set and cell type.
#'
#' The p-values do not come from the scores. They come from the pathway
#' activity of Xiao et al. (2019), computed on the expression matrix: the
#' weighted mean, over the genes of the set, of the mean expression of each
#' gene in the cell type relative to its average across cell types. The
#' cell-type labels are shuffled `num.permut` times and the p-value is the
#' fraction of shuffles with a more extreme activity, on the side of the
#' observed value. The same test is therefore run whichever scoring method is
#' chosen, and the results differ between methods only through the random
#' shuffles.
#'
#' The expression matrix is the `counts` of the `RNA` assay, used as it is.
#' To follow Xiao et al. (2019), build the object from the matrix written by
#' [sc.normalize()].
#'
#' @param obj Seurat object whose identities (`Idents()`) are the cell types.
#' @param method `"VISION"`, `"AUCell"`, `"ssGSEA"`, `"gsva"`, or
#'   `"combined"` to run VISION, AUCell and ssGSEA one after the other.
#' @param imputation Impute the matrix with [alra()] before scoring.
#' @param ncores Number of cores for the scores.
#' @param metabolism.type `"KEGG"` (85 metabolic pathways), `"REACTOME"` (82
#'   metabolic pathways) or the path to a `.gmt` file.
#' @param only.imp Stop after the imputation.
#' @param imp.filepath Folder where the imputed matrix is written.
#' @param out.filepath Output folder; the working directory if `NULL`.
#' @param out.filename Prefix of the output files; `"metabolism_score"` if
#'   `NULL`. With `method = "combined"` the method name is appended.
#' @param num.permut Number of label permutations.
#' @param ncores.permut Number of cores for the permutations; `ncores` if
#'   `NULL`.
#' @param write_xlsx_file Also write the tables as `.xlsx`.
#' @param write_envir Save the workspace after each step.
#' @param verbose Write a log of the permutations.
#' @return The Seurat object with the list `obj@assays$METABOLISM` holding
#'   `score` (gene sets by cells), `score_collapsed_cell_type` (gene sets by
#'   cell types) and `pvals`. With `method = "combined"` the list also holds
#'   `score_<method>`, `score_collapsed_cell_type_<method>` and
#'   `pvals_<method>`, and `score` is that of the last method. The same tables
#'   are written to `out.filepath`.
#' @references Wu Y, Yang S, Ma J, et al. (2022). Spatiotemporal immune
#'   landscape of colorectal cancer liver metastasis at single-cell level.
#'   Cancer Discov 12:134-153.
#'
#'   Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the tumor
#'   microenvironment at single cell resolution. Nat Commun 10:3763.
#' @export sc.compute.activity.score
sc.compute.activity.score <- function(obj, method = "combined", imputation = F, ncores = 5, metabolism.type = "KEGG", only.imp = F, imp.filepath = NULL, out.filepath = NULL, out.filename = NULL, num.permut = 1000, ncores.permut = NULL, write_xlsx_file = FALSE, write_envir = FALSE, verbose = FALSE){
  suppressMessages(library(parallel,quiet = T,warn.conflicts = F))
  suppressMessages(library(pbmcapply,quiet = T,warn.conflicts = F))
  suppressMessages(library(Seurat,quiet = T,warn.conflicts = F))
  if(is.null(ncores.permut)){ncores.permut <- ncores}
  if(is.null(out.filepath)){
        cat("You did not provide folder to save the results, check out the parameter 'out.filepath'")
        out.filepath <- getwd(); cat(paste0("Setting it to...",out.filepath)) 
  }
  if(is.null(out.filename)){
        cat("You did not provide file name to save the results, check out the parameter 'out.filename'")
        out.filename <- "metabolism_score"; cat(paste0("Setting it to...",out.filename)) 
  }
  valid_methods <- c("combined","VISION","AUCell","ssGSEA","gsva")
  if(is.na(match(tolower(method), tolower(valid_methods)))){
    stop("'method' must be one of: ", paste(valid_methods, collapse = ", "), call. = FALSE)
  }
  method <- valid_methods[match(tolower(method), tolower(valid_methods))]
  gmtFile <- .resolve_gmt(metabolism.type)
  cat(paste0("Your choice for metabolism/functions is: ", metabolism.type,"\n"))

  countexp <- data.frame(as.matrix(.get_seurat_counts(obj, assay = "RNA")))
  print("Done. Loaded..."); dim(countexp)


  ## Imputation
  if(!imputation){
    countexp2 <- countexp
    cat("Imputation skipped...\n")
  } else if(imputation){
    cat("Start imputation...\n")

    result.completed <- alra(as.matrix(countexp))
    countexp2 <- result.completed[[3]]; row.names(countexp2) <- row.names(countexp)

    if(is.null(imp.filepath)){
        cat("Imputation done!\n")
    } else {
        cat(paste0("Imputation done! Writing the imputed counts to the file obj_alra_imputation.umi located in ",imp.filepath,"\n"))
        data.table::fwrite(x = countexp2, file = file.path(imp.filepath,"obj_alra_imputation.umi"),nThread = ncores,row.names = T,quote = F, dateTimeAs = "write.csv")
        if(write_xlsx_file){openxlsx::write.xlsx(as.data.frame(countexp2), file.path(imp.filepath,paste0("obj_alra_imputation.xlsx")),rowNames = TRUE)}
    }
    if(only.imp == T){
        cat("Only imputation requested, so exiting...")
        return()
    }
  }


  if(method == "combined"){
    for (single_method in c("VISION","AUCell","ssGSEA")){
      name <- tolower(single_method)
      obj <- .compute_single_method(obj, countexp2, gmtFile, single_method, ncores, out.filepath, paste0(out.filename,"_",name), num.permut, ncores.permut, write_xlsx_file, write_envir, verbose)
      if(is.null(obj)){return()}
      obj@assays$METABOLISM[[paste0("score_",name)]] <- obj@assays$METABOLISM$score
      obj@assays$METABOLISM[[paste0("score_collapsed_cell_type_",name)]] <- obj@assays$METABOLISM$score_collapsed_cell_type
      obj@assays$METABOLISM[[paste0("pvals_",name)]] <- obj@assays$METABOLISM$pvals
    }
  } else {
    obj <- .compute_single_method(obj, countexp2, gmtFile, method, ncores, out.filepath, out.filename, num.permut, ncores.permut, write_xlsx_file, write_envir, verbose)
  }
  return(obj)
}

.compute_single_method <- function(obj, countexp2, gmtFile, method, ncores, out.filepath, out.filename, num.permut, ncores.permut, write_xlsx_file, write_envir, verbose){
  ## Computation of metabolic signature/scores
  cat(paste0("Computation of metabolism activity scores... Method is ",method,"\n"))

  if(method == "VISION"){
    out <- peakRAM::peakRAM(signature_exp <- vision_funct(countexp2,ncores,gmtFile))
    obj <- save_results(obj,signature_exp,out.filepath,out.filename,tolower(method),ncores,write_xlsx_file,write_envir)
  } else if(method == "AUCell"){
    out <- peakRAM::peakRAM(signature_exp <- aucell_funct(countexp2,ncores,gmtFile))
    obj <- save_results(obj,signature_exp,out.filepath,out.filename,tolower(method),ncores,write_xlsx_file,write_envir)
  } else if(method == "ssGSEA"){
    out <- peakRAM::peakRAM(signature_exp <- ssgsea_funct(countexp2,ncores,gmtFile))
    obj <- save_results(obj,signature_exp,out.filepath,out.filename,tolower(method),ncores,write_xlsx_file,write_envir)
  } else if(method == "gsva"){
    out <- peakRAM::peakRAM(signature_exp<-gsva_funct(countexp2,ncores,gmtFile))
    obj <- save_results(obj,signature_exp,out.filepath,out.filename,tolower(method),ncores,write_xlsx_file,write_envir)
  }

    cat(paste0("\n--- Resources used for ",method," ---\n",
           "Peak Memory Usage: ", round(out$Peak_RAM_Used_MiB / 1024, 2), " GB\n",
           "Total Elapsed Time: ", round(out$Elapsed_Time_sec / 3600, 3), " hours\n"))


  ## Computation of the pvalues based on permutations
  cell_labels <- Idents(obj)
  cell_lines <- unique(as.character(cell_labels))
  all_pathways <- rownames(signature_exp)
  pathways_gmt <- gmtPathways(gmtFile)
  # num_of_pathways in which the genes of interest participate in the database
  gene_pathway_number <- num_of_pathways(gmtFile,
                                         rownames(countexp2)[rownames(countexp2) %in% unname(unlist(pathways_gmt))])
  process_permutation <- function(path_to_process_idx,signature_exp){
          ### Per pathway          
          path_to_process <- all_pathways[path_to_process_idx]
          total_paths <- length(all_pathways)          

          if(verbose){
            cat(paste0("\nSTARTING processing of ",path_to_process," (path no. ",path_to_process_idx," out of ",total_paths,") at ",Sys.time(),"\n"),
                file = file.path(out.filepath,paste0(out.filename,"_LOG_PERMUTATION_",gsub("[^A-Za-z0-9_.-]","_",path_to_process),".log")))
          }          
          
          # Get the normalized expression of the genes and create distributions
          matrix_UMI_norm <- countexp2
          genes_path <- pathways_gmt[[path_to_process]]
          genes_shared <- intersect(genes_path, rownames(matrix_UMI_norm))
          matrix_UMI_pathway <- matrix_UMI_norm[genes_shared,]
          matrix_UMI_pathway <- matrix_UMI_pathway[rowSums(matrix_UMI_pathway,na.rm = T) > 0,]
          matrix_UMI_pathway <- as.matrix(matrix_UMI_pathway)
          
          permutations <- 1:num.permut
          labels_cells_null_dist <- lapply(permutations, function(x) sample(cell_labels))
          names(labels_cells_null_dist) <- permutations
          
          mean_expr_per_cell_type <- apply(matrix_UMI_pathway, 1, function(x) by(x, cell_labels, function(y) mean(y, na.rm = TRUE)))
          ratio_expr_per_cell_type <- t(mean_expr_per_cell_type) / colMeans(mean_expr_per_cell_type, na.rm = T)
          

          # Outliers... e.g. Locasale here would request that genes would be present in all cell types... Here each method deals differently with outliers, so we are not going to do anything
          # But if only one gene, skip everything and add 999 as p value, which is going to be replaced later 
          if(length(rownames(matrix_UMI_pathway)) == 1){
            if(verbose){
            cat(paste0("\nDONE processing of ",path_to_process," (path no. ",path_to_process_idx," out of ",total_paths,") at ",Sys.time()," with NULL p value because only one gene\n"),
                file = file.path(out.filepath,paste0(out.filename,"_LOG_PERMUTATION_",gsub("[^A-Za-z0-9_.-]","_",path_to_process),".log")),append = T)
            }            
            a <- as.numeric(ratio_expr_per_cell_type); names(a) <- cell_lines
            b <- rep(999,length(cell_lines)); names(b) <- cell_lines
            return(list(a,b,c(),path_to_process))
          }

          weights_genes_pathway = 1 / gene_pathway_number[rownames(matrix_UMI_pathway),]
          weights_genes_pathway_weight <- weights_genes_pathway/sum(weights_genes_pathway,na.rm = T)
          weights_genes_pathway_weight[is.na(weights_genes_pathway_weight)] <- 0
          weighted_activity_pathway <- apply(ratio_expr_per_cell_type, 2, 
                                         function(x) weighted.mean(x, w = weights_genes_pathway_weight, na.rm = T))

          permutated_distribution_activity_pathways <- matrix(NA, nrow = length(names(pathways_gmt)), 
                                                            ncol = length(cell_lines), dimnames = list(names(pathways_gmt), cell_lines))
          permutated_distribution_activity_pathways[path_to_process, ] <-  weighted_activity_pathway[cell_lines]
          
          column_weigth_mean <- function(x){
            apply(ratio_expr_per_cell_type_permutations[[x]], 2, function(y) weighted.mean(y, weights_genes_pathway_weight, na.rm = T)) # JLR add na.rm = T
          }

          group_mean <- function(x){
            sapply(cell_lines, function(y) rowMeans(matrix_UMI_pathway[,labels_cells_null_dist[[x]] == y, drop = F],na.rm = T))
          }

          mean_expr_per_cell_type_permutations <- lapply(permutations, function(x) group_mean(x))
          ratio_expr_per_cell_type_permutations <- lapply(permutations,
              function(x){mean_expr_per_cell_type_permutations[[x]] / rowMeans(mean_expr_per_cell_type_permutations[[x]],na.rm = T)})
          weighted_activity_pathway_permutations <- lapply(permutations, function(x) column_weigth_mean(x))
          
          matrix_permutations <- matrix(unlist(weighted_activity_pathway_permutations), 
                                    ncol = length(cell_lines), byrow = T, 
                                    dimnames = list(permutations, cell_lines))

          # Store p values
          pval_final <- c()
          for (c in cell_lines){    
            if(is.na(permutated_distribution_activity_pathways[path_to_process,c])){  
              next
            }
            
            if(permutated_distribution_activity_pathways[path_to_process, c] > 1){
              pval <- sum(matrix_permutations[, c] > permutated_distribution_activity_pathways[path_to_process, c]) / num.permut 
            } else if(permutated_distribution_activity_pathways[path_to_process,c] < 1){
              pval <- sum(matrix_permutations[, c] < permutated_distribution_activity_pathways[path_to_process, c]) / num.permut
            }
                
            pval_final <- c(pval_final,pval)
          }
          names(pval_final) <- cell_lines
          
          if(verbose){
            cat(paste0("\nDONE processing of ",path_to_process," (path no. ",path_to_process_idx," out of ",total_paths,") at ",Sys.time(),"\n"),
                file = file.path(out.filepath,paste0(out.filename,"_LOG_PERMUTATION_",gsub("[^A-Za-z0-9_.-]","_",path_to_process),".log")),append = T)
            if(any(is.na(pval_final))){
                cat(paste0("\nDONE processing of ",path_to_process," (path no. ",path_to_process_idx," out of ",total_paths,") at ",Sys.time()," but it may have failed and yielded NA values\n"),
                file = file.path(out.filepath,paste0(out.filename,"_LOG_PERMUTATION_",gsub("[^A-Za-z0-9_.-]","_",path_to_process),".log")),append = T)
            }
          }


          return(list(weighted_activity_pathway[cell_lines],pval_final,matrix_permutations,path_to_process))        
  }

  ## If only one method chosen:
  if(length(cell_labels) > 0){
    cat(paste0("\nStarting permutations and computation of p.values. You chose ",num.permut," permutations\n"))
    cat(paste0("\nPermutations over ",length(all_pathways)," pathways or feats in ",gmtFile,"\n"))         
        
    out <- peakRAM::peakRAM(hey <- pbmclapply(mc.cores = ncores.permut,
                X = 1:length(all_pathways),
                FUN = process_permutation,
                signature_exp = signature_exp))

    cat(paste0("\n--- Resources used in permutations ---\n",
           "Peak Memory Usage: ", round(out$Peak_RAM_Used_MiB / 1024, 2), " GB\n",
           "Total Elapsed Time: ", round(out$Elapsed_Time_sec / 3600, 3), " hours\n"))

    error_check <- sapply(hey, function(x) inherits(x, "try-error"))
  ## Check if all or any of the jobs failed
    if(all(error_check)){      
      cat("Error: All parallel jobs failed.\n")      
      cat("The error message was:\n"); print(hey[[1]])
      cat("Exiting... "); return()      
    } else if(any(error_check)){      
      cat("Warning: Some parallel jobs failed.\n")      
      first_error <- hey[error_check][[1]]
      cat("An example error message was:\n"); print(first_error)      
    } else {      
      cat("All parallel jobs completed successfully.\n")
    }
    
  ## Save matrix pvalues
    matrix_pvalues <- matrix(NA, nrow = length(all_pathways), 
                         ncol = length(cell_lines), dimnames = list(all_pathways, cell_lines))
    for (i in 1:length(all_pathways)){  
      if(is.null(hey[[i]])){
          matrix_pvalues[i,] <- rep(NA,max(unlist(lapply(hey,function(x){length(x[[1]])}))))        
      } else {
          matrix_pvalues[i,] <- suppressWarnings(as.numeric(unname(unlist(hey[[i]][2]))))        
      }
    }

    matrix_pvalues <- as.data.frame(matrix_pvalues)
    
  ## Rerun if problems:
    ncores.retry <- max(1, floor(ncores.permut/2))
    retry <- 0
    while(any(is.na(matrix_pvalues)) && retry < 3){
        retry <- retry + 1
        cat("\nIt seems there have been some NA values in the computation of permutations/pvals. Maybe an error with parallel processing or insufficient RAM? These are the rows:\n")
        print(rownames(matrix_pvalues)[sapply(1:nrow(matrix_pvalues), function(x) any(is.na(matrix_pvalues[x,])))]); cat("\n")
        cat(paste0("\nRerunning those with ",ncores.retry," cores...\n"))
        idxs <- which(sapply(1:nrow(matrix_pvalues), function(x) any(is.na(matrix_pvalues[x,]))))
        
        out <- peakRAM::peakRAM(hey2 <- pbmclapply(mc.cores = ncores.retry,
                X = idxs,
                FUN = process_permutation,
                signature_exp = signature_exp))

        cat(paste0("\n--- Resources used in permutations ---\n",
           "Peak Memory Usage: ", round(out$Peak_RAM_Used_MiB / 1024, 2), " GB\n",
           "Total Elapsed Time: ", round(out$Elapsed_Time_sec / 3600, 3), " hours\n"))

        error_check <- sapply(hey2, function(x) inherits(x, "try-error"))
  ## Check if all or any of the jobs failed
        if(all(error_check)){      
          cat("Error: All parallel jobs failed.\n")      
          cat("The error message was:\n"); print(hey2[[1]])
          cat("Exiting... "); return()      
        } else if(any(error_check)){      
          cat("Warning: Some parallel jobs failed.\n")      
          first_error <- hey2[error_check][[1]]
          cat("An example error message was:\n"); print(first_error)      
        } else {      
          cat("All parallel jobs completed successfully.\n")
        }        

        hey2 <- hey2[!sapply(hey2, function(x) is.null(x) || inherits(x, "try-error"))]
        matrix_pvalues0 <- t(as.data.frame(lapply(hey2,function(x){x[[2]]})))
        rownames(matrix_pvalues0) <- unlist(lapply(hey2,function(x){x[[4]]}))
        for(i in rownames(matrix_pvalues0)){
            cat(paste0("\nCorrecting ",i,"\n"))
            matrix_pvalues[i,] <- matrix_pvalues0[i,]
        }
    }
    
    if(any(is.na(matrix_pvalues))){warning("Some gene sets still have NA p-values after ",retry," reruns and are left as NA")}
    matrix_pvalues[matrix_pvalues == 999] <- NA

    if(verbose){
        files_to_combine <- list.files(path = out.filepath,
                                   pattern = "_LOG_PERMUTATION_.*\\.log$",
                                   full.names = TRUE)
        system(paste("cat", paste(shQuote(files_to_combine), collapse = " "), ">", shQuote(file.path(out.filepath,paste0(out.filename,"_LOG_FINAL_PERMUTATION.log")))))
        system(paste("rm", paste(shQuote(files_to_combine), collapse = " ")))
    }

  ## Write the output:
    obj@assays$METABOLISM$pvals <- matrix_pvalues
    cat("\n\nMatrix with pvalues for metabolic scores has been added to the Seurat object!\n\n")
  
    cat(paste0("Matrix with pvalues metabolic scores is being written in ",out.filepath,"/",out.filename,".txt\n"))
    dir.create(out.filepath,recursive = T,showWarnings = F)
    data.table::fwrite(x = matrix_pvalues, file = file.path(out.filepath,paste0(out.filename,"_pvals.txt")),nThread = ncores,row.names = T,quote = F, dateTimeAs = "write.csv")
    if(write_xlsx_file){openxlsx::write.xlsx(as.data.frame(matrix_pvalues), file.path(out.filepath,paste0(out.filename,"_pvals.xlsx")),rowNames = TRUE)}

    colnames(matrix_pvalues) <- paste0(colnames(matrix_pvalues),"_pval_permut")
    signature_exp_collapsed <- as.data.frame(data.table::fread(file.path(out.filepath,paste0(tools::file_path_sans_ext(out.filename),"_",tolower(method),"_cell_types_collapsed.txt")),nThread = ncores))
    rownames(signature_exp_collapsed) <- signature_exp_collapsed$V1; signature_exp_collapsed <- signature_exp_collapsed[,-1]
        
    df_final <- merge(as.data.frame(signature_exp_collapsed),
                      as.data.frame(matrix_pvalues),
                      by = 'row.names', all = TRUE)
    df_final <- df_final[,sort(colnames(df_final))]
    data.table::fwrite(x = df_final, file = file.path(out.filepath,paste0(out.filename,"_final_table_cell_types_pvals.txt")),nThread = ncores,row.names = T,quote = F, dateTimeAs = "write.csv")
    if(write_xlsx_file){
        openxlsx::write.xlsx(as.data.frame(df_final), file.path(out.filepath,paste0(out.filename,"_final_table_cell_types_pvals.xlsx")),rowNames = TRUE)
    }
    if(write_envir){
      cat("Also saving the R environment...")
      save.image(file.path(out.filepath,paste0(out.filename,"_final_globalenvir_pvals.RData")))
    }
    
    cat("\n\nDONE!\n\n")
  }
  return(obj)
}
