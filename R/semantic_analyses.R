#' Combine the methods and compare the significant pathways
#'
#' Reads the `*_final_table_cell_types_pvals.txt` tables written by
#' [sc.compute.activity.score()] for VISION, AUCell and ssGSEA, keeps the gene
#' sets with a permutation p-value below 0.05 in any cell type in at least
#' `overlap_number` of the tables, adjusts the p-values of the kept gene sets
#' (Benjamini-Hochberg, per column) and counts, per cell type, the methods
#' with an adjusted p-value below 0.05. The gene sets that pass are then
#' compared with each other in two ways: pairwise alignment of their names and
#' Jaccard index of their genes.
#'
#' @param input Character vector with the paths of the tables. The method is
#'   read from the file name, which must contain `vision`, `aucell` or
#'   `ssgsea`.
#' @param overlap_number Number of methods in which a gene set has to be
#'   significant.
#' @param nCores Number of cores.
#' @param gmtFile Path to the GMT file used for the scores.
#' @param out.filepath Output folder; the working directory if `NULL`.
#' @param out.filename Prefix of the output files.
#' @param GO_terms Compute the semantic similarity of GO terms with simona.
#'   Not functional yet.
#' @param write_xlsx_file Also write the tables as `.xlsx`.
#' @param write_envir Save the workspace after each step.
#' @param name_similarity Run the pairwise alignment of gene-set names. It
#'   needs one alignment per pair of gene sets, which takes very long with
#'   thousands of gene sets.
#' @param gene_similarity Run the Jaccard comparison of the genes.
#' @return Called for its side effects: the combined table
#'   `<out.filename>_pvals_2_out_of_3.txt`, the list of gene sets that pass,
#'   the similarity and distance matrices, dendrograms and heat maps are
#'   written to `out.filepath`.
#' @export
semantic_analyses <- function(input, overlap_number = 2, nCores = 5, gmtFile = NULL, out.filepath = NULL, out.filename = NULL, GO_terms = F, write_xlsx_file = FALSE, write_envir = FALSE, name_similarity = TRUE, gene_similarity = TRUE){
    if(is.null(out.filepath)){
            cat("\nYou did not provide folder to save the results, check out the parameter 'out.filepath'\n")
            out.filepath <- getwd(); cat(paste0("Setting it to...",out.filepath)) 
    }
    if(is.null(out.filename)){
            cat("\nYou did not provide file name to save the results, check out the parameter 'out.filename'\n")
            out.filename <- "semantic_similarity_out"; cat(paste0("Setting it to...",out.filename)) 
    }


    ## Read the files and compute p.adj, and add a column so the ones significant in 2/3 are marked :
    a <- lapply(input,function(x){
        a <- as.data.frame(data.table::fread(x,nThread = nCores))
        colnames(a)<- paste0(colnames(a),"_",sub(".*vision.*","vision",sub(".*ssgsea.*","ssgsea",sub(".*aucell.*","aucell",x))))
        a <- a[apply(a[,grep("pval",colnames(a))],1,function(x){any(x<0.05)}),];a
        })
            
    rowname_columns <- table(unlist(lapply(a, function(df){
            col_with_rowname <- grep("Row.names", colnames(df), value = TRUE)
            df[[col_with_rowname]]
            })))

    ## Take the elements in overlap_number of the files and create new file:
    filt_a <- lapply(a, function(df){        
            colnames(df)[grep("Row.names", colnames(df))] <- "Row.names"
            df[df[[grep("Row.names", colnames(df), value = TRUE)]] %in% names(rowname_columns[rowname_columns>= overlap_number]), ]

    })
        
    final_df <- Reduce(function(x, y) merge(x, y, by = "Row.names", all = TRUE), filt_a)

    for (col_name in grep("_pval_", colnames(final_df), value = TRUE)){
      new_col_name <- sub("_pval_", "_pval_adj_", col_name)
      p_values <- final_df[[col_name]]  
      final_df[[new_col_name]] <- p.adjust(p_values, method = "BH")
    }

    final_df <- final_df[,grep("V1",colnames(final_df),invert = T)]
    final_df <- final_df[,sort(colnames(final_df))]; final_df <- final_df[,c(grep("Row.names",colnames(final_df)),grep("Row.names",colnames(final_df),invert = T))]

    for (cell_type in unique(gsub("_pval.*|_vision.*|_aucell.*|_ssgsea.*","",colnames(final_df)))[-1]){
      adj_cols <- grep("pval_adj",colnames(final_df),val=T)
      final_df[[paste0(cell_type,"_num_significant_methods")]] <- apply(final_df[,adj_cols[startsWith(adj_cols,paste0(cell_type,"_pval_adj_"))],drop = F],1,function(x){sum(x < 0.05, na.rm=T)})  
    }

    
    custom_sort_columns <- function(column_names) {
  
      # Define the desired order for methods
      method_order <- c("aucell", "ssgsea", "vision", 
                       "pval_permut_aucell", "pval_permut_ssgsea", "pval_permut_vision",
                       "pval_adj_permut_aucell", "pval_adj_permut_ssgsea", "pval_adj_permut_vision")
      
      # Function to extract components from column name
      parse_column_name <- function(col_name) {
        # Split by underscore
        parts <- strsplit(col_name, "_")[[1]]
        
        if (length(parts) >= 2) {
          # Handle cases like "CD4+" which might be split incorrectly
          if (grepl("CD4", parts[1]) && length(parts) > 2) {
            cell_type <- paste(parts[1:2], collapse = "+")
            remaining_parts <- parts[3:length(parts)]
          } else {
            cell_type <- parts[1]
            remaining_parts <- parts[2:length(parts)]
          }
          
          # Check if there's a condition (like "Ovulation" or "Proliferative")
          if (length(remaining_parts) >= 2) {
            condition <- remaining_parts[1]
            method_parts <- remaining_parts[2:length(remaining_parts)]
            method <- paste(method_parts, collapse = "_")
          } else {
            condition <- ""
            method <- paste(remaining_parts, collapse = "_")
          }
        } else {
          cell_type <- col_name
          condition <- ""
          method <- ""
        }
        
        return(list(cell_type = cell_type, condition = condition, method = method, original = col_name))
      }
      
      # Parse all column names
      parsed_columns <- lapply(column_names, parse_column_name)
      
      # Create a data frame for easier sorting
      df <- data.frame(
        original = sapply(parsed_columns, function(x) x$original),
        cell_type = sapply(parsed_columns, function(x) x$cell_type),
        condition = sapply(parsed_columns, function(x) x$condition),
        method = sapply(parsed_columns, function(x) x$method),
        stringsAsFactors = FALSE
      )
      
      # Add method order for sorting
      df$method_order <- match(df$method, method_order)
      df$method_order[is.na(df$method_order)] <- 999  # Put unmatched methods at the end
      
      # Sort by cell_type, then condition, then method_order
      df_sorted <- df[order(df$cell_type, df$condition, df$method_order), ]
      
      return(df_sorted$original)
    }

    final_df <- final_df[, custom_sort_columns(colnames(final_df))]
    final_df <- final_df[,c(grep("Row.names",colnames(final_df)),grep("Row.names",colnames(final_df),invert=T))]
    colnames(final_df)[1] <- "NAMES"
    pathways <- final_df$NAMES[apply(final_df[,grep("_num_significant_methods",colnames(final_df))],1,function(x){any(as.numeric(x) >= overlap_number)})] # Get the significant in any cell_type in at least 2 methods
    final_df[,paste0("any_cell_type_and_",overlap_number,"_methods")] <- final_df$NAMES %in% pathways
    
    data.table::fwrite(x = final_df, file = file.path(out.filepath,paste0(out.filename,"_pvals_2_out_of_3.txt")),nThread = nCores,row.names = F,quote = F, dateTimeAs = "write.csv")
    if(write_xlsx_file){openxlsx::write.xlsx(as.data.frame(final_df), file.path(out.filepath,paste0(out.filename,"_pvals_2_out_of_3.xlsx")),rowNames = TRUE)}
    cat(paste0("\nWrote ",file.path(out.filepath,paste0(out.filename,"_pvals_2_out_of_3.txt")),"\n"))
    write.table(pathways,file=file.path(out.filepath,paste0(out.filename,"_pvals_2_out_of_3_pathways.txt")),quote=F,col.names=F,row.names=F,sep="\n")
    cat(paste0("\nWrote ",file.path(out.filepath,paste0(out.filename,"_pvals_2_out_of_3_pathways.txt"))," with the ",length(pathways)," pathways that were significant in any cell_type in at least ",overlap_number," methods\n"))

    
    if(name_similarity){
    cat("\nComputing semantic similarity and clustering... Please keep in mind this may require much resources if many pathways...\n")
    ### Semantic clustering based on Biostrings and pairwise alignments:
    suppressMessages(library(Biostrings,quiet = T,warn.conflicts = F))
    suppressMessages(library(cluster,quiet = T,warn.conflicts = F))
    suppressMessages(library(parallel,quiet = T,warn.conflicts = F))

    # Pathways can be converted to DNAStringSet (can also use AAStringSet or BStringSet)
    # string_set <- BStringSet(pathways)
    string_set <- pathways

    cat("\nComputing semantic clustering based on Biostrings and pairwise alignments...")
    n <- length(string_set)
    pairwise_alignment <- if(requireNamespace("pwalign", quietly = TRUE)) pwalign::pairwiseAlignment else Biostrings::pairwiseAlignment
    out <- peakRAM::peakRAM(similarity_matrix <- mclapply(1:n, function(i) {
        cat(paste0("\nProcessing... path ",i, " out of ",n," - ",string_set[i],"\n"))
        sapply(1:n, function(j) {
            alignment <- pairwise_alignment(string_set[i], string_set[j], 
                                         substitutionMatrix = NULL)
            score(alignment)
        })
    }, mc.cores = nCores))

    # Convert list to matrix
    similarity_matrix <- do.call(rbind, similarity_matrix)

    cat(paste0("\n--- Resources used ---\n",
               "Peak Memory Usage: ", round(out$Peak_RAM_Used_MiB / 1024, 2), " GB\n",
               "Total Elapsed Time: ", round(out$Elapsed_Time_sec / 3600, 3), " hours\n"))

    # Get result in similarity_matrix
    similarity_matrix <- t(similarity_matrix)

    # Convert similarity to distance matrix
    max_score <- max(similarity_matrix)
    distance_matrix <- max_score - similarity_matrix
    rownames(distance_matrix) <- pathways
    colnames(distance_matrix) <- pathways

    data.table::fwrite(x = similarity_matrix, file = file.path(out.filepath,paste0(out.filename,"_similarity_matrix_pairwiseAlignment.txt")),nThread = nCores,row.names = T,quote = F, dateTimeAs = "write.csv")
    data.table::fwrite(x = distance_matrix, file = file.path(out.filepath,paste0(out.filename,"_distance_matrix_pairwiseAlignment.txt")),nThread = nCores,row.names = T,quote = F, dateTimeAs = "write.csv")
    if(write_xlsx_file){openxlsx::write.xlsx(similarity_matrix,file.path(out.filepath,paste0(out.filename,"_similarity_matrix_pairwiseAlignment.xlsx")),rowNames = TRUE)}
    if(write_xlsx_file){openxlsx::write.xlsx(distance_matrix,file.path(out.filepath,paste0(out.filename,"_distance_matrix_pairwiseAlignment.xlsx")),rowNames = TRUE)}

    # Save the plot and write the distance matrix and similarity matrix:
    pdf(file.path(out.filepath,paste0(out.filename,"_distance_matrix_pairwiseAlignment_hc.pdf")))
      hc <- hclust(as.dist(distance_matrix), method = "average")
      plot(hc, labels = pathways, main = "Hierarchical Clustering with Cluster Highlights")
      rect.hclust(hc, k = 3, border = "red")
    dev.off()

    suppressMessages(library(pheatmap,quiet = T,warn.conflicts = F))
    pdf(file.path(out.filepath,paste0(out.filename,"_distance_matrix_pairwiseAlignment_heatmap.pdf")))
        pheatmap(
         similarity_matrix,
         main = "Heatmap of Similarity",
         display_numbers = TRUE, 
         cluster_rows = TRUE,   
         cluster_cols = TRUE
        )
    dev.off()

    if(write_envir){
        cat("Also saving the R environment...")
        save.image(file.path(out.filepath,paste0(out.filename,"_distance_pairwiseAlignment.RData")))
    }
    }

    if(gene_similarity){
    ### Clustering based on overlapping genes and Jaccard index:
    pathway_list <- list()
    for (line in readLines(gmtFile)) {
      parts <- strsplit(line, "\t")[[1]]
      pathway_name <- parts[1]
      genes <- parts[3:length(parts)]
      pathway_list[[pathway_name]] <- genes
    }
      
    pathways_to_compare <- pathway_list[pathways]
    n_pathways <- length(pathways_to_compare)

    similarity_matrix <- matrix(NA, nrow = n_pathways, ncol = n_pathways,
                                dimnames = list(names(pathways_to_compare), names(pathways_to_compare)))

    cat("\nComputing semantic clustering based on shared genes...\n")
    out <- peakRAM::peakRAM(for (i in 1:n_pathways) {
      for (j in 1:n_pathways) {
        
        # Get the two gene sets to compare
        set1 <- pathways_to_compare[[i]]
        set2 <- pathways_to_compare[[j]]
        
        # Calculate the Jaccard Index
        intersection_size <- length(intersect(set1, set2))
        union_size <- length(union(set1, set2))
        jaccard_index <- intersection_size / union_size
        
        # Store the result in the matrix
        similarity_matrix[i, j] <- jaccard_index
      }
    })

    cat(paste0("\n--- Resources used ---\n",
               "Peak Memory Usage: ", round(out$Peak_RAM_Used_MiB / 1024, 2), " GB\n",
               "Total Elapsed Time: ", round(out$Elapsed_Time_sec / 3600, 3), " hours\n"))

    data.table::fwrite(x = similarity_matrix, file = file.path(out.filepath,paste0(out.filename,"_similarity_matrix_shared_genes.txt")),nThread = nCores,row.names = T,quote = F, dateTimeAs = "write.csv")
    if(write_xlsx_file){openxlsx::write.xlsx(similarity_matrix,file.path(out.filepath,paste0(out.filename,"_similarity_matrix_shared_genes.xlsx")),rowNames = TRUE)}

    pdf(file.path(out.filepath,paste0(out.filename,"_distance_matrix_shared_genes_hc.pdf")))
      hc <- hclust(as.dist(1 - similarity_matrix), method = "average")
      plot(hc, labels = pathways, main = "Hierarchical Clustering with Cluster Highlights")
      rect.hclust(hc, k = 3, border = "red")
    dev.off()

    suppressMessages(library(pheatmap,quiet = T,warn.conflicts = F))
    pdf(file.path(out.filepath,paste0(out.filename,"_distance_matrix_shared_genes_heatmap.pdf")))
        pheatmap(
         similarity_matrix,
         main = "Heatmap of Similarity",
         display_numbers = TRUE, 
         cluster_rows = TRUE,   
         cluster_cols = TRUE
        )
    dev.off()

    if(write_envir){
        cat("Also saving the R environment...")
        save.image(file.path(out.filepath,paste0(out.filename,"_distance_shared_genes.RData")))
    }
    }

    if(GO_terms){
      suppressMessages(library(simona,quiet = T,warn.conflicts = F))

      # Define the URL for the basic Gene Ontology OBO file
      obo_url <- "http://purl.obolibrary.org/obo/go/go-basic.obo"
      obo_file <- "go-basic.obo"

      # Download the file if you don't have it already
      if (!file.exists(obo_file)) {
        message(paste("Downloading Gene Ontology from:", obo_url))
        download.file(obo_url, destfile = obo_file)
      }

      # Load the ontology into a 'dag' object using simona
      cat("\nDealing with GO terms! Computing semantic similarity based on simona package...\n")

      # This creates the ontology structure that simona will work on
      dag <- import_obo(obo_file, is_a_only = TRUE) 

      # Calculate the pairwise similarity for all terms in your vector
      similarity_matrix <- term_sim(dag,
                                    terms = my_go_terms,
                                    method = "Sim_WP_1994") # Wu & Palmer method

      data.table::fwrite(x = similarity_matrix, file = file.path(out.filepath,paste0(out.filename,"_similarity_matrix_simona.txt")),nThread = nCores,row.names = T,quote = F, dateTimeAs = "write.csv")
      if(write_xlsx_file){openxlsx::write.xlsx(similarity_matrix,file.path(out.filepath,paste0(out.filename,"_similarity_matrix_simona.xlsx")),rowNames = TRUE)}

      if(write_envir){
        cat("Also saving the R environment...")
        save.image(file.path(out.filepath,paste0(out.filename,"_distance_shared_genes.RData")))
      }

      pdf(file.path(out.filepath,paste0(out.filename,"_distance_matrix_simona_hc.pdf")))
        hc <- hclust(as.dist(similarity_matrix), method = "average")
        plot(hc, labels = pathways, main = "Hierarchical Clustering with Cluster Highlights")
        rect.hclust(hc, k = 3, border = "red")
      dev.off()

      suppressMessages(library(pheatmap,quiet = T,warn.conflicts = F))
      pdf(file.path(out.filepath,paste0(out.filename,"_distance_matrix_simona_heatmap.pdf")))
        pheatmap(
         similarity_matrix,
         main = "Heatmap of Similarity",
         display_numbers = TRUE, 
         cluster_rows = TRUE,   
         cluster_cols = TRUE
        )
      dev.off()
    }
}
