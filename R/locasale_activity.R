#' Pathway activity per cell type with a permutation test
#'
#' Pathway activity of Xiao et al. (2019). For each gene set and cell type the
#' activity is the weighted mean, over the genes of the set, of the mean
#' expression of the gene in that cell type relative to its average across
#' cell types. The weight of a gene is the reciprocal of the number of gene
#' sets that contain it. Genes not detected in every cell type and genes with
#' outlying ratios are left out. Significance comes from shuffling the
#' cell-type labels `num_perm` times.
#'
#' @param matrix_UMI_norm Normalised expression matrix with genes in rows and
#'   cells in columns, such as the output of [sc.normalize()].
#' @param gmtFile Path to a GMT file with the gene sets.
#' @param outDir Output folder. The working directory is changed to it.
#' @param out.filename Prefix of the output files.
#' @param label_cells Character vector with the cell type of every column of
#'   `matrix_UMI_norm`, or the path to a `.txt` file with one label per line.
#'   If `NULL`, the column names of the matrix are used.
#' @param cell_lines Ignored; the cell types are taken from `label_cells`.
#' @param num_perm Number of label permutations.
#' @param write_excel Also write the final table as `.xlsx`.
#' @param write_envir Save the workspace to `scRNA_pathway_activity.RData`.
#' @param cores Number of cores.
#' @return Called for its side effects: the activity and p-value tables, an
#'   interactive heat map, a violin plot and one bar plot per gene set are
#'   written to `outDir`.
#' @references Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the
#'   tumor microenvironment at single cell resolution. Nat Commun 10:3763.
#' @export
locasale_gsea_funct <- function(matrix_UMI_norm,gmtFile,outDir,out.filename="output_locasale",label_cells = NULL,cell_lines = NULL,num_perm = 1000, write_excel = F, write_envir = F, cores = 1){
    suppressMessages(library(scater,quiet = T,warn.conflicts = F))
    suppressMessages(library(ggplot2,quiet = T,warn.conflicts = F))
    suppressMessages(library(pheatmap,quiet = T,warn.conflicts = F))
    suppressMessages(library(reshape2,quiet = T,warn.conflicts = F))
    suppressMessages(library(parallel,quiet = T,warn.conflicts = F))
    suppressMessages(library(Seurat,quiet = T,warn.conflicts = F))
    suppressMessages(library(pbmcapply,quiet = T,warn.conflicts = F))

    if (!dir.exists(outDir)) {dir.create(outDir, recursive = TRUE)}
    setwd(outDir)

    # Get the cell types... it can be also provided via a txt with the cell types...
    if(is.null(label_cells)){
      label_cells <- colnames(matrix_UMI_norm)
    } else if(length(label_cells) == 1 && endsWith(label_cells,".txt")){
      label_cells <- readLines(label_cells)
    }
    cell_lines <- unique(label_cells)

    pathways.gmt <- gmtPathways(gmtFile)
    names_pathways <- names(pathways.gmt)

    gene_pathway_number <- num_of_pathways(gmtFile, 
                                             rownames(matrix_UMI_norm)[rownames(matrix_UMI_norm) %in% unname(unlist(pathways.gmt))])


    ### Computing metabolic score/activity:

    #For each cell lineage in our dataset, we are going to calculate the
    #weighted activity of each pathway and perform a random permutation test
    #with as many permutations as we want (in this case 5000). To do this, we will calculate
    #the pathway activity in each cell lineage using the weighted relative
    #mean expression of the genes participating in that pathway (we penalize
    #genes that participate in many metabolic pathways) and we will compare those values
    #with those of the permuted distribution, which results from randomly shuffling the
    #cell labels

    # Initiate 3 empty matrices of dimnesions: num_pathways vs cell types:

    matrix_pvalues <- matrix(NA, nrow = length(names_pathways), 
                             ncol = length(cell_lines), dimnames = list(names_pathways, cell_lines))
    distribution_permutations_activity_pathways <- matrix(NA, nrow = length(names_pathways), 
                                                        ncol = length(cell_lines), dimnames = list(names_pathways, cell_lines))
    distribution_empirical_activity_pathways <- matrix(NA, nrow = length(names_pathways), 
                                                       ncol = length(cell_lines), dimnames = list(names_pathways, cell_lines))

    process <- function(pathway_metab){
      # print(paste0("Processing: ",pathway_metab))
      genes_pathway <- pathways.gmt[[pathway_metab]]
      genes_shared <- intersect(genes_pathway, rownames(matrix_UMI_norm))
      #if (length(genes_shared) < 5) {
      if (length(genes_shared) < 2) {
        message('Pathway"',pathway_metab,'" contains less than 2 genes in the matrix with normalized TPM, omitting...')
        #next
        return()
      }

      # Discard genes with null expression in 100% of the cells
      matrix_UMI_pathway <- matrix_UMI_norm[genes_shared, ]
      matrix_UMI_pathway <- matrix_UMI_pathway[rowSums(matrix_UMI_pathway,na.rm=T) > 0,]
      
      mean_expr_per_cell_line <- apply(matrix_UMI_pathway, 1, function(x) by(x, label_cells, function(y) mean(y, na.rm = TRUE)))
      group_mean <- function(x){
        sapply(cell_lines, function(y) rowMeans(matrix_UMI_pathway[,label_cells_dist_null[[x]] == y, drop = F],na.rm=T))
      }

      # Discard genes with null expression in any cell type
      genes_detected_in_all_cell_types <- colnames(mean_expr_per_cell_line)[matrixStats::colAlls(mean_expr_per_cell_line > 0.001)]
        
      if (length(genes_detected_in_all_cell_types) < 2) {  
        message('Pathway"',pathway_metab,'" contains less than 2 genes in the matrix with normalized TPM with detected expression in all cell types, omitting and thhrowing NA for the corresponding values...')
        #next
        return()
      }
      
      # We update the TPM matrix with the genes that have passed the screening and,
      # for each gene in said matrix, we impute the cells with zero expression with
      # that gene's minimum value to avoid extreme ratios.
      matrix_UMI_pathway <- matrix_UMI_pathway[genes_detected_in_all_cell_types,]
      matrix_UMI_pathway <- t(apply(matrix_UMI_pathway, 1, function(x) {x[x <= 0] <- min(x[x > 0]); return(x)}))

      # Update the other matrix
      mean_expr_per_cell_line <- apply(matrix_UMI_pathway, 1, function(x) by(x, label_cells, function(y) mean(y, na.rm = TRUE)))
      
      # Obtain ratios (log2 fold change-like) and transpose
      ratio_exp_per_cell_line <- t(mean_expr_per_cell_line) / colMeans(mean_expr_per_cell_line,na.rm=T)
      
      
      # We compute for each cell type the quartiles of gene expression ratios and remove outlier genes
      quartiles_gene_expr_ratio <- apply(ratio_exp_per_cell_line, 2, function(x) quantile(x, na.rm = T))
      quartil1 <- quartiles_gene_expr_ratio["25%",]
      threshold_1 <- quartil1 / 3
      quartil3 <- quartiles_gene_expr_ratio["75%",]
      threshold_2 <- quartil3 * 3
      outliers <- apply(ratio_exp_per_cell_line, 1, function(x) {any((x < threshold_1) | (x > threshold_2))})
      
      #if(sum(!outliers) < 3) {
      if(sum(!outliers) < 2){
        message('Pathway"',pathway_metab,'" contains less than 2 genes in the matrix after removing outliers, omitting...')
        #next
        return()
      }
      
      # Update the matrix
      genes_detected_in_all_cell_types <- names(outliers)[!outliers]
      matrix_UMI_pathway <- matrix_UMI_pathway[genes_detected_in_all_cell_types,]
      mean_expr_per_cell_line <- apply(matrix_UMI_pathway, 1, function(x) by(x, label_cells, function(y) mean(y, na.rm = TRUE)))
      ratio_exp_per_cell_line <- t(mean_expr_per_cell_line) / colMeans(mean_expr_per_cell_line,na.rm=T)
      
      weights_genes_pathway = 1 / gene_pathway_number[genes_detected_in_all_cell_types,]
      weights_genes_pathway_weight <- weights_genes_pathway/sum(weights_genes_pathway,na.rm=T)
      weights_genes_pathway_weight[is.na(weights_genes_pathway_weight)] <- 0
      weighted_activity_pathway <- apply(ratio_exp_per_cell_line, 2, 
                                     function(x) weighted.mean(x, w = weights_genes_pathway_weight, na.rm=T))
      
      # Permutation test:
      distribution_permutations_activity_pathways[pathway_metab, ] <-  weighted_activity_pathway[cell_lines]
      distribution_empirical_activity_pathways[pathway_metab, ] <-  weighted_activity_pathway[cell_lines]
      
      #permutations <- 1:5000
      permutations_lim <- num_perm
      permutations <- 1:permutations_lim

      label_cells_dist_null <- lapply(permutations, function(x) sample(label_cells))
      names(label_cells_dist_null) <- permutations
      
       column_weigth_mean <- function(x){
        apply(ratio_exp_per_cell_line_permutations[[x]], 2, function(y) weighted.mean(y, weights_genes_pathway_weight, na.rm = T))
      }

      mean_expr_per_cell_line_permutations <- lapply(permutations, function(x) group_mean(x))
      ratio_exp_per_cell_line_permutations <- lapply(permutations,
          function(x) mean_expr_per_cell_line_permutations[[x]] / rowMeans(mean_expr_per_cell_line_permutations[[x]],na.rm=T))
      weighted_activity_pathway_permutations <- lapply(permutations, function(x) column_weigth_mean(x))
      
      matrix_permutations <- matrix(unlist(weighted_activity_pathway_permutations), 
                                ncol = length(cell_lines), byrow = T, 
                                dimnames = list(permutations, cell_lines))

      pval_final <- c()
      for (c in cell_lines) {
        # Do not process pathways if contains NA because too few genes
        if (is.na(distribution_permutations_activity_pathways[pathway_metab,c])) {  
          next
        }
        
        # Compute p values
        if (distribution_permutations_activity_pathways[pathway_metab, c] > 1) {
          pval <- sum(matrix_permutations[, c] > distribution_permutations_activity_pathways[pathway_metab, c]) / permutations_lim 
        } else if (distribution_permutations_activity_pathways[pathway_metab,c] < 1) {
          pval <- sum(matrix_permutations[, c] < distribution_permutations_activity_pathways[pathway_metab, c]) / permutations_lim
        }
        
        pval_final <- c(pval_final,pval)
      }
      names(pval_final) <- cell_lines
      #print(pathway_metab); print("DONE")
      

      return(list(weighted_activity_pathway[cell_lines],pval_final,matrix_permutations))
    }


    # Parallel processing:
    hey <- pbmclapply(mc.cores = cores,
                    X = names_pathways,
                    FUN = process)
    # Update the tables...
    for (i in 1:length(names_pathways)){  
      if (is.null(hey[[i]])){
          matrix_pvalues[i,] <- rep(NA,max(unlist(lapply(hey,function(x){length(x[[1]])}))))
          distribution_empirical_activity_pathways[i,] <- rep(NA,max(unlist(lapply(hey,function(x){length(x[[1]])}))))
      } else {
          matrix_pvalues[i,] <- suppressWarnings(as.numeric(unname(unlist(hey[[i]][2]))))
          distribution_empirical_activity_pathways[i,] <- suppressWarnings(as.numeric(unname(unlist(hey[[i]][1]))))
      }
    }
    #matrix_pvalues[matrix_pvalues>0.05] <- NA

    # From here I can remove the ones that are all NA in either the values or pvalues:
    names <- unique(c(rownames(distribution_empirical_activity_pathways)[apply(distribution_empirical_activity_pathways,1,function(x){!all(is.na(x))})],
      rownames(matrix_pvalues)[apply(matrix_pvalues,1,function(x){!all(is.na(x))})]))
    distribution_empirical_activity_pathways <- distribution_empirical_activity_pathways[names,]
    matrix_pvalues <- matrix_pvalues[names,]

    if (write_envir){
      save.image("scRNA_pathway_activity.RData")
    }

    data <- distribution_empirical_activity_pathways 
    data[is.na(data)] <- 1 


    ### Plots:
    suppressMessages(library(iheatmapr,quiet = T,warn.conflicts = F))
    suppressMessages(library(RColorBrewer,quiet = T,warn.conflicts = F))
    suppressMessages(library(ggrepel,quiet = T,warn.conflicts = F))
    suppressMessages(library(ggpubr,quiet = T,warn.conflicts = F))

    mat_data <- data.matrix(data)
    my_palette <- colorRampPalette(rev(brewer.pal(10,"RdBu")))(255)
    #dim(mat_data)

    Sys.setenv(OPENSSL_CONF="/dev/null")  
    heatmap <- iheatmapr::iheatmap(mat_data, name = "custom_FC_metabolic_activity",
                                        colors= my_palette,cluster_rows = "hc",
                                        scale = c("none"),
                                        col_labels = T,row_labels = T,layout= list(font = list(size = 10)))
    heatmap %>% save_iheatmap(paste0(outDir,"/",out.filename,"pathway_activity_heatmap.pdf"))
    heatmap %>% save_iheatmap(paste0(outDir,"/",out.filename,"pathway_activity_heatmap.png"))
    heatmap %>% save_iheatmap(paste0(outDir,"/",out.filename,"pathway_activity_heatmap.html"))


    # Write_matrices
    # p-values
    write.table(distribution_empirical_activity_pathways, 
                file = file.path(outDir,paste0(out.filename,"_pathway_activity_empirical_dist.tsv")),
                row.names = T, col.names = NA, quote = F, sep = "\t")

    write.table(matrix_pvalues, file = file.path(outDir,paste0(out.filename,"_pathway_activity_pvalue.tsv")),
                row.names = T, col.names = NA, quote = F, sep = "\t") 

    colnames(matrix_pvalues) <- paste0(colnames(matrix_pvalues),"_pval_permut")
    final_table <- cbind(matrix_pvalues,distribution_empirical_activity_pathways)[,sort(c(colnames(matrix_pvalues),colnames(distribution_empirical_activity_pathways)))]

    if (write_excel){
      openxlsx::write.xlsx(as.data.frame(final_table), file.path(outDir,paste0(out.filename,"_final_table.xlsx")),rowNames = TRUE)
    }

    # Violin plot:
    scRNA_data <- as.data.frame(distribution_empirical_activity_pathways)
    scRNA_data$rowname <- rownames(scRNA_data)
    scRNA_data_flattened <- melt(scRNA_data, na.rm = T,id.vars = "rowname")

    violin_colors <- colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(length(unique(scRNA_data_flattened$variable)))

    plot_violin <- ggplot(scRNA_data_flattened, aes(x = variable, y = value, fill = variable)) +  
      #scale_y_continuous(limits = c(0, max_value), breaks = 0:max_value, labels = 0:max_value) +   
      geom_violin(trim = F, linewidth = 0.2, show.legend = F, width = 1.0) +    
      labs(y = NULL, x = NULL) +                                           
      geom_hline(yintercept = 1, color = "black", linetype = "dashed", linewidth = .2) +
      stat_summary(fun = median, geom = "point", size = 1, color = "blue") +  
      scale_fill_manual(values = violin_colors) +
      theme_classic() + 
      theme(legend.position = "none",                                    
            axis.text.x = element_text(colour = "black", size = 6, angle = 45, hjust = 1, vjust = 1),  
            axis.text.y = element_text(colour = "black", size = 6),
            axis.line = element_line(linewidth = 0.2, color = "black"),
            axis.ticks = element_line(colour = "black", linewidth = 0.2),
            panel.border = element_blank(), panel.background = element_blank(),
            axis.ticks.length = unit(.5, "mm"))

    ggsave(file.path(outDir,paste0(out.filename,"_pathway_global_activity_violinplot.pdf")), plot_violin)


    ### Plot as barplots the values for each pathway:
      for (i in unique(scRNA_data_flattened$rowname)){
          df <- as.data.frame(scRNA_data_flattened[scRNA_data_flattened$rowname %in% i,2:3])
          p <- ggbarplot(df, x = "variable", y = "value",
                    fill = "variable",               # change fill color by cyl
                    color = "white",            # Set bar border colors to white
                    palette = "jco",            # jco journal color palett. see ?ggpar
                    sort.by.groups = FALSE,     # Don't sort inside each group
                    x.text.angle = 45           # Rotate vertically x axis texts
          ) + coord_cartesian(ylim=c(0,2.5)) +    
            labs(y = NULL, x = NULL, caption = i)
          name_fig <- paste0("_pathway_global_activity_barplot_",gsub("_+","",gsub("[^a-zA-Z0-9 ]","_",gsub(":| |/","_",i))),".pdf")
          print(name_fig)
          ggsave(file.path(outDir,paste0(out.filename,name_fig)), p)
    }
}
