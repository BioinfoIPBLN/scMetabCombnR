#' Normalise counts with size factors from low-dropout reference genes
#'
#' Follows the normalisation step of Xiao et al. (2019): genes detected in at
#' least `rate_minimal_detection` of the cells of every cell type are taken as
#' reference, size factors are computed on those genes, and all counts are
#' divided by the size factor of their cell. A box plot of the relative
#' expression of the reference genes per cell type is saved to judge the
#' result.
#'
#' @param inputrds Path to an RDS file with a Seurat object whose identities
#'   (`Idents()`) are the cell types.
#' @param method One of `"deconvolution"` (scran), `"upper_quartile"` and
#'   `"tmm"` (edgeR), `"rle"` (DESeq2 median of ratios) or `"sctransform"`.
#' @param rate_minimal_detection Minimum fraction of cells of every cell type
#'   in which a reference gene must be detected, for example `0.75`.
#' @param outDir Output folder.
#' @param cores Number of workers, used by the sctransform method.
#' @param write_envir If `TRUE`, the objects of the function are copied to the
#'   global environment and the workspace is saved in `outDir`.
#' @return Called for its side effects. The normalised matrix is written to
#'   `outDir` as `Deconvolution_umi.rds`, `UpperQuartile_umi.rds`,
#'   `TMM_umi.rds`, `RLE_umi.rds` or `sctransform_umi.rds`, with the plot
#'   `<method>_ratio_distribution.pdf` next to it.
#' @references Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the
#'   tumor microenvironment at single cell resolution. Nat Commun 10:3763.
#' @export sc.normalize
sc.normalize <- function(inputrds, method, rate_minimal_detection, outDir, cores, write_envir){
    suppressMessages(library(scater,quiet = T,warn.conflicts = F))
    suppressMessages(library(ggplot2,quiet = T,warn.conflicts = F))
    suppressMessages(library(dplyr,quiet = T,warn.conflicts = F))
    suppressMessages(library(ggrepel,quiet = T,warn.conflicts = F))
    suppressMessages(library(RColorBrewer,quiet = T,warn.conflicts = F))
    suppressMessages(library(viridis,quiet = T,warn.conflicts = F))
    suppressMessages(library(edgeR,quiet = T,warn.conflicts = F))
    suppressMessages(library(scran,quiet = T,warn.conflicts = F))
    suppressMessages(library(Seurat,quiet = T,warn.conflicts = F))
    suppressMessages(library(sctransform,quiet = T,warn.conflicts = F))
    suppressMessages(library(glmGamPoi,quiet = T,warn.conflicts = F))
    suppressMessages(library(future,quiet = T,warn.conflicts = F))
    
    if(!dir.exists(outDir)) {                 
      dir.create(outDir, recursive = TRUE, showWarnings=F)
    }

    # seurat_object <- readRDS(file.path("../2.5-Cell-clusters-id/datasets",arg,"seurat_object2.rds"))
    seurat_object <- readRDS(inputrds)
    all_cell_type <- Idents(seurat_object)
    cell_lines <- unique(all_cell_type)

    matrix_counts <- .get_seurat_counts(seurat_object, assay = "RNA")

    matrix_counts_cells <- matrix_counts
    colnames(matrix_counts_cells) <- all_cell_type


    process_boxplot <- function(method, matrix_umi_norm, low_dropout_genes, all_cell_type){  
      print(cat(paste0("\nProcessing ...",method,"\n\n")))

      # fold change-like for each gene and cell_line
      low_dropout_genes_umi <- matrix_umi_norm[low_dropout_genes,]
      low_dropout_genes_umi_mean_by_cell_type <- apply(low_dropout_genes_umi, 1, function(x) by(x, all_cell_type, mean))
      low_dropout_genes_umi_ratio <- t(low_dropout_genes_umi_mean_by_cell_type) / colMeans(low_dropout_genes_umi_mean_by_cell_type) 
      datos <- reshape2::melt(low_dropout_genes_umi_ratio)
      
      UMI_norm_boxplot <- ggplot(datos, aes(x = Var2, y = value)) +
           geom_boxplot(outlier.alpha = 0.1) + theme_classic() + 
           ylab("Gene expression ratio") + xlab("") +    
           theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
           ylim(c(0,2.5)) + labs(title = paste0("Method: ", method))
      
      ggsave(file.path(outDir,paste0(method,"_ratio_distribution.pdf")), 
             UMI_norm_boxplot, width = 3.5, height = 2.5)
    }



    ### Getting counts_matrix and choosing reference genes
    # To normalize, genes with a detection ratio > rate in all cell lines are selected as reference. e.g. rate >=75% means a dropout rate of <25%)
    matrix_selected_genes <- matrix(FALSE,
                                     nrow = nrow(matrix_counts),
                                     ncol = length(cell_lines),
                                     dimnames = list(rownames(matrix_counts), cell_lines))
    for (type in cell_lines){
      cat(paste0("Processing... ",type,"\n"))
      sce_cell_line <- matrix_counts_cells[,colnames(matrix_counts_cells)==type]
      rate_detection_gen <- apply(sce_cell_line ,1, function(x) sum(x>0)/ncol(sce_cell_line))  #For each gene, the % of cells with no null expression
      genes_selected <- rate_detection_gen >= rate_minimal_detection
      matrix_selected_genes[genes_selected, type] <- TRUE
    }

    num_genes <- rowSums(matrix_selected_genes) >= length(cell_lines)
    cat(paste0("Number of selected genes: ",sum(num_genes),"\n"))
    low_dropout_genes <- rownames(matrix_selected_genes)[num_genes]

    if(sum(num_genes)==0){
      cat("Normalization by scran deconvolution is not going to be possible because no reference genes have been found (see the scripts comments and the Locasale pipeline/paper for the definition)")
      return()
    }

    rm(sce_cell_line, rate_detection_gen,
       genes_selected, rate_minimal_detection, type)
    invisible(gc())

    cat(paste0("Dimensions of the counts matrix to be normalized...",paste0(dim(matrix_counts),collapse="_"),"\n"))


    ### Normalization Upper-Quartile (EdgeR) 
    if(method == "upper_quartile"){
      cat("Processing Upper-Quartile EdgeR...\n")

      UQ_scaling_factor <- calcNormFactors(matrix_counts[low_dropout_genes,],
                                   method = "upperquartile", p = 0.75) 

      matrix_umi_norm <- sweep(matrix_counts, 2, UQ_scaling_factor, "/")


      # Guardamos la matrix de UMIs normalizada para más tarde
      cat("Saving rds file...\n"); saveRDS(matrix_umi_norm, file.path(outDir,"UpperQuartile_umi.rds"))
      # UpperQuartile_umi <- matrix_umi_norm

      process_boxplot(method, matrix_umi_norm, low_dropout_genes, all_cell_type)

    ### Normalization TMM (EdgeR) 
    } else if(method == "tmm"){
      cat("Processing TMM EdgeR...\n")
      scaling_factors_TMM <- calcNormFactors(matrix_counts[low_dropout_genes,], method = "TMM")

      matrix_umi_norm <- sweep(matrix_counts, 2, scaling_factors_TMM, "/")

      # Guardamos la matrix de UMIs normalizada para más tarde
      cat("Saving rds file...\n"); saveRDS(matrix_umi_norm,file.path(outDir,"TMM_umi.rds"))
      #TMM_umi <- matrix_umi_norm

      process_boxplot(method, matrix_umi_norm, low_dropout_genes, all_cell_type)

    ### Normalization RLE (DESeq2) 
    } else if(method == "rle"){
      cat("Processing RLE DESeq2...\n")
      scaling_factors_RLE <- estimateSizeFactorsForMatrix(matrix_counts[low_dropout_genes,])

      matrix_umi_norm <- sweep(matrix_counts, 2, scaling_factors_RLE, "/")

      cat("Saving rds file...\n"); saveRDS(matrix_umi_norm, file.path(outDir,"RLE_umi.rds"))
      #RLE_umi <- matrix_umi_norm

      process_boxplot(method, matrix_umi_norm, low_dropout_genes, all_cell_type)

    ### Normalization scTransform 
    } else if(method == "sctransform"){
      cat("Processing scTransform...\n")

      plan(multisession, workers = cores)
      seurat_obj <- CreateSeuratObject(counts = matrix_counts)

      # store mitochondrial percentage in object meta data
      seurat_obj <- PercentageFeatureSet(seurat_obj, pattern = "^MT-", col.name = "percent.mt")

      # run sctransform
      seurat_obj <- SCTransform(seurat_obj, vars.to.regress = "percent.mt", verbose = FALSE)

      sctransform_umi <- as.matrix(seurat_obj[["SCT"]]$counts); colnames(sctransform_umi) <- gsub("-",".",colnames(sctransform_umi))
      matrix_umi_norm <- sctransform_umi

      cat("Saving rds file...\n"); saveRDS(matrix_umi_norm, file.path(outDir,"sctransform_umi.rds"))

      process_boxplot(method, matrix_umi_norm, low_dropout_genes, all_cell_type)
    
    ### Normalization deconvolution (scran) 
    } else if(method == "deconvolution"){
      cat("Processing Deconvolution scran...\n")
      scaling_factors_deconvolution <- scran::calculateSumFactors(matrix_counts[low_dropout_genes,], 
                                       clusters = rep("single_clust",ncol(matrix_counts)))

      matrix_umi_norm <- sweep(matrix_counts, 2, scaling_factors_deconvolution, "/")

      cat("Saving rds file...\n"); saveRDS(matrix_umi_norm, file.path(outDir,"Deconvolution_umi.rds"))
      #deconvolution_umi <- matrix_umi_norm

      process_boxplot(method, matrix_umi_norm, low_dropout_genes, all_cell_type)
    }


    cat("\n\nDONE\n\n")

    if(write_envir){
            cat("Also saving the R environment...")
            conflicts <- intersect(ls(envir = environment()), ls(envir = .GlobalEnv))
            if(length(conflicts) > 0){warning("The following objects will be overwritten in the global environment: ", paste(conflicts, collapse = ", "))}
            list2env(as.list(environment()), envir = .GlobalEnv); save.image(file.path(outDir,paste0(method,"_globalenvir.RData")))
    }
}

#' Median-of-ratios size factors
#'
#' `estimateSizeFactorsForMatrix()` of DESeq2 (Love, Huber and Anders), copied
#' so that the `"rle"` method of [sc.normalize()] does not need DESeq2.
#'
#' @param counts Count matrix with genes in rows.
#' @param locfunc Function that summarises the ratios of a sample.
#' @param geoMeans Optional geometric means of the genes.
#' @param controlGenes Optional index of the genes used to estimate the
#'   factors.
#' @param type `"ratio"` or `"poscounts"`.
#' @return A numeric vector with one size factor per column.
#' @export
estimateSizeFactorsForMatrix <- function(counts, locfunc = stats::median,
                                         geoMeans, controlGenes,
                                         type = c("ratio", "poscounts")) {
  type <- match.arg(type, c("ratio","poscounts"))
  if (missing(geoMeans)) {
    incomingGeoMeans <- FALSE
    if (type == "ratio") {
      loggeomeans <- rowMeans(log(counts))
    } else if (type == "poscounts") {
      lc <- log(counts)
      lc[!is.finite(lc)] <- 0
      loggeomeans <- rowMeans(lc)
      allZero <- rowSums(counts) == 0
      loggeomeans[allZero] <- -Inf
    }
  } else {
    incomingGeoMeans <- TRUE
    if (length(geoMeans) != nrow(counts)) {
      stop("geoMeans should be as long as the number of rows of counts")
    }
    loggeomeans <- log(geoMeans)
  }
  if (all(is.infinite(loggeomeans))) {
    stop("every gene contains at least one zero, cannot compute log geometric means")
  }
  sf <- if (missing(controlGenes)) {
    apply(counts, 2, function(cnts) {
      exp(locfunc((log(cnts) - loggeomeans)[is.finite(loggeomeans) & cnts > 0]))
    })
  } else {
    if ( !( is.numeric(controlGenes) | is.logical(controlGenes) ) ) {
      stop("controlGenes should be either a numeric or logical vector")
    }
    loggeomeansSub <- loggeomeans[controlGenes]
    apply(counts[controlGenes,,drop=FALSE], 2, function(cnts) {
      exp(locfunc((log(cnts) - loggeomeansSub)[is.finite(loggeomeansSub) & cnts > 0]))
    })
  }
  if (incomingGeoMeans) {
    # stabilize size factors to have geometric mean of 1
    sf <- sf/exp(mean(log(sf)))
  }
  sf
}
