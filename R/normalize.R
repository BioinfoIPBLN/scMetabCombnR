#' Normalise counts with size factors from low-dropout reference genes
#'
#' Follows the normalisation step of Xiao et al. (2019): genes detected in at
#' least `rate_minimal_detection` of the cells of every cell type are taken as
#' reference, size factors are computed on those genes, and all counts are
#' divided by the size factor of their cell. A box plot of the relative
#' expression of the reference genes per cell type is saved to judge the
#' result.
#'
#' For `"tmm"` and `"upper_quartile"` the size factor of a cell is its edgeR
#' normalisation factor times its library size on the reference genes, scaled
#' to a mean of 1 over the cells.
#'
#' Xiao et al. developed the pipeline on full-length data. In droplet data few
#' genes are detected in 75% of the cells of every cell type, and size
#' factors from a handful of genes are unstable; the function warns below 50
#' reference genes.
#'
#' `"library_size"` needs no reference genes: the counts of each cell are
#' divided by its total count, scaled to a mean of 1 over the cells. It is
#' the method to use when the reference genes are too few.
#'
#' @param inputrds Seurat object whose identities (`Idents()`) are the cell
#'   types, or the path to an RDS file with one. A SingleCellExperiment is
#'   also accepted; its `colLabels()` are the cell types.
#' @param method One of `"deconvolution"` (scran), `"upper_quartile"` and
#'   `"tmm"` (edgeR), `"rle"` (DESeq2 median of ratios), `"sctransform"` or
#'   `"library_size"`.
#' @param rate_minimal_detection Minimum fraction of cells of every cell type
#'   in which a reference gene must be detected, for example `0.75`. The
#'   default is the rule of the code of Xiao et al. (2019); the Methods of
#'   their paper word it as genes detected in at least 25% of the cells. The
#'   original pipeline counted the cells after imputation with scImpute (see
#'   [sc.impute()]); here they are counted in the matrix that is given.
#' @param outDir Output folder. Nothing is written if `NULL`.
#' @param cores Number of workers, used by the sctransform method.
#' @param write_envir Save the objects of the function to
#'   `<method>_globalenvir.RData` in `outDir`.
#' @param assay Assay with the counts.
#' @param by_cell_type For `"deconvolution"`: compute the size factors within
#'   each cell type and rescale them between cell types, as Xiao et al. (2019)
#'   do and as scran needs when the cell types differ in many genes. `FALSE`
#'   pools all cells in one cluster.
#' @return Invisibly, the normalised matrix (sparse, genes in rows and cells in
#'   columns). If `outDir` is given, the matrix is also written there as
#'   `Deconvolution_umi.rds`, `UpperQuartile_umi.rds`, `TMM_umi.rds`,
#'   `RLE_umi.rds`, `sctransform_umi.rds` or `LibrarySize_umi.rds`, with the
#'   plot `<method>_ratio_distribution.pdf` next to it if there are reference
#'   genes.
#' @references Xiao Z, Dai Z, Locasale JW (2019). Metabolic landscape of the
#'   tumor microenvironment at single cell resolution. Nat Commun 10:3763.
#' @export sc.normalize
sc.normalize <- function(inputrds, method = "deconvolution", rate_minimal_detection = 0.75, outDir = NULL, cores = 1, write_envir = FALSE, assay = "RNA", by_cell_type = TRUE){
    methods <- c(deconvolution = "Deconvolution_umi.rds", upper_quartile = "UpperQuartile_umi.rds",
                 tmm = "TMM_umi.rds", rle = "RLE_umi.rds", sctransform = "sctransform_umi.rds",
                 library_size = "LibrarySize_umi.rds")
    if(!method %in% names(methods)){
      stop("'method' must be one of: ", paste(names(methods), collapse = ", "), call. = FALSE)
    }
    seurat_object <- if(is.character(inputrds)) readRDS(inputrds) else inputrds
    seurat_object <- .as_seurat(seurat_object, assay = assay)
    cell_type_levels <- levels(droplevels(as.factor(SeuratObject::Idents(seurat_object))))
    all_cell_type <- as.character(SeuratObject::Idents(seurat_object))
    cell_lines <- unique(all_cell_type)

    matrix_counts <- .as_sparse(.get_seurat_counts(seurat_object, assay = assay))
    .warn_if_log(matrix_counts, "sc.normalize()")

    detected <- matrix_counts
    detected@x <- as.numeric(detected@x > 0)
    rate_detection <- .group_means(detected, all_cell_type)
    low_dropout_genes <- rownames(matrix_counts)[rowSums(rate_detection >= rate_minimal_detection) >= length(cell_lines)]
    message("Reference genes: ", length(low_dropout_genes))
    if(method != "library_size" && length(low_dropout_genes) == 0){
      stop("No gene is detected in at least ", rate_minimal_detection, " of the cells of every cell type, ",
           "so there are no reference genes for the size factors.", call. = FALSE)
    }
    if(method != "library_size" && length(low_dropout_genes) < 50){
      warning("Only ", length(low_dropout_genes), " reference genes are detected in at least ", rate_minimal_detection,
              " of the cells of every cell type. Size factors from so few genes are unstable; check the normalised ",
              "library sizes, or scale the counts by library size instead.", call. = FALSE)
    }
    reference_counts <- matrix_counts[low_dropout_genes, , drop = FALSE]
    divide <- function(factors) Matrix::t(Matrix::t(matrix_counts) / factors)

    edger_factors <- function(edger_method, ...){
      reference_dense <- as.matrix(reference_counts)
      factors <- edgeR::calcNormFactors(reference_dense, method = edger_method, ...) * colSums(reference_dense)
      factors / mean(factors)
    }
    if(method == "library_size"){
      library_size <- Matrix::colSums(matrix_counts)
      if(any(library_size <= 0)){
        stop("Cells without counts cannot be normalised by library size; remove them first.", call. = FALSE)
      }
      matrix_umi_norm <- divide(library_size / mean(library_size))

    } else if(method == "upper_quartile"){
      matrix_umi_norm <- divide(edger_factors("upperquartile", p = 0.75))

    } else if(method == "tmm"){
      matrix_umi_norm <- divide(edger_factors("TMM"))

    } else if(method == "rle"){
      scaling_factors_RLE <- estimateSizeFactorsForMatrix(as.matrix(reference_counts))
      matrix_umi_norm <- divide(scaling_factors_RLE)

    } else if(method == "sctransform"){
      .need("Seurat", "for the sctransform method")
      .need("sctransform", "for the sctransform method")
      .need("future", "for the sctransform method")
      old_plan <- future::plan(future::multisession, workers = cores)
      on.exit(future::plan(old_plan), add = TRUE)
      seurat_obj <- SeuratObject::CreateSeuratObject(counts = matrix_counts)
      seurat_obj <- Seurat::PercentageFeatureSet(seurat_obj, pattern = "^MT-", col.name = "percent.mt")
      seurat_obj <- Seurat::SCTransform(seurat_obj, vars.to.regress = "percent.mt", verbose = FALSE)
      matrix_umi_norm <- .as_sparse(.get_seurat_counts(seurat_obj, assay = "SCT"))

    } else if(method == "deconvolution"){
      clusters <- if(by_cell_type) all_cell_type else rep("single_clust", ncol(matrix_counts))
      scaling_factors_deconvolution <- scran::calculateSumFactors(reference_counts, clusters = clusters)
      bad <- !is.finite(scaling_factors_deconvolution) | scaling_factors_deconvolution <= 0
      if(any(bad)){
        stop("scran gave size factors that are not positive for ", sum(bad),
             " cells. Use more reference genes (a lower 'rate_minimal_detection') or remove cells with very few counts.",
             call. = FALSE)
      }
      matrix_umi_norm <- divide(scaling_factors_deconvolution)
    }

    if(!is.null(outDir)){
      dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
      saveRDS(matrix_umi_norm, file.path(outDir, methods[[method]]))

      shared <- intersect(low_dropout_genes, rownames(matrix_umi_norm))
      if(length(shared) > 0){
      reference_means <- .group_means(matrix_umi_norm[shared, , drop = FALSE], all_cell_type)
      reference_ratio <- reference_means / rowMeans(reference_means)
      datos <- data.frame(Var2 = factor(rep(colnames(reference_ratio), each = nrow(reference_ratio)),
                                        levels = cell_type_levels),
                          value = as.vector(reference_ratio))
      UMI_norm_boxplot <- ggplot(datos, aes(x = .data$Var2, y = .data$value)) +
           geom_boxplot(outlier.alpha = 0.1) + theme_classic() +
           ylab("Gene expression ratio") + xlab("") +
           theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
           ylim(c(0,2.5)) + labs(title = paste0("Method: ", method))
      suppressWarnings(ggsave(file.path(outDir,paste0(method,"_ratio_distribution.pdf")),
                              UMI_norm_boxplot, width = 3.5, height = 2.5))
      }

      if(write_envir){
        .save_environment(environment(), file.path(outDir,paste0(method,"_globalenvir.RData")))
      }
    }
    invisible(matrix_umi_norm)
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
#' @keywords internal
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
