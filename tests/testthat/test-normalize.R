data <- synthetic_data(n_genes = 200, n_per_group = 40)
obj <- synthetic_seurat(data)

detection <- sapply(data$groups, function(g) rowMeans(as.matrix(data$counts[, data$labels == g]) > 0))
reference <- rownames(data$counts)[rowSums(detection >= 0.6) == length(data$groups)]

test_that("deconvolution divides every cell by its scran size factor on the reference genes", {
  normalised <- quiet(sc.normalize(obj, method = "deconvolution", rate_minimal_detection = 0.6))
  expect_s4_class(normalised, "dgCMatrix")
  expect_identical(dimnames(normalised), dimnames(data$counts))
  expect_gt(length(reference), 10)
  by_type <- scran::calculateSumFactors(data$counts[reference, ], clusters = data$labels)
  expect_equal(as.matrix(normalised), t(t(as.matrix(data$counts)) / by_type))

  pooled <- quiet(sc.normalize(obj, method = "deconvolution", rate_minimal_detection = 0.6, by_cell_type = FALSE))
  one_cluster <- scran::calculateSumFactors(data$counts[reference, ], clusters = rep("single_clust", ncol(data$counts)))
  expect_equal(as.matrix(pooled), t(t(as.matrix(data$counts)) / one_cluster))
})

test_that("TMM and upper quartile use the library size together with the edgeR factor", {
  reference_counts <- as.matrix(data$counts[reference, ])
  for(method in list(c("tmm", "TMM"), c("upper_quartile", "upperquartile"))){
    normalised <- quiet(sc.normalize(obj, method = method[1], rate_minimal_detection = 0.6))
    factors <- edgeR::calcNormFactors(reference_counts, method = method[2]) * colSums(reference_counts)
    factors <- factors / mean(factors)
    expect_equal(as.matrix(normalised), t(t(as.matrix(data$counts)) / factors))
  }
  deep <- data$counts
  deep[, 1:20] <- deep[, 1:20] * 4
  deep_obj <- SeuratObject::CreateSeuratObject(counts = deep)
  SeuratObject::Idents(deep_obj) <- data$labels
  normalised <- quiet(sc.normalize(deep_obj, method = "tmm", rate_minimal_detection = 0.6))
  ratio <- mean(Matrix::colSums(normalised)[1:20]) / mean(Matrix::colSums(normalised)[21:60])
  expect_lt(abs(ratio - 1), 0.15)
})

test_that("the object can be given as a path, and files are written only on request", {
  before <- list.files(tempdir(), recursive = TRUE)
  rds <- tempfile(fileext = ".rds")
  saveRDS(obj, rds)
  from_object <- quiet(sc.normalize(obj, method = "tmm", rate_minimal_detection = 0.6))
  from_path <- quiet(sc.normalize(rds, method = "tmm", rate_minimal_detection = 0.6))
  expect_equal(from_path, from_object)
  unlink(rds)
  expect_setequal(list.files(tempdir(), recursive = TRUE), before)

  out_dir <- file.path(tempdir(), "norm_out")
  written <- quiet(sc.normalize(obj, method = "tmm", rate_minimal_detection = 0.6, outDir = out_dir))
  expect_setequal(list.files(out_dir), c("TMM_umi.rds", "tmm_ratio_distribution.pdf"))
  expect_equal(readRDS(file.path(out_dir, "TMM_umi.rds")), written)
  unlink(out_dir, recursive = TRUE)
})

test_that("wrong input is refused with a clear message", {
  expect_error(sc.normalize(obj, method = "nonsense"), "'method' must be one of")
  expect_error(quiet(sc.normalize(obj, method = "deconvolution", rate_minimal_detection = 1.1)), "no reference genes")
})

test_that("the copied DESeq2 size factors are the median of ratios", {
  counts <- matrix(c(10, 20, 30, 40, 20, 40, 60, 80, 5, 10, 15, 20), nrow = 4,
                   dimnames = list(paste0("g", 1:4), paste0("c", 1:3)))
  factors <- estimateSizeFactorsForMatrix(counts)
  expect_equal(unname(factors / factors[1]), c(1, 2, 0.5))
})

test_that("the median-of-ratios method divides by the size factors of the reference genes", {
  out_dir <- file.path(tempdir(), "norm_rle")
  normalised <- quiet(sc.normalize(obj, method = "rle", rate_minimal_detection = 0.6, outDir = out_dir, write_envir = TRUE))
  factors <- estimateSizeFactorsForMatrix(as.matrix(data$counts[reference, ]))
  expect_equal(as.matrix(normalised), t(t(as.matrix(data$counts)) / factors))
  expect_setequal(list.files(out_dir), c("RLE_umi.rds", "rle_ratio_distribution.pdf", "rle_globalenvir.RData"))
  unlink(out_dir, recursive = TRUE)
})

test_that("sctransform returns corrected counts for the same cells and restores the future plan", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("sctransform")
  skip_if_not_installed("future")
  plan_before <- class(future::plan())
  normalised <- quiet(sc.normalize(obj, method = "sctransform", rate_minimal_detection = 0.6))
  expect_s4_class(normalised, "dgCMatrix")
  expect_identical(colnames(normalised), colnames(data$counts))
  expect_true(all(rownames(normalised) %in% rownames(data$counts)))
  expect_gt(nrow(normalised), 0.9 * nrow(data$counts))
  expect_identical(class(future::plan()), plan_before)
})

test_that("fewer than 50 reference genes give a warning", {
  lowest <- sort(apply(detection, 1, min), decreasing = TRUE)
  expect_warning(suppressMessages(sc.normalize(obj, method = "tmm", rate_minimal_detection = lowest[[20]])),
                 "reference genes")
  expect_no_warning(suppressMessages(sc.normalize(obj, method = "tmm", rate_minimal_detection = lowest[[60]])))
})

test_that("library-size normalisation divides by the total count and needs no reference genes", {
  counts <- as.matrix(data$counts)
  totals <- colSums(counts)
  normalised <- quiet(sc.normalize(obj, method = "library_size"))
  expect_s4_class(normalised, "dgCMatrix")
  expect_equal(as.matrix(normalised), t(t(counts) / (totals / mean(totals))))
  expect_equal(unname(Matrix::colSums(normalised)), rep(mean(totals), ncol(counts)))
  expect_no_warning(suppressMessages(sc.normalize(obj, method = "library_size", rate_minimal_detection = 1.1)))

  out_dir <- file.path(tempdir(), "norm_library")
  quiet(sc.normalize(obj, method = "library_size", rate_minimal_detection = 1.1, outDir = out_dir))
  expect_identical(list.files(out_dir), "LibrarySize_umi.rds")
  quiet(sc.normalize(obj, method = "library_size", rate_minimal_detection = 0.6, outDir = out_dir))
  expect_setequal(list.files(out_dir), c("LibrarySize_umi.rds", "library_size_ratio_distribution.pdf"))
  unlink(out_dir, recursive = TRUE)
})
