data <- synthetic_data(n_genes = 200, n_per_group = 40)
obj <- synthetic_seurat(data)

test_that("deconvolution divides every cell by its scran size factor on the reference genes", {
  normalised <- quiet(sc.normalize(obj, method = "deconvolution", rate_minimal_detection = 0.6))
  expect_s4_class(normalised, "dgCMatrix")
  expect_identical(dimnames(normalised), dimnames(data$counts))

  detection <- sapply(data$groups, function(g) rowMeans(as.matrix(data$counts[, data$labels == g]) > 0))
  reference <- rownames(data$counts)[rowSums(detection >= 0.6) == length(data$groups)]
  expect_gt(length(reference), 10)
  factors <- scran::calculateSumFactors(data$counts[reference, ], clusters = rep("single_clust", ncol(data$counts)))
  expect_equal(as.matrix(normalised), t(t(as.matrix(data$counts)) / factors))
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
