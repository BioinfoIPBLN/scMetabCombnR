data <- synthetic_data(n_genes = 150, n_per_group = 40)
obj <- synthetic_seurat(data)

dropout_data <- function(){
  scMetabCombnR:::.with_seed(7, {
    groups <- rep(c("a", "b", "c"), each = 50)
    n_genes <- 200
    mu <- c(seq(20, 60, length.out = 40), stats::rgamma(n_genes - 40, shape = 0.8, rate = 0.6) + 0.05)
    lambda <- matrix(mu, n_genes, length(groups))
    lambda[1:20, groups == "a"] <- lambda[1:20, groups == "a"] * 3
    full <- matrix(stats::rpois(length(lambda), lambda), n_genes, length(groups),
                   dimnames = list(paste0("GENE-", seq_len(n_genes)), paste0("s1_CELL", seq_along(groups), "-1")))
    holes <- cbind(sample(1:40, 60, replace = TRUE), sample(seq_along(groups), 60, replace = TRUE))
    holes <- holes[!duplicated(holes), ]
  })
  counts <- full
  counts[holes] <- 0
  list(counts = counts, full = full, holes = holes, labels = groups)
}

test_that("ALRA through sc.impute gives the matrix that the imputation of sc.compute.activity.score gives", {
  skip_if_not_installed("rsvd")
  set.seed(1)
  expected <- quiet(sc.compute.activity.score(obj, imputation = TRUE, only.imp = TRUE, metabolism.type = data$gmt))
  set.seed(1)
  from_matrix <- quiet(sc.impute(data$counts, method = "ALRA"))
  expect_true(is.matrix(from_matrix))
  expect_identical(dimnames(from_matrix), dimnames(data$counts))
  expect_equal(from_matrix, as.matrix(expected))
})

test_that("an object comes back with the imputed values in an assay of their own", {
  skip_if_not_installed("rsvd")
  set.seed(1)
  from_matrix <- quiet(sc.impute(data$counts, method = "ALRA"))
  set.seed(1)
  out <- quiet(sc.impute(obj, method = "ALRA"))
  expect_s4_class(out, "Seurat")
  expect_equal(as.matrix(scMetabCombnR:::.get_seurat_counts(out, assay = "imputed")), from_matrix)
  expect_identical(scMetabCombnR:::.get_seurat_counts(out, assay = "RNA"),
                   scMetabCombnR:::.get_seurat_counts(obj, assay = "RNA"))
  expect_identical(as.character(SeuratObject::Idents(out)), data$labels)

  set.seed(1)
  renamed <- quiet(sc.impute(obj, method = "ALRA", name = "alra"))
  expect_true("alra" %in% names(renamed@assays))

  skip_if_not_installed("SingleCellExperiment")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = data$counts))
  SingleCellExperiment::colLabels(sce) <- data$labels
  set.seed(1)
  out_sce <- quiet(sc.impute(sce, method = "ALRA"))
  expect_s4_class(out_sce, "SingleCellExperiment")
  expect_equal(as.matrix(SummarizedExperiment::assay(out_sce, "imputed")), from_matrix)
  expect_identical(SummarizedExperiment::assay(out_sce, "counts"), SummarizedExperiment::assay(sce, "counts"))
})

test_that("scImpute fills the zeros of genes that the other cells of the group express", {
  skip_if_not_installed("scImpute")
  planted <- dropout_data()
  imputed <- quiet(sc.impute(planted$counts, method = "scImpute", labels = planted$labels, cores = 1))
  expect_true(is.matrix(imputed))
  expect_identical(dimnames(imputed), dimnames(planted$counts))
  expect_true(all(imputed[planted$holes] > 0))
  expect_gt(stats::cor(imputed[planted$holes], planted$full[planted$holes]), 0.5)
  expect_lt(sum(imputed == 0), sum(planted$counts == 0))
  expect_true(all(imputed >= 0))
})

test_that("the wrapper returns what a direct call of scImpute returns", {
  skip_if_not_installed("scImpute")
  planted <- dropout_data()
  imputed <- quiet(sc.impute(planted$counts, method = "scImpute", labels = planted$labels, cores = 1))

  folder <- tempfile("direct_")
  dir.create(folder)
  plain <- planted$counts
  dimnames(plain) <- list(paste0("g", seq_len(nrow(plain))), paste0("c", seq_len(ncol(plain))))
  utils::write.csv(plain, file.path(folder, "in.csv"))
  quiet(scImpute::scimpute(file.path(folder, "in.csv"), infile = "csv", outfile = "csv",
                           out_dir = file.path(folder, "out", ""), labeled = TRUE, labels = planted$labels,
                           drop_thre = 0.5, ncores = 1))
  direct <- as.matrix(utils::read.csv(file.path(folder, "out", "scimpute_count.csv"), row.names = 1))
  unlink(folder, recursive = TRUE)
  expect_equal(unname(imputed), unname(direct))
})

test_that("scImpute takes the cell types of the object and its result can be normalised", {
  skip_if_not_installed("scImpute")
  planted <- dropout_data()
  planted_obj <- SeuratObject::CreateSeuratObject(counts = methods::as(planted$counts, "CsparseMatrix"))
  SeuratObject::Idents(planted_obj) <- planted$labels
  from_matrix <- quiet(sc.impute(planted$counts, method = "scImpute", labels = planted$labels, cores = 1))
  out <- quiet(sc.impute(planted_obj, method = "scImpute", cores = 1))
  expect_equal(as.matrix(scMetabCombnR:::.get_seurat_counts(out, assay = "imputed")), from_matrix)

  normalised <- quiet(sc.normalize(out, method = "library_size", assay = "imputed"))
  expect_identical(dimnames(normalised), dimnames(planted$counts))
  expect_equal(unname(Matrix::colSums(normalised)), rep(mean(colSums(from_matrix)), ncol(from_matrix)))
})

test_that("scImpute on TPM needs the gene lengths and uses them", {
  skip_if_not_installed("scImpute")
  planted <- dropout_data()
  lengths <- stats::setNames(rep(c(1000, 3000), length.out = nrow(planted$counts)), rownames(planted$counts))
  tpm <- planted$counts / lengths
  tpm <- t(t(tpm) / colSums(tpm)) * 1e6
  expect_error(quiet(sc.impute(tpm, method = "scImpute", labels = planted$labels, type = "TPM")), "gene_length")
  expect_error(quiet(sc.impute(tpm, method = "scImpute", labels = planted$labels, type = "TPM",
                               gene_length = lengths[-1])), "gene_length")
  imputed <- quiet(sc.impute(tpm, method = "scImpute", labels = planted$labels, type = "TPM",
                             gene_length = rev(lengths), cores = 1))
  expect_identical(dimnames(imputed), dimnames(tpm))
  expect_true(all(imputed[planted$holes] > 0))
})

test_that("wrong input is refused with a clear message", {
  expect_error(sc.impute(data$counts, method = "magic"), "should be one of")
  expect_error(quiet(sc.impute(data$counts, method = "scImpute")), "labels")
  expect_error(quiet(sc.impute(data$counts, method = "scImpute", labels = data$labels[-1])), "one value per cell")
  expect_error(quiet(sc.impute(obj, method = "scImpute", labels = "missing_column")), "not a column")
  small <- synthetic_data(n_genes = 80, n_per_group = 20)
  expect_error(quiet(sc.impute(small$counts, method = "ALRA")), "more than 100 cells")
  expect_error(quiet(sc.impute(obj, method = "ALRA", name = "RNA")), "name")
})
