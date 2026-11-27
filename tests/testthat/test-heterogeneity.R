heterogeneous_data <- function(){
  data <- synthetic_data(n_genes = 300, n_per_group = 80, fold = 1, seed = 5)
  counts <- as.matrix(data$counts)
  planted <- data$sets$PLANTED_SET
  subpopulation <- which(data$labels == "alpha")[1:40]
  counts[planted, subpopulation] <- counts[planted, subpopulation] * 6
  data$counts <- methods::as(counts, "CsparseMatrix")
  data
}
data <- heterogeneous_data()

test_that("the gene scores equal those from prcomp, with more genes than cells and with fewer", {
  wide <- log2(as.matrix(data$counts[1:60, 1:25]) + 1)
  tall <- log2(as.matrix(data$counts[1:20, 1:100]) + 1)
  for(x in list(wide, tall)){
    for(variance in c(0.5, 0.8)){
      scores <- scMetabCombnR:::.pca_gene_scores(methods::as(x, "CsparseMatrix"), variance)
      expect_equal(scores$score, reference_gene_scores(x, variance), tolerance = 1e-8)
      expect_equal(sum(scores$variance), 1)
      expect_gt(sum(scores$variance[seq_len(scores$n_pcs)]), variance)
      expect_lte(sum(scores$variance[seq_len(scores$n_pcs - 1)]), variance)
    }
  }
})

test_that("the gene set that differs within a cell type is found in that cell type only", {
  skip_if_not_installed("fgsea")
  before <- list.files(tempdir(), recursive = TRUE)
  set.seed(1)
  result <- quiet(pathway_heterogeneity(data$counts, data$gmt, label_cells = data$labels))
  expect_setequal(list.files(tempdir(), recursive = TRUE), before)
  expect_named(result, c("enrichment", "components", "variance", "gene_scores", "skipped", "plot"))
  expect_named(result$enrichment, c("cell_type", "gene_set", "size", "ES", "NES", "pvalue", "padj"))
  expect_setequal(unique(result$enrichment$cell_type), data$groups)
  expect_false(any(c("ONE_GENE", "ABSENT") %in% result$enrichment$gene_set))

  alpha <- result$enrichment[result$enrichment$cell_type == "alpha", ]
  expect_identical(alpha$gene_set[1], "PLANTED_SET")
  expect_lt(alpha$padj[1], 0.01)
  others <- result$enrichment[result$enrichment$cell_type != "alpha" & result$enrichment$gene_set == "PLANTED_SET", ]
  expect_true(all(others$pvalue > 0.01))

  expect_identical(result$components$cell_type, data$groups)
  expect_identical(result$components$n_cells, rep(80L, 3))
  expect_identical(colnames(result$gene_scores), data$groups)
  planted <- data$sets$PLANTED_SET
  expect_gt(mean(result$gene_scores[planted, "alpha"]),
            1.3 * mean(result$gene_scores[setdiff(rownames(result$gene_scores), planted), "alpha"]))
  expect_s3_class(result$plot, "ggplot")

  expected <- reference_gene_scores(log2(as.matrix(data$counts[rownames(result$gene_scores), data$labels == "alpha"]) + 1), 0.8)
  expect_equal(result$gene_scores[names(expected), "alpha"], expected, tolerance = 1e-8)
})

test_that("the result is reproducible with set.seed and does not depend on the number of cores", {
  skip_if_not_installed("fgsea")
  skip_on_os("windows")
  set.seed(2); one <- quiet(pathway_heterogeneity(data$counts, data$gmt, label_cells = data$labels, cores = 1))
  set.seed(2); two <- quiet(pathway_heterogeneity(data$counts, data$gmt, label_cells = data$labels, cores = 2))
  expect_equal(two$enrichment, one$enrichment)
  expect_equal(two$gene_scores, one$gene_scores)
})

test_that("objects, lists of gene sets and scaling to a library size are accepted", {
  skip_if_not_installed("fgsea")
  obj <- synthetic_seurat(data)
  set.seed(3); from_object <- quiet(pathway_heterogeneity(obj, data$sets))
  set.seed(3); from_matrix <- quiet(pathway_heterogeneity(data$counts, data$gmt, label_cells = data$labels))
  expect_equal(from_object$enrichment, from_matrix$enrichment)

  set.seed(3); scaled <- quiet(pathway_heterogeneity(data$counts, data$gmt, label_cells = data$labels, library_size = 1e4))
  counts <- as.matrix(data$counts)
  cp10k <- t(t(counts) / colSums(counts)) * 1e4
  expected <- reference_gene_scores(log2(cp10k[rownames(scaled$gene_scores), data$labels == "beta cell_1"] + 1), 0.8)
  expect_equal(scaled$gene_scores[names(expected), "beta cell_1"], expected, tolerance = 1e-8)
})

test_that("small cell types are skipped and the files are written on request", {
  skip_if_not_installed("fgsea")
  labels <- data$labels
  labels[labels == "gamma+"][1:60] <- "beta cell_1"
  out <- file.path(tempdir(), "heterogeneity_out")
  devices <- grDevices::dev.list()
  set.seed(4)
  result <- quiet(pathway_heterogeneity(data$counts, data$gmt, label_cells = labels, outDir = out, out.filename = "run"))
  expect_identical(result$skipped, "gamma+")
  expect_identical(colnames(result$gene_scores), c("alpha", "beta cell_1"))
  expect_setequal(list.files(out), c("run_heterogeneity_enrichment.tsv", "run_heterogeneity_components.tsv",
                                     "run_heterogeneity_gene_scores.tsv", "run_heterogeneity_enrichment.pdf",
                                     "run_heterogeneity_variance.pdf"))
  expect_identical(grDevices::dev.list(), devices)
  written <- utils::read.delim(file.path(out, "run_heterogeneity_enrichment.tsv"), check.names = FALSE)
  expect_equal(written$NES, result$enrichment$NES, tolerance = 1e-6)
  expect_identical(written$gene_set, result$enrichment$gene_set)
  unlink(out, recursive = TRUE)
})

test_that("wrong input is refused with a clear message", {
  skip_if_not_installed("fgsea")
  expect_error(pathway_heterogeneity(data$counts, data$gmt, label_cells = data$labels[-1]), "cell labels for")
  expect_error(pathway_heterogeneity(data$counts, data$gmt, label_cells = data$labels, variance = 1.5), "'variance'")
  expect_error(quiet(pathway_heterogeneity(data$counts, data$gmt, label_cells = data$labels, min_cells = 500)), "at least 500 cells")
  expect_error(pathway_heterogeneity(data$counts, list(A = c("X1", "X2")), label_cells = data$labels), "Fewer than 3 genes")
})
