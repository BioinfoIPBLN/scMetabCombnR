data <- synthetic_data()

test_that("the activity equals a plain implementation of Xiao et al. (2019)", {
  for(filtered in c(TRUE, FALSE)){
    test <- scMetabCombnR:::.activity_test(data$counts, data$labels, data$sets, n_perm = 0, filtered = filtered)
    reference <- reference_activity(data$counts, data$labels, data$sets, filtered = filtered)
    expect_equal(test$activity, reference$activity, tolerance = 1e-10)
    expect_equal(names(test$genes_used)[lengths(test$genes_used) > 0], names(reference$matrices))
    expect_equal(lapply(test$genes_used[names(reference$matrices)], sort),
                 lapply(reference$matrices, function(m) sort(rownames(m))))
  }
})

test_that("the permutation p-values equal a plain implementation on the same permutations", {
  n_perm <- 40
  for(filtered in c(TRUE, FALSE)){
    set.seed(42)
    test <- scMetabCombnR:::.activity_test(data$counts, data$labels, data$sets, n_perm = n_perm, filtered = filtered)
    set.seed(42)
    seeds <- sample.int(.Machine$integer.max, n_perm)
    reference <- reference_activity(data$counts, data$labels, data$sets, filtered = filtered)
    expect_equal(scMetabCombnR:::.perm_pvalue(test), reference_pvalues(reference, data$labels, seeds))
  }
})

test_that("gene sets with fewer than two usable genes are left out", {
  result <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 10))
  expect_false(any(c("ONE_GENE", "ABSENT") %in% rownames(result$activity)))
  expect_true(all(c("PLANTED_SET", "Name, with comma") %in% rownames(result$activity)))
  expect_identical(dimnames(result$activity), dimnames(result$pvalue))
  expect_equal(colnames(result$activity), data$groups)
  expect_false(anyNA(result$pvalue))
})

test_that("the planted gene set is found in the right cell type and direction", {
  set.seed(1)
  result <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 200))
  expect_gt(result$activity["PLANTED_SET", "alpha"], 1.3)
  expect_lt(result$activity["PLANTED_SET", "gamma+"], 1)
  expect_lt(result$pvalue["PLANTED_SET", "alpha"], 0.01)
  expect_true(all(abs(result$activity[grep("^NULL_SET", rownames(result$activity)), ] - 1) < 0.15))
})

test_that("dense, sparse and data-frame input give the same result", {
  run <- function(x){set.seed(7); quiet(pathway_activity(x, data$gmt, label_cells = data$labels, num_perm = 20))}
  sparse <- run(data$counts)
  expect_equal(run(as.matrix(data$counts)), sparse)
  expect_equal(run(as.data.frame(as.matrix(data$counts), check.names = FALSE)), sparse)
})

test_that("results are reproducible with set.seed and do not depend on the number of cores", {
  skip_on_os("windows")
  run <- function(cores){set.seed(3); quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 30, cores = cores))}
  one <- run(1)
  expect_equal(run(1), one)
  expect_equal(run(2), one)
  set.seed(4)
  other <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 30))
  expect_false(identical(other$pvalue, one$pvalue))
})

test_that("the random number stream of the session is advanced only by the draw of the seeds", {
  set.seed(9)
  expected <- {sample.int(.Machine$integer.max, 15); stats::runif(1)}
  set.seed(9)
  quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 15))
  expect_equal(stats::runif(1), expected)
})

test_that("labels can come from a file or from the column names", {
  label_file <- tempfile(fileext = ".txt")
  writeLines(data$labels, label_file)
  set.seed(5); from_vector <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 10))
  set.seed(5); from_file <- quiet(pathway_activity(data$counts, data$gmt, label_cells = label_file, num_perm = 10))
  expect_equal(from_file, from_vector)
  relabelled <- data$counts
  colnames(relabelled) <- data$labels
  set.seed(5); from_names <- quiet(pathway_activity(relabelled, data$gmt, num_perm = 10))
  expect_equal(from_names$activity, from_vector$activity)
})

test_that("the former name still works", {
  set.seed(6); new_name <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 10))
  set.seed(6); old_name <- quiet(locasale_gsea_funct(data$counts, data$gmt, label_cells = data$labels, num_perm = 10))
  expect_equal(old_name, new_name)
})

test_that("wrong input is refused with a clear message", {
  expect_error(quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels[-1], num_perm = 5)), "cell labels")
  with_na <- as.matrix(data$counts)
  with_na[1, 1] <- NA
  expect_error(quiet(pathway_activity(with_na, data$gmt, label_cells = data$labels, num_perm = 5)), "Missing values")
  expect_error(scMetabCombnR:::.activity_test(data$counts, data$labels, unname(data$sets)), "unique names")
})

test_that("files are written only when an output folder is given, and the working directory stays", {
  before <- list.files(tempdir(), recursive = TRUE)
  wd <- getwd()
  quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 5))
  expect_identical(getwd(), wd)
  expect_setequal(list.files(tempdir(), recursive = TRUE), before)

  out <- file.path(tempdir(), "activity_out")
  result <- quiet(pathway_activity(data$counts, data$gmt, outDir = out, out.filename = "run", label_cells = data$labels, num_perm = 5))
  expect_identical(getwd(), wd)
  expect_setequal(list.files(out), c("run_pathway_activity_empirical_dist.tsv", "run_pathway_activity_pvalue.tsv",
                                     "run_pathway_activity_heatmap.pdf", "run_pathway_global_activity_violinplot.pdf",
                                     "run_pathway_global_activity_barplots.pdf",
                                     if(requireNamespace("iheatmapr", quietly = TRUE)) "run_pathway_activity_heatmap.html"))
  written <- utils::read.delim(file.path(out, "run_pathway_activity_empirical_dist.tsv"), row.names = 1, check.names = FALSE)
  expect_equal(as.matrix(written), result$activity, tolerance = 1e-8)
  unlink(out, recursive = TRUE)
})
